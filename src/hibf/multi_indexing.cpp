#include "hibf_util.hpp"

//Definition of the function HIBF::multiIndexing
void HIBF::multiIndexing(const std::string& matrixFilePath, const std::string& blackList, const std::string& inputFastaFile, const std::string& queryFileName, uint8_t kMerSize,
                         int minScore, uint8_t threads, bool minimiser, uint8_t windowSize, uint64_t numberOfHashFunctionsIn, uint64_t splitSize, const std::string& outputFile,
                         double threshold, uint8_t droppedLength, const std::string& assignmentMode)
{

    const bool useEM = (assignmentMode == "EM");
    seqan3::debug_stream << "[INFO] Assignment mode: " << (useEM ? "EM" : "default") << '\n';
    if (splitSize == 0) splitSize = 1;

    seqan3::debug_stream << "[INFO] Loading blacklist file..." << '\n';
    std::vector<std::string> outliers;
    this->loadBlackList(blackList, outliers);
    Mutate mutate(matrixFilePath);
    std::vector<std::vector<uint64_t>> userBins; 
    seqan3::debug_stream << "[INFO] Loading input user bins from file..." << '\n';

    using traits_type = seqan3::sequence_file_input_default_traits_aa;

    seqan3::sequence_file_input<traits_type> fin_query_count{queryFileName};
    seqan3::sequence_file_input<traits_type> fin_ref{inputFastaFile};
    seqan3::sequence_file_input<traits_type> fin_ref_count{inputFastaFile};

    uint64_t numberOfReferences {0u};
    uint64_t numberOfQueries {0u};
    uint64_t skippedQueries {0u};

    seqan3::debug_stream << "[INFO] Split size: " << splitSize << '\n';

    seqan3::debug_stream << "[INFO] Counting number of input peptides... " << '\n';
    for (auto & record : fin_query_count) numberOfQueries += 1; 
    seqan3::debug_stream << "[INFO] Counting number of input proteins... " << '\n';
    for (auto & record : fin_ref_count) numberOfReferences += 1; 

    seqan3::debug_stream << "[INFO] Number of queries: " << numberOfQueries << '\n';
    seqan3::debug_stream << "[INFO] Number of references: " << numberOfReferences << '\n';

    int numberOfOutliers {0u};
    int currentIBF {0u};
    uint64_t beforeInsertedSequences{0u};

    // One slot per query record, in FASTA order; skipped (too short) queries keep an empty slot.
    std::vector<std::vector<uint64_t>> queries; 
    std::vector<std::string> queryIds;
    seqan3::sequence_file_input<traits_type> fin{queryFileName};

    std::ofstream assignedPeptides;
    assignedPeptides.open(outputFile);
    std::ofstream querySummaryFile(outputFile + "_query_summary.tsv");
    if (!assignedPeptides || !querySummaryFile)
        throw std::runtime_error("Cannot create multi_indexing reports for " + outputFile);
    querySummaryFile << "query_index\tn_hit_references\n";

    for (auto & record : fin)
    {

        auto const & seq = record.sequence();
        auto & queryHashes = queries.emplace_back();
        if (useEM) queryIds.push_back(record.id());
        if(seq.size() < (kMerSize + droppedLength)){
                skippedQueries++;
                continue;
        }
        auto hashAdaptor = seqan3::views::kmer_hash(seqan3::ungapped{kMerSize});
        auto hashes = (seq | hashAdaptor);
        for (auto const & hash : hashes) queryHashes.push_back(hash);
    }

    const uint64_t numberOfQueryRecords = queries.size();
    std::vector<int> totalQueryHits(numberOfQueryRecords, 0);
    seqan3::debug_stream << "[INFO] Finished loading queries! " << numberOfQueryRecords << " records, " << skippedQueries << " skipped" << '\n';

    // Indexed references (blacklisted and too short references are not indexed).
    std::vector<std::string> headers;
    std::vector<uint64_t> referenceLengths;

    // EM mode: references passing the threshold for each query, collected over all IBFs.
    std::vector<std::vector<PeptideCandidate>> candidates(useEM ? numberOfQueryRecords : 0);

    // References of the current IBF, mutated together in parallel.
    std::vector<std::string> pendingSequences;
    const int numberOfThreads = std::max<int>(threads, 1);

    auto processSplit = [&]()
    {
        currentIBF += 1;

        // One reference per thread; each reference is mutated serially (no nested parallelism).
        userBins.assign(pendingSequences.size(), {});
        #pragma omp parallel for schedule(dynamic) num_threads(numberOfThreads)
        for (size_t i = 0; i < pendingSequences.size(); ++i)
            userBins[i] = mutate.mutateSingleSequenceHashes(kMerSize, pendingSequences[i], minScore, 1, minimiser, windowSize);
        pendingSequences.clear();

        const uint64_t currentInsertedSequences = userBins.size();
        std::vector<std::vector<uint8_t>> resultsVector(numberOfQueryRecords, std::vector<uint8_t>(currentInsertedSequences, 0));
        seqan3::debug_stream << "[INFO] Building IBF number: "<< currentIBF << " || (" << currentInsertedSequences << " bins)" << '\n';
        seqan::hibf::interleaved_bloom_filter IBF = this->buildSingleIBF(userBins, numberOfHashFunctionsIn);

        userBins.clear();
        seqan3::debug_stream << "[INFO] Start querying the de-novo sequences." << '\n';
        seqan3::debug_stream << "[INFO] Query assignment will start with: " << beforeInsertedSequences << '\n';
        // Queries are independent: each thread uses its own counting agent and writes only its own rows.
        #pragma omp parallel num_threads(numberOfThreads)
        {
            auto agent = IBF.counting_agent();

            #pragma omp for schedule(dynamic, 256)
            for (uint64_t queryIDX = 0; queryIDX < numberOfQueryRecords; ++queryIDX)
            {
                const auto& query = queries[queryIDX];
                if (query.empty()) continue;  // skipped query
                uint64_t numberOfKMers = (query.size());
                uint64_t content = static_cast<int>(std::floor(threshold * numberOfKMers));
                auto counts = agent.bulk_count(query);
                uint64_t referenceID {0u};
                int hitCount {0};

                for (const auto & count : counts){
                    if (count >= content)
                        {
                            resultsVector[queryIDX][referenceID] = 1;
                            hitCount += 1;
                            if (useEM && count > 0) candidates[queryIDX].push_back({beforeInsertedSequences + referenceID, static_cast<uint64_t>(count)});
                        }
                        else
                        {
                            resultsVector[queryIDX][referenceID] = 0;
                        }
                    referenceID += 1;
                }
                totalQueryHits[queryIDX] += hitCount; // accumulate global hits
            }
        }

        seqan3::debug_stream << "[INFO] Processing results vector .... " << '\n';

        if (!useEM)
        {
            // Row by row, so every query row is read once in memory order.
            std::vector<uint64_t> bits(currentInsertedSequences, 0u);
            for (const auto& row : resultsVector)
                for (uint64_t col = 0; col < currentInsertedSequences; ++col)
                    bits[col] += row[col];

            for (uint64_t col = 0; col < currentInsertedSequences; ++col)
            {
                const double percent = numberOfQueryRecords == 0 ? 0.0 : (static_cast<double>(bits[col])/numberOfQueryRecords)*100;
                assignedPeptides << (headers[beforeInsertedSequences + col]) << " \t " << static_cast<double>(bits[col]) << "\t" << numberOfQueryRecords << "\t" << percent << "\n";
            }
            seqan3::debug_stream << "[INFO] Writing results vector to file: " << outputFile << '\n';
        }

        beforeInsertedSequences += currentInsertedSequences;
        seqan3::debug_stream << "[INFO] Finished processing IBF number: " << currentIBF << std::endl;
    };

    for (auto & record : fin_ref)
    {

        if ((record.sequence()).size() < kMerSize){
            seqan3::debug_stream << "[STEP-ERROR] Sequence is shorter than K-mer, we will skip the sequence: " << record.sequence() << '\n';
            seqan3::debug_stream << "[STEP-ERROR] ID: " << record.id() << '\n';
            continue;
        }
        auto const & seq = record.sequence();
        auto id = record.id(); 

        // Outliers detection
        bool outlierDetection = false;
        for (const auto& outlier : outliers) {
            if (id.find(outlier) != std::string::npos) {
                outlierDetection = true;
                break;
            }
        }
        if (outlierDetection){
            numberOfOutliers++;
            continue;
        }

        headers.push_back(id);
        referenceLengths.push_back(seq.size() - kMerSize + 1);
        
        std::string sequence;
        for (auto const & c : seq) sequence += seqan3::to_char(c);
        pendingSequences.push_back(std::move(sequence));

        if (pendingSequences.size() == splitSize) processSplit();
    }
    // Last, partially filled IBF.
    if (!pendingSequences.empty()) processSplit();

    if (useEM) this->writeEMAssignment(candidates, queries, queryIds, headers, referenceLengths, assignedPeptides, outputFile, threads);

    // === After all IBFs processed: write cumulative query summary ===
    int totalUniqueQueries = 0;
    for (size_t q = 0; q < totalQueryHits.size(); ++q)
    {
        querySummaryFile << q << '\t' << totalQueryHits[q] << '\n';
        if (totalQueryHits[q] == 1)
            totalUniqueQueries++;
    }
    seqan3::debug_stream << "[INFO] Total unique queries across all IBFs: " << totalUniqueQueries << '\n';
    querySummaryFile.close();
    seqan3::debug_stream << "[INFO] Maximum IBF Size: " << this->maxIBFSize << " GBytes" << std::endl;
    seqan3::debug_stream << "[INFO] Total number of detected outliers: " <<numberOfOutliers << std::endl;
    seqan3::debug_stream << "[INFO] Number of skipped sequences (size < k): " << skippedQueries << '\n';

}

// Definition of the member function HIBF::writeEMAssignment.
void HIBF::writeEMAssignment(const std::vector<std::vector<PeptideCandidate>>& candidates, const std::vector<std::vector<uint64_t>>& queries,
                             const std::vector<std::string>& queryIds,
                             const std::vector<std::string>& headers, const std::vector<uint64_t>& referenceLengths,
                             std::ofstream& assignedPeptides, const std::string& outputFile, uint8_t threads)
{
    seqan3::debug_stream << "[INFO] Resolving shared peptides with EM..." << '\n';

    std::vector<uint64_t> queryKmers;
    queryKmers.reserve(queries.size());
    for (const auto& query : queries) queryKmers.push_back(query.size());

    AssignmentParams params;
    params.threads = threads;
    AssignmentResult result = assignPeptidesEM(candidates, queryKmers, referenceLengths, params);
    const uint64_t numberOfQueryRecords = queries.size();

    // Main output keeps the default layout: expected peptides of the group, shared evenly by its members.
    for (uint64_t r = 0; r < headers.size(); ++r)
    {
        double expected {0.0};
        const int64_t g = result.referenceGroup[r];
        if (g != AssignmentResult::unassigned)
            expected = result.expectedPeptides[g] / static_cast<double>(result.groupMembers[g].size());
        const double percent = numberOfQueryRecords == 0 ? 0.0 : (expected / numberOfQueryRecords) * 100;
        assignedPeptides << headers[r] << " \t " << expected << "\t" << numberOfQueryRecords << "\t" << percent << "\n";
    }

    std::ofstream referenceReport(outputFile + "_reference_report.tsv");
    referenceReport << "group\treference_index\treference_id\tgroup_size\tunique_peptides\tshared_peptides\texpected_peptides\tassigned_peptides\tabundance\n";
    for (uint64_t g = 0; g < result.groupMembers.size(); ++g)
    {
        for (const auto r : result.groupMembers[g])
        {
            referenceReport << g << '\t' << r << '\t' << headers[r] << '\t' << result.groupMembers[g].size() << '\t'
                            << result.uniquePeptides[g] << '\t' << result.sharedPeptides[g] << '\t' << result.expectedPeptides[g] << '\t'
                            << result.assignedPeptides[g] << '\t' << result.abundance[g] << '\n';
        }
    }

    uint64_t unique {0u}, resolved {0u}, ambiguous {0u}, noHit {0u}, skipped {0u};
    std::ofstream peptideAssignments(outputFile + "_peptide_assignments.tsv");
    peptideAssignments << "query_index\tquery_id\tn_kmers\tn_candidate_references\tcandidates\tassigned_group\tposterior\tstatus\n";
    for (uint64_t q = 0; q < numberOfQueryRecords; ++q)
    {
        const auto& posteriors = result.queryPosteriors[q];
        std::string status;
        double best {0.0};
        for (const auto& entry : posteriors) best = std::max(best, entry.second);
        if (queries[q].empty()) { status = "skipped"; skipped++; }
        else if (posteriors.empty()) { status = "no_hit"; noHit++; }
        else if (posteriors.size() == 1) { status = "unique"; unique++; }
        else if (result.queryAssignment[q] != AssignmentResult::unassigned) { status = "resolved"; resolved++; }
        else { status = "ambiguous"; ambiguous++; }

        // Candidates as group:k-mer count:posterior.
        std::string candidateField;
        for (const auto& [g, posterior] : posteriors)
        {
            uint64_t count {0u};
            for (const auto& candidate : candidates[q])
                if (result.referenceGroup[candidate.reference] == static_cast<int64_t>(g)) count = std::max(count, candidate.count);
            if (!candidateField.empty()) candidateField += ';';
            candidateField += std::to_string(g) + ':' + std::to_string(count) + ':' + std::to_string(posterior);
        }
        if (candidateField.empty()) candidateField = "-";

        peptideAssignments << q << '\t' << queryIds[q] << '\t' << queries[q].size() << '\t' << candidates[q].size() << '\t'
                           << candidateField << '\t' << result.queryAssignment[q] << '\t' << best << '\t' << status << '\n';
    }

    seqan3::debug_stream << "[INFO] EM iterations: " << result.iterations << ", reference groups: " << result.groupMembers.size() << '\n';
    seqan3::debug_stream << "[INFO] Peptides unique: " << unique << ", resolved: " << resolved << ", ambiguous: " << ambiguous << ", no hit: " << noHit << ", skipped: " << skipped << '\n';
    seqan3::debug_stream << "[INFO] Wrote " << outputFile << "_reference_report.tsv and " << outputFile << "_peptide_assignments.tsv" << '\n';
}
