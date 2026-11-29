#include "hibf_util.hpp"

void HIBF::multiIndexing(const std::string& matrixFilePath, const std::string& blackList, const std::string& inputFastaFile, const std::string& queryFileName, uint8_t kMerSize,
                         int minScore, uint8_t threads, bool minimiser, uint8_t windowSize, uint64_t numberOfHashFunctionsIn, uint64_t splitSize, const std::string& outputFile,
                         double threshold, uint8_t droppedLength)
{
    using traits = seqan3::sequence_file_input_default_traits_aa;
    std::vector<std::string> outliers;
    loadBlackList(blackList, outliers);
    Mutate mutate(matrixFilePath);
    const auto hash_kmers = seqan3::views::kmer_hash(seqan3::ungapped{kMerSize});
    std::vector<std::vector<uint64_t>> queries;
    size_t skippedQueries = 0;
    for (auto& record : seqan3::sequence_file_input<traits>{queryFileName}) {
        // Keep a slot for every input record: the summary uses the original FASTA order.
        auto& hashes = queries.emplace_back();
        if (record.sequence().size() < kMerSize + droppedLength) {
            ++skippedQueries;
            continue;
        }
        for (auto hash : record.sequence() | hash_kmers)
            hashes.push_back(hash);
    }

    seqan3::debug_stream << "[INFO] Number of queries: " << queries.size() << '\n';
    seqan3::sequence_file_input<traits> references{inputFastaFile};
    std::ofstream assigned(outputFile);
    std::ofstream summary(outputFile + "_query_summary.tsv");
    if (!assigned || !summary)
        throw std::runtime_error("Cannot create multi_indexing reports for " + outputFile);
    summary << "query_index\tn_hit_references\n";
    std::vector<size_t> totalHits(queries.size());
    std::vector<std::string> headers;
    std::vector<std::vector<uint64_t>> bins;
    size_t batch = 0;
    auto writeBatch = [&] {
        ++batch;
        seqan3::debug_stream << "[INFO] Building IBF number: " << batch << " || (" << bins.size() << " bins)\n";
        auto ibf = buildSingleIBF(std::move(bins), numberOfHashFunctionsIn);
        auto agent = ibf.counting_agent<uint64_t>();
        std::vector<size_t> hits(headers.size());
        for (size_t q = 0; q < queries.size(); ++q) {
            if (queries[q].empty()) continue;
            const auto required = static_cast<uint64_t>(std::floor(threshold * queries[q].size()));
            const auto& counts = agent.bulk_count(queries[q]);
            for (size_t r = 0; r < headers.size(); ++r) {
                if (counts[r] >= required) {
                    ++hits[r];
                    ++totalHits[q];
                }
            }
        }
        for (size_t r = 0; r < headers.size(); ++r) {
            const double percent = queries.empty() ? 0.0 : 100.0 * hits[r] / queries.size();
            assigned << headers[r] << " \t " << hits[r] << '\t' << queries.size() << '\t' << percent << '\n';
        }
        bins.clear();
        headers.clear();
    };

    size_t excluded = 0;
    size_t referenceCount = 0;
    for (auto& record : references) {
        ++referenceCount;
        if (record.sequence().size() < kMerSize) {
            seqan3::debug_stream << "[STEP-ERROR] Sequence is shorter than K-mer: " << record.id() << '\n';
            continue;
        }
        if (std::any_of(outliers.begin(), outliers.end(), [&](const auto& pattern) {
                return record.id().find(pattern) != std::string::npos;
            })) {
            ++excluded;
            continue;
        }
        std::string sequence;
        for (auto residue : record.sequence()) sequence += seqan3::to_char(residue);
        bins.push_back(mutate.mutateSingleSequenceHashes(kMerSize, sequence, minScore, threads, minimiser, windowSize));
        headers.push_back(record.id());
        if (bins.size() == splitSize) writeBatch();
    }
    if (!bins.empty()) writeBatch();

    for (size_t q = 0; q < totalHits.size(); ++q)
        summary << q << '\t' << totalHits[q] << '\n';
    seqan3::debug_stream << "[INFO] Number of references: " << referenceCount << '\n'
                         << "[INFO] Total unique queries across all IBFs: " << std::count(totalHits.begin(), totalHits.end(), 1u) << '\n'
                         << "[INFO] Maximum IBF Size: " << maxIBFSize << " GBytes\n"
                         << "[INFO] Total number of detected outliers: " << excluded << '\n'
                         << "[INFO] Number of skipped sequences (size < k): " << skippedQueries << '\n';
}
