#ifndef PEPTIDE_ASSIGNMENT_HPP_
#define PEPTIDE_ASSIGNMENT_HPP_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

/*
 * @struct PeptideCandidate
 * @brief One reference that passed the k-mer threshold for a peptide.
 */
struct PeptideCandidate
{
    uint64_t reference{0u};  ///< Global reference index (order of indexed references).
    uint64_t count{0u};      ///< Number of peptide k-mers found in the reference bin.
};

/*
 * @struct AssignmentParams
 * @brief EM settings for resolving shared peptides.
 */
struct AssignmentParams
{
    double minPosterior{0.9};       ///< Minimum posterior to assign a peptide to one group.
    double pseudoCount{0.1};        ///< Added to unique counts when initialising abundances.
    double tolerance{1e-6};         ///< Stop when no abundance changes more than this.
    uint32_t maxIterations{1000u};  ///< Upper bound on EM iterations.
};

/*
 * @struct AssignmentResult
 * @brief EM output on reference groups (references with identical peptide evidence).
 */
struct AssignmentResult
{
    static constexpr int64_t unassigned{-1};

    std::vector<int64_t> referenceGroup;                          ///< Group per reference, -1 without candidates.
    std::vector<std::vector<uint64_t>> groupMembers;               ///< References in each group.
    std::vector<double> groupLength;                               ///< Mean reference length (k-mers) per group.
    std::vector<uint64_t> uniquePeptides;                          ///< Peptides whose only candidate is this group.
    std::vector<uint64_t> sharedPeptides;                          ///< Peptides shared with other groups.
    std::vector<double> expectedPeptides;                          ///< EM expected number of peptides per group.
    std::vector<uint64_t> assignedPeptides;                        ///< Peptides assigned with posterior >= minPosterior.
    std::vector<double> abundance;                                 ///< Length-normalised abundance, sums to 1.
    std::vector<std::vector<std::pair<uint64_t, double>>> queryPosteriors; ///< (group, posterior) per query.
    std::vector<int64_t> queryAssignment;                          ///< Assigned group per query, -1 if none.
    uint32_t iterations{0u};
};

/*
 * @fn assignPeptidesEM
 * @brief Resolve peptides hitting several references with expectation maximisation.
 * @signature AssignmentResult assignPeptidesEM(const std::vector<std::vector<PeptideCandidate>>& candidates, const std::vector<uint64_t>& queryKmers, const std::vector<uint64_t>& referenceLengths, const AssignmentParams& params);
 * @param candidates references passing the threshold for each query.
 * @param queryKmers number of k-mers of each query.
 * @param referenceLengths number of k-mers of each reference (unmutated sequence).
 * @param params EM settings.
 * @return Group-level abundances and per-query posteriors.
 * @throws None.
 *
 * References with identical evidence (same queries with the same k-mer counts) cannot be
 * distinguished and are merged into one group. A peptide from group g is modelled with
 * P(g | q) ~ pi_g * w(q, g) / L_g, where w is the matched k-mer fraction and L_g the length.
 */
inline AssignmentResult assignPeptidesEM(const std::vector<std::vector<PeptideCandidate>>& candidates,
                                         const std::vector<uint64_t>& queryKmers,
                                         const std::vector<uint64_t>& referenceLengths,
                                         const AssignmentParams& params = {})
{
    AssignmentResult result;
    const uint64_t numberOfReferences = referenceLengths.size();
    const uint64_t numberOfQueries = candidates.size();

    // Evidence of each reference: sorted (query, count) pairs.
    std::vector<std::vector<std::pair<uint64_t, uint64_t>>> evidence(numberOfReferences);
    for (uint64_t q = 0; q < numberOfQueries; ++q)
        for (const auto& candidate : candidates[q])
            evidence[candidate.reference].emplace_back(q, candidate.count);

    // Group indistinguishable references.
    result.referenceGroup.assign(numberOfReferences, AssignmentResult::unassigned);
    std::map<std::vector<std::pair<uint64_t, uint64_t>>, uint64_t> groupOfEvidence;
    for (uint64_t r = 0; r < numberOfReferences; ++r)
    {
        if (evidence[r].empty()) continue;
        auto [it, inserted] = groupOfEvidence.try_emplace(evidence[r], result.groupMembers.size());
        if (inserted) result.groupMembers.emplace_back();
        result.groupMembers[it->second].push_back(r);
        result.referenceGroup[r] = static_cast<int64_t>(it->second);
    }

    const uint64_t numberOfGroups = result.groupMembers.size();
    result.groupLength.assign(numberOfGroups, 0.0);
    for (uint64_t g = 0; g < numberOfGroups; ++g)
    {
        for (const auto r : result.groupMembers[g])
            result.groupLength[g] += static_cast<double>(std::max<uint64_t>(referenceLengths[r], 1u));
        result.groupLength[g] /= static_cast<double>(result.groupMembers[g].size());
    }

    // Per query: (group, weight / length), one entry per group.
    std::vector<std::vector<std::pair<uint64_t, double>>> queryGroups(numberOfQueries);
    for (uint64_t q = 0; q < numberOfQueries; ++q)
    {
        for (const auto& candidate : candidates[q])
        {
            const auto g = static_cast<uint64_t>(result.referenceGroup[candidate.reference]);
            const bool seen = std::any_of(queryGroups[q].begin(), queryGroups[q].end(),
                                          [g](const auto& entry) { return entry.first == g; });
            if (seen) continue;
            const double weight = static_cast<double>(candidate.count) / static_cast<double>(std::max<uint64_t>(queryKmers[q], 1u));
            queryGroups[q].emplace_back(g, weight / result.groupLength[g]);
        }
    }

    result.uniquePeptides.assign(numberOfGroups, 0u);
    result.sharedPeptides.assign(numberOfGroups, 0u);
    uint64_t assignableQueries{0u};
    for (const auto& groups : queryGroups)
    {
        if (groups.empty()) continue;
        assignableQueries += 1;
        for (const auto& [g, weight] : groups)
            (groups.size() == 1 ? result.uniquePeptides[g] : result.sharedPeptides[g]) += 1;
    }

    // pi_g: fraction of peptides generated by group g, initialised from unique evidence.
    std::vector<double> pi(numberOfGroups, 0.0);
    double total{0.0};
    for (uint64_t g = 0; g < numberOfGroups; ++g)
    {
        pi[g] = static_cast<double>(result.uniquePeptides[g]) + params.pseudoCount;
        total += pi[g];
    }
    for (auto& value : pi) value /= total;

    result.queryPosteriors.assign(numberOfQueries, {});
    std::vector<double> expected(numberOfGroups, 0.0);
    for (result.iterations = 1; result.iterations <= params.maxIterations; ++result.iterations)
    {
        std::fill(expected.begin(), expected.end(), 0.0);

        // E-step: share every peptide among its groups.
        for (uint64_t q = 0; q < numberOfQueries; ++q)
        {
            auto& posteriors = result.queryPosteriors[q];
            posteriors.clear();
            double sum{0.0};
            for (const auto& [g, weight] : queryGroups[q])
            {
                posteriors.emplace_back(g, pi[g] * weight);
                sum += pi[g] * weight;
            }
            for (auto& [g, posterior] : posteriors)
            {
                posterior = sum > 0.0 ? posterior / sum : 1.0 / static_cast<double>(posteriors.size());
                expected[g] += posterior;
            }
        }

        // M-step: new peptide fractions.
        double change{0.0};
        for (uint64_t g = 0; g < numberOfGroups; ++g)
        {
            const double updated = expected[g] / static_cast<double>(assignableQueries);
            change = std::max(change, std::abs(updated - pi[g]));
            pi[g] = updated;
        }
        if (change < params.tolerance) break;
    }
    result.iterations = std::min(result.iterations, params.maxIterations);
    result.expectedPeptides = expected;

    // Final assignment of each peptide.
    result.assignedPeptides.assign(numberOfGroups, 0u);
    result.queryAssignment.assign(numberOfQueries, AssignmentResult::unassigned);
    for (uint64_t q = 0; q < numberOfQueries; ++q)
    {
        const auto& posteriors = result.queryPosteriors[q];
        if (posteriors.empty()) continue;
        const auto best = std::max_element(posteriors.begin(), posteriors.end(),
                                           [](const auto& a, const auto& b) { return a.second < b.second; });
        if (best->second >= params.minPosterior)
        {
            result.queryAssignment[q] = static_cast<int64_t>(best->first);
            result.assignedPeptides[best->first] += 1;
        }
    }

    // Length-normalised abundance (peptides per k-mer), normalised to 1.
    result.abundance.assign(numberOfGroups, 0.0);
    double abundanceSum{0.0};
    for (uint64_t g = 0; g < numberOfGroups; ++g)
    {
        result.abundance[g] = pi[g] / result.groupLength[g];
        abundanceSum += result.abundance[g];
    }
    if (abundanceSum > 0.0)
        for (auto& value : result.abundance) value /= abundanceSum;

    return result;
}

#endif /* PEPTIDE_ASSIGNMENT_HPP_ */
