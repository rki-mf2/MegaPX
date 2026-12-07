#include "hibf_util.hpp"
#include "test_directory.hpp"
#include <gtest/gtest.h>
#include <map>
#include <sstream>

class MultiIndexing : public ::testing::Test {
protected:
    TestDirectory tmp;
    std::filesystem::path refs = tmp.path / "references.fasta";
    std::filesystem::path queries = tmp.path / "queries.fasta";
    std::filesystem::path blacklist = tmp.path / "exclude.txt";
    std::filesystem::path report = tmp.path / "hits.tsv";

    void search(size_t split, double threshold = 1.0, uint8_t dropped = 0) {
        HIBF index;
        index.multiIndexing(MEGAPX_MATRIX, blacklist.string(), refs.string(), queries.string(),
                            3, 100, 1, false, 3, 2, split, report.string(), threshold, dropped);
    }
};

TEST_F(MultiIndexing, ReportsAreIndependentOfReferenceBatchSize) {
    std::ofstream(refs) << ">first\nACDEFGHI\n>too_short\nAC\n>second\nACDEFGHI\n"
                           ">third\nKLMNPQRS\n>excluded-last\nACDEFGHI\n";
    std::ofstream(queries) << ">shared\nACDEF\n>short\nACD\n>unique\nKLMNP\n>missing\nWWWWW\n";
    std::ofstream(blacklist) << "excluded\n";
    for (auto split : {1, 2, 8}) {
        SCOPED_TRACE(split);
        search(split, 1.0, 1);
        EXPECT_EQ(read_file(report), "first \t 1\t4\t25\nsecond \t 1\t4\t25\nthird \t 1\t4\t25\n");
        EXPECT_EQ(read_file(report.string() + "_query_summary.tsv"),
                  "query_index\tn_hit_references\n0\t2\n1\t0\n2\t1\n3\t0\n");
    }
}

TEST_F(MultiIndexing, MatchAtTheThresholdCounts) {
    std::ofstream(refs) << ">ref\nACDEFGHI\n";
    std::ofstream(queries) << ">one_of_two\nACDW\n";
    std::ofstream{blacklist};
    search(1, 0.5);
    EXPECT_EQ(read_file(report), "ref \t 1\t1\t100\n");
    search(1, 1.0);
    EXPECT_EQ(read_file(report), "ref \t 0\t1\t0\n");
}

TEST_F(MultiIndexing, WritesZeroCountsWhenEveryReferenceIsExcluded) {
    std::ofstream(refs) << ">control\nACDEFGHI\n";
    std::ofstream(queries) << ">peptide\nACDEF\n";
    std::ofstream(blacklist) << "control\n";
    search(1);
    EXPECT_TRUE(read_file(report).empty());
    EXPECT_EQ(read_file(report.string() + "_query_summary.tsv"), "query_index\tn_hit_references\n0\t0\n");
}

TEST_F(MultiIndexing, IncludesSubstitutionWhenItsMatrixScoreReachesCutoff) {
    std::ofstream(refs) << ">ref\nACD\n";
    std::ofstream(queries) << ">substitution\nACN\n";
    std::ofstream{blacklist};
    HIBF index;
    // BLOSUM62 gives A/A = 4, C/C = 9 and D/N = 1.
    for (int cutoff : {14, 15}) {
        SCOPED_TRACE(cutoff);
        index.multiIndexing(MEGAPX_MATRIX, blacklist.string(), refs.string(), queries.string(),
                            3, cutoff, 1, false, 3, 2, 1, report.string(), 1.0, 0);
        EXPECT_EQ(read_file(report), cutoff == 14 ? "ref \t 1\t1\t100\n" : "ref \t 0\t1\t0\n");
    }
}

TEST_F(MultiIndexing, FindsRetainedMinimiser) {
    std::ofstream(refs) << ">ref\nACDEFGHI\n";
    std::ofstream(queries) << ">first_kmer\nACD\n";
    std::ofstream{blacklist};
    HIBF index;
    index.multiIndexing(MEGAPX_MATRIX, blacklist.string(), refs.string(), queries.string(),
                        3, 100, 1, true, 4, 2, 1, report.string(), 1.0, 0);
    EXPECT_EQ(read_file(report), "ref \t 1\t1\t100\n");
}

TEST_F(MultiIndexing, ReportsUnwritableOutput) {
    std::ofstream(refs) << ">ref\nACDEFGHI\n";
    std::ofstream(queries) << ">peptide\nACDEF\n";
    std::ofstream{blacklist};
    report = tmp.path / "missing directory" / "hits.tsv";
    EXPECT_THROW(search(1), std::runtime_error);
}

TEST_F(MultiIndexing, EmptyQueryFileProducesZeroReferenceCoverage) {
    std::ofstream(refs) << ">ref\nACDEFGHI\n";
    std::ofstream{queries};
    std::ofstream{blacklist};
    search(1);
    EXPECT_EQ(read_file(report), "ref \t 0\t0\t0\n");
    EXPECT_EQ(read_file(report.string() + "_query_summary.tsv"), "query_index\tn_hit_references\n");
}

TEST_F(MultiIndexing, SplitSizeZeroIsTreatedAsOne) {
    std::ofstream(refs) << ">first\nACDEFGHI\n>second\nKLMNPQRS\n";
    std::ofstream(queries) << ">peptide\nACDEF\n";
    std::ofstream{blacklist};
    search(0);
    EXPECT_EQ(read_file(report), "first \t 1\t1\t100\nsecond \t 0\t1\t0\n");
}

TEST_F(MultiIndexing, EmResolvesSharedPeptidesAndReportsEveryQuery) {
    // A and A_copy are identical; B only shares ACDEF with them; C and D share RSTVW equally.
    std::ofstream(refs) << ">A\nACDEFGHIK\n>A_copy\nACDEFGHIK\n>B\nACDEFMNPQ\n>C\nRSTVWYEEE\n>D\nRSTVWYQQQ\n";
    std::ofstream(queries) << ">only_A\nDEFGH\n>A_or_B\nACDEF\n>only_C\nVWYEE\n>only_D\nVWYQQ\n"
                              ">C_or_D\nRSTVW\n>short\nAC\n>missing\nWWWWW\n";
    std::ofstream{blacklist};
    for (uint8_t threads : {1, 2}) {
        SCOPED_TRACE(int(threads));
        HIBF index;
        index.multiIndexing(MEGAPX_MATRIX, blacklist.string(), refs.string(), queries.string(),
                            3, 100, threads, false, 3, 2, 2, report.string(), 1.0, 0, "EM");

        std::vector<std::string> status;
        std::istringstream peptides(read_file(report.string() + "_peptide_assignments.tsv"));
        std::string line;
        std::getline(peptides, line);
        while (std::getline(peptides, line)) status.push_back(line.substr(line.rfind('\t') + 1));
        EXPECT_EQ(status, (std::vector<std::string>{"unique", "resolved", "unique", "unique", "ambiguous", "skipped", "no_hit"}));

        std::istringstream references(read_file(report.string() + "_reference_report.tsv"));
        std::map<std::string, std::pair<std::string, std::string>> groupOf;  // id -> (group, group size)
        std::getline(references, line);
        while (std::getline(references, line)) {
            std::istringstream fields(line);
            std::string group, index, id, size;
            std::getline(fields, group, '\t'); std::getline(fields, index, '\t');
            std::getline(fields, id, '\t'); std::getline(fields, size, '\t');
            groupOf[id] = {group, size};
        }
        EXPECT_EQ(groupOf["A"], groupOf["A_copy"]);
        EXPECT_EQ(groupOf["A"].second, "2");
        EXPECT_NE(groupOf["A"].first, groupOf["B"].first);

        std::istringstream main(read_file(report));
        std::map<std::string, double> expected;
        while (std::getline(main, line)) {
            const auto split = line.find(" \t ");
            expected[line.substr(0, split)] = std::stod(line.substr(split + 3));
        }
        ASSERT_EQ(expected.size(), 5u);
        EXPECT_NEAR(expected["A"], 1.0, 1e-3);      // two peptides shared by the two identical copies
        EXPECT_NEAR(expected["B"], 0.0, 1e-3);      // loses ACDEF to A
        EXPECT_NEAR(expected["C"], 1.5, 1e-3);      // unique peptide plus half of RSTVW
        EXPECT_NEAR(expected["D"], 1.5, 1e-3);
    }
}
