#include "hibf_util.hpp"
#include "test_directory.hpp"
#include <gtest/gtest.h>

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
