#include "CascadiaPipeline.h"
#include "CascadiaSequenceForward.h"
#include "test_directory.hpp"
#include <gtest/gtest.h>
#include <torch/script.h>
#include <sstream>

namespace fs = std::filesystem;

class Sequence : public ::testing::Test {
protected:
    TestDirectory tmp;
    fs::path out = tmp.path / "results";
    fs::path reference = tmp.path / "reference.fasta";
    fs::path model = tmp.path / "fixture.pt";
    std::vector<std::string> args{"megapx_sequence", "--sequence", MEGAPX_MZML, "--model",
                                  model.string(), "--out", out.string(), "--threads", "1"};

    // Ten prolines give m/z 495.28 at charge two, inside the fixture's 500 +/- 10 window.
    void save_model(const std::string& forward_result = "spectra") {
        torch::jit::Module module("Fixture");
        module.define(R"(
            def encode_spectra(self, spectra: Tensor):
                return (spectra, spectra)
            def decode_tokens(self, memory: Tensor, mask: Tensor, precursors: Tensor, tokens: Tensor):
                logits = torch.zeros([tokens.size(0), 1, 3])
                if tokens.size(1) < 10:
                    logits[:, :, 2] = 20.
                else:
                    logits[:, :, 1] = 20.
                return logits
        )");
        module.define("def forward(self, spectra: Tensor, precursors: Tensor, tokens: Tensor):\n"
                      "    return " + forward_result + "\n");
        module.save(model.string(), {{"cascadia.vocab.tsv", "#cascadia-bundle-v1\n$\t0\nP\t97.052764\n"},
                                     {"cascadia.metadata.json", "{\"fixture\":true}"}});
    }

    int run(std::vector<std::string> extra = {}) {
        auto command = args;
        command.insert(command.end(), extra.begin(), extra.end());
        std::vector<const char*> argv;
        for (const auto& arg : command) argv.push_back(arg.c_str());
        return cascadia_cli(static_cast<int>(argv.size()), argv.data());
    }
};

TEST_F(Sequence, WritesAcceptedPeptideAndRetainsRejectedChargeInCandidates) {
    save_model();
    auto dump = tmp.path / "batch.pt";
    ASSERT_EQ(run({"--device", "cpu", "--batch-size", "1", "--limit", "2", "--max-charge", "4",
                   "--scan-width", "1", "--top-peaks", "10", "--max-length", "12",
                   "--jit-optimize", "off", "--dump-tensors", dump.string()}), 0);
    std::istringstream table(read_file(out / "candidates.tsv"));
    std::string header, accepted, rejected, extra;
    ASSERT_TRUE(std::getline(table, header));
    ASSERT_TRUE(std::getline(table, accepted));
    ASSERT_TRUE(std::getline(table, rejected));
    EXPECT_FALSE(std::getline(table, extra));
    EXPECT_EQ(accepted.find("0\t2\t"), 0u);
    EXPECT_NE(accepted.find("\tPPPPPPPPPP\t"), std::string::npos);
    EXPECT_NE(accepted.find("\taccepted"), std::string::npos);
    EXPECT_EQ(rejected.find("1\t3\t"), 0u);
    EXPECT_NE(rejected.find("\tprecursor_mass"), std::string::npos);
    auto fasta = read_file(out / "peptides.fasta");
    EXPECT_NE(fasta.find("\nPPPPPPPPPP\n"), std::string::npos);
    EXPECT_NE(read_file(out / "predictions.ssl").find("\t0\t2\tPPPPPPPPPP\t"), std::string::npos);
    EXPECT_EQ(read_file(out / "model.json"), "{\"fixture\":true}\n");
    EXPECT_GT(fs::file_size(dump), 0u);
    EXPECT_EQ(run(), 1);
    EXPECT_EQ(read_file(out / "peptides.fasta"), fasta);
}

TEST_F(Sequence, TokenModeRequiresStopBeforeExport) {
    save_model();
    ASSERT_EQ(run({"--output-mode", "token", "--max-length", "10", "--limit", "1"}), 0);
    EXPECT_NE(read_file(out / "candidates.tsv").find("\tlength_limit\n"), std::string::npos);
    EXPECT_TRUE(read_file(out / "peptides.fasta").empty());
}

TEST_F(Sequence, PassesPeptidesAndOutputPathsToSearch) {
    save_model();
    std::ofstream(reference) << ">polyproline\nPPPPPPPPPP\n";
    const auto search = tmp.path / "search";
    std::ofstream(search) << "#!/bin/sh\n"
        "test \"$1\" = multi_indexing && test \"$2\" = -i && test -f \"$3\" && "
        "test \"$4\" = -m && test -f \"$5\" && test \"$6\" = -f && test \"$8\" = -F || exit 2\n"
        "sed -n '2p' \"$7\" > \"$9\"\n";
    fs::permissions(search, fs::perms::owner_all);
    ASSERT_EQ(run({"--search", "--megapx", search.string(), "--search-mode", "multi_indexing",
                   "--limit", "1", "--", "-i", reference.string(), "-m", MEGAPX_MATRIX}), 0);
    EXPECT_EQ(read_file(out / "search.tsv"), "PPPPPPPPPP\n");
    EXPECT_TRUE(fs::exists(out / "search.log"));
}

TEST_F(Sequence, ReportsInvalidArgumentsBeforeCreatingOutput) {
    std::ofstream(model) << "unused";
    const std::vector<std::pair<std::vector<std::string>, std::string>> invalid{
        {{"--batch-size", "0"}, "positive integer"}, {{"--limit"}, "Missing value"},
        {{"--jit-optimize", "yes"}, "on or off"}, {{"--output-mode", "other"}, "python or token"},
        {{"--score-threshold", "0.3x"}, "Invalid score"}, {{"--score-threshold", "nan"}, "between 0 and 1"},
        {{"--model", "weights.ckpt"}, "Export it once"}, {{"--unknown"}, "Unknown sequencing argument"},
        {{"--search"}, "Supply --megapx"}, {{"--", "-i"}, "require --search"},
        {{"--search", "--megapx", model.string(), "--", "-f"}, "managed by --sequence"},
        {{"--search", "--megapx", model.string(), "--", "-i"}, "Missing search path"},
        {{"--search", "--megapx", model.string(), "--", "-m", model.string()}, "needs reference"}
    };
    for (const auto& [options, diagnostic] : invalid) {
        SCOPED_TRACE(diagnostic);
        std::ostringstream errors;
        auto previous = std::cerr.rdbuf(errors.rdbuf());
        int status = run(options);
        std::cerr.rdbuf(previous);
        EXPECT_EQ(status, 1);
        EXPECT_NE(errors.str().find(diagnostic), std::string::npos);
        EXPECT_FALSE(fs::exists(out));
    }
}

TEST_F(Sequence, HelpWorksWithoutInputs) {
    args.resize(1);
    EXPECT_EQ(run(), 0);
    EXPECT_EQ(run({"--help"}), 0);
    EXPECT_EQ(run({"--threads", "1"}), 1);
}

TEST_F(Sequence, ForwardReturnsLogitsAndOptionalPredictions) {
    CascadiaModelConfig config;
    config.model_path = model;
    config.device = "cpu";
    auto spectra = torch::arange(16).reshape({2, 2, 4}).to(torch::kFloat);
    auto precursors = torch::ones({2, 2});
    auto tokens = torch::zeros({2, 1}, torch::kInt64);
    save_model("(spectra, precursors, tokens)");
    CascadiaSequenceForward runner(config);
    EXPECT_FALSE(runner.loaded());
    EXPECT_THROW(runner.forward(spectra, precursors, tokens), std::logic_error);
    runner.load();
    EXPECT_TRUE(runner.loaded());
    EXPECT_EQ(runner.config().model_path, model);
    const auto output = runner.forward(spectra, precursors, tokens);
    EXPECT_TRUE(output.token_logits.equal(spectra));
    EXPECT_TRUE(output.precursor_prediction.equal(precursors));
    EXPECT_TRUE(output.fragment_logits.equal(tokens));
    EXPECT_TRUE(runner.next_token_logits(spectra, precursors, tokens).equal(spectra.select(1, 1)));
    // Some bundles return the next-token logits directly.
    save_model("precursors");
    runner.load();
    EXPECT_TRUE(runner.next_token_logits(spectra, precursors, tokens).equal(precursors));
    EXPECT_FALSE(runner.forward(spectra, precursors, tokens).fragment_logits.defined());
    EXPECT_THROW(runner.forward(tokens, precursors, tokens), std::invalid_argument);
    EXPECT_THROW(runner.forward(spectra, spectra, tokens), std::invalid_argument);
    EXPECT_THROW(runner.forward(spectra, precursors, spectra), std::invalid_argument);
    EXPECT_THROW(runner.forward(spectra, precursors, tokens.slice(0, 0, 1)), std::invalid_argument);
    EXPECT_THROW(runner.greedy_decode(spectra, precursors, runner.tokenizer(), 0), std::invalid_argument);
}

TEST_F(Sequence, RejectsIncompatibleModelOutputs) {
    CascadiaModelConfig config;
    config.model_path = model;
    config.device = "cpu";
    for (const auto* result : {"1", "()", "(1, spectra)", "torch.zeros([2])"}) {
        SCOPED_TRACE(result);
        save_model(result);
        CascadiaSequenceForward runner(config);
        runner.load();
        EXPECT_THROW(runner.next_token_logits(torch::ones({2, 1, 4}), torch::ones({2, 2}),
                                              torch::zeros({2, 0})), std::runtime_error);
    }
}

TEST_F(Sequence, TokenModeStopsAndAppliesStrictConfidenceCutoff) {
    save_model();
    ASSERT_EQ(run({"--output-mode", "token", "--score-threshold", "1", "--limit", "1"}), 0);
    EXPECT_NE(read_file(out / "candidates.tsv").find("\tlow_confidence\n"), std::string::npos);
    EXPECT_TRUE(read_file(out / "peptides.fasta").empty());
}

TEST_F(Sequence, ReportsSearchFailureAndKeepsAcceptedPeptides) {
    save_model();
    std::ofstream(reference) << ">polyproline\nPPPPPPPPPP\n";
    auto search = tmp.path / "search";
    std::ofstream(search) << "#!/bin/sh\necho 'search error' >&2\nexit 7\n";
    fs::permissions(search, fs::perms::owner_all);
    ASSERT_EQ(run({"--limit", "1", "--search", "--megapx", search.string(), "--",
                   "-i", reference.string(), "-m", MEGAPX_MATRIX}), 1);
    EXPECT_EQ(read_file(out / "search.log"), "search error\n");
    EXPECT_NE(read_file(out / "peptides.fasta").find("\nPPPPPPPPPP\n"), std::string::npos);
    EXPECT_NE(read_file(out / "memory.txt").find("failed"), std::string::npos);
}

#ifdef MEGAPX_TEST_SEARCH
TEST_F(Sequence, SearchesAcceptedPeptideAgainstReferenceDatabase) {
    save_model();
    std::ofstream(reference) << ">polyproline\nPPPPPPPPPP\n>other\nACDEFGHIKL\n";
    const auto blacklist = tmp.path / "exclude.txt";
    std::ofstream{blacklist};
    auto status = run({"--limit", "1", "--search", "--megapx", MEGAPX_TEST_SEARCH, "--",
                       "-i", reference.string(), "-m", MEGAPX_MATRIX, "-b", blacklist.string(),
                       "-q", "3", "-s", "100", "-M", "1", "-D", "1", "-t", "1", "-Z", "0"});
    ASSERT_EQ(status, 0) << read_file(out / "search.log");
    EXPECT_EQ(read_file(out / "search.tsv"), "polyproline \t 1\t1\t100\nother \t 0\t1\t0\n");
    EXPECT_EQ(read_file(out / "search.tsv_query_summary.tsv"), "query_index\tn_hit_references\n0\t1\n");
}
#endif
