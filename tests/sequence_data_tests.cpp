#include "CascadiaMzmlReader.h"
#include "CascadiaOutput.h"
#include "CascadiaPeptideTokenizer.h"
#include "test_directory.hpp"
#include <gtest/gtest.h>

TEST(Peptide, PreservesModificationPositionsAcrossOutputFormats) {
    auto tokenizer = CascadiaPeptideTokenizer::from_bundle(
        "#cascadia-bundle-v1\n$\t0\nM\t131.040485\nM[Oxidation]\t147.035399\n[+25.980265]-\t25.980265\n");
    auto ids = torch::tensor({0, 4, 3, 1, 2});
    EXPECT_EQ(tokenizer.ssl_sequence(ids), "[+25.980265]-M[+15.99]");
    EXPECT_NEAR(tokenizer.peptide_mz(ids, 2), 96.520391, 1e-5);
    auto details = cascadia_peptide_details("[Acetyl]-AM[Oxidation]C-[Amidated]");
    EXPECT_TRUE(details.valid);
    EXPECT_EQ(details.sequence, "AMC");
    EXPECT_EQ(details.modifications, "Acetyl@N-term, Oxidation@2, Amidated@C-term");
    EXPECT_FALSE(cascadia_peptide_details("A-C").valid);
    EXPECT_FALSE(cascadia_peptide_details("A?").valid);
    EXPECT_THROW(cascadia_peptide_details("M["), std::runtime_error);
    EXPECT_THROW(cascadia_fasta_header({}, "none"), std::runtime_error);
    EXPECT_EQ(cascadia_header_value("run 5%.mzML"), "run%205%25.mzML");
}

TEST(Peptide, RejectsAmbiguousVocabularyAndInvalidMassInputs) {
    for (auto row : {"M", "$\t0", "A\tnan", "\t1"}) {
        SCOPED_TRACE(row);
        EXPECT_THROW(CascadiaPeptideTokenizer::from_bundle(std::string("#cascadia-bundle-v1\n$\t0\n") + row),
                     std::runtime_error);
    }
    EXPECT_THROW(CascadiaPeptideTokenizer::from_bundle(""), std::runtime_error);
    EXPECT_THROW(CascadiaPeptideTokenizer::from_bundle("#cascadia-bundle-v1\nA\t71"), std::invalid_argument);
    auto tokenizer = CascadiaPeptideTokenizer::from_bundle("#cascadia-bundle-v1\n$\t0\nM[Oxidation]\t147");
    auto ids = torch::tensor({2});
    EXPECT_THROW(tokenizer.ssl_sequence(ids), std::runtime_error);
    EXPECT_THROW(tokenizer.peptide_mz(ids, 0), std::runtime_error);
    EXPECT_THROW(tokenizer.peptide_mz(torch::tensor({9}), 2), std::runtime_error);
    EXPECT_THROW(tokenizer.detokenize(ids), std::invalid_argument);
    EXPECT_EQ(tokenizer.detokenize(torch::tensor({{0, 9, 1, 9}})).at(0), "<UNK:9>");
    auto legacy = CascadiaPeptideTokenizer::massivekb();
    EXPECT_EQ(legacy.stop_token_id(), 1);
    EXPECT_EQ(legacy.vocab_size_with_padding(), 29);
    EXPECT_THROW(legacy.peptide_mz(ids, 2), std::runtime_error);
}

TEST(Mzml, DecodesMixedPrecisionAndAlignsChargesWithTensorRows) {
    CascadiaMzmlReader reader;
    auto scans = reader.read(MEGAPX_MZML);
    ASSERT_EQ(scans.size(), 3u);
    EXPECT_DOUBLE_EQ(scans[0].retention_time_seconds, 60);
    EXPECT_DOUBLE_EQ(scans[1].retention_time_seconds, 60.2);
    EXPECT_EQ(scans[0].mz.at(1), 509.5);
    EXPECT_EQ(scans[1].intensity.at(1), 16);
    auto candidates = reader.build_augmented_spectra(scans, {});
    auto batch = reader.to_tensors(candidates);
    EXPECT_EQ(batch.charges, (std::vector<int>{2, 3, 4}));
    ASSERT_EQ(batch.spectra.size(1), 4);
    EXPECT_NEAR(batch.precursors[0][0].item<float>(), 1993.95634, 0.001);
    EXPECT_NEAR(batch.spectra[0].select(1, 1).sum().item<float>(), 1, 1e-6);
    EXPECT_TRUE(reader.build_augmented_spectra({scans[1]}, {}).empty());
    EXPECT_THROW(reader.build_augmented_spectra(scans, {150, 1, 1}), std::runtime_error);
}

TEST(Mzml, NormalizesDensePeakWindowsAndRetainsBothIsolationCenters) {
    CascadiaMzmlReader reader;
    auto scans = reader.read(MEGAPX_MZML);
    scans[1].mz.clear();
    scans[1].intensity.clear();
    for (int i = 1; i <= 160; ++i) {
        scans[1].mz.push_back(i);
        scans[1].intensity.push_back(i);
    }
    auto second = scans[1];
    second.isolation_target_mz += 1;
    scans.push_back(second);
    auto candidates = reader.build_augmented_spectra(scans, {150, 1, 2});
    ASSERT_EQ(candidates.size(), 2u);
    EXPECT_EQ(candidates[0].precursor_mz, 500);
    EXPECT_EQ(candidates[1].precursor_mz, 501);
    ASSERT_EQ(candidates[0].peaks.size(), 152u);
    EXPECT_EQ(candidates[0].peaks.front()[0], 11);
    double total = 0;
    for (const auto& peak : candidates[0].peaks) total += peak[1];
    EXPECT_NEAR(total, 1, 1e-6);
}

TEST(Mzml, ReportsMalformedSpectrumMetadataAndBinaryArrays) {
    TestDirectory tmp;
    const auto file = tmp.path / "invalid.mzML";
    CascadiaMzmlReader reader;
    EXPECT_THROW(reader.read(file), std::runtime_error);
    struct Change { std::string from, to, error; };
    for (const Change& change : {
            Change{"UO:0000031", "unknown", "Unsupported scan time unit"},
            {"scan start time", "unknown", "lacks scan start time"},
            {"64-bit float", "unknown", "Unsupported mzML binary precision"},
            {"zlib compression", "MS-Numpress linear prediction compression", "MS-Numpress"},
            {"eJxjYAACh3oHEMVwo94BAA3MApc=", "AAAA", "zlib inflate failed"},
            {"defaultArrayLength=\"2\"", "defaultArrayLength=\"3\"", "array length disagrees"},
            {"m/z array", "unrelated array", "m/z and intensity lengths differ"}}) {
        SCOPED_TRACE(change.from);
        auto xml = read_file(MEGAPX_MZML);
        auto offset = xml.find(change.from);
        ASSERT_NE(offset, std::string::npos);
        xml.replace(offset, change.from.size(), change.to);
        std::ofstream(file) << xml;
        try {
            reader.read(file);
            ADD_FAILURE() << "Expected invalid mzML to fail";
        } catch (const std::runtime_error& error) {
            EXPECT_NE(std::string(error.what()).find(change.error), std::string::npos) << error.what();
        }
    }
}

TEST(Mzml, ReadsWrappedBase64AndIgnoresEmptyAncillaryArrays) {
    TestDirectory tmp;
    auto xml = read_file(MEGAPX_MZML);
    auto payload = xml.find("eJxjYAACh3oH");
    ASSERT_NE(payload, std::string::npos);
    xml.insert(payload + 5, "\n ");
    auto end = xml.find("</binaryDataArrayList>");
    ASSERT_NE(end, std::string::npos);
    xml.insert(end, "<binaryDataArray><cvParam name=\"m/z array\"/><binary></binary></binaryDataArray>");
    auto file = tmp.path / "wrapped.mzML";
    std::ofstream(file) << xml;
    auto scans = CascadiaMzmlReader().read(file);
    ASSERT_EQ(scans.size(), 3u);
    EXPECT_EQ(scans[0].mz.at(1), 509.5);
}
