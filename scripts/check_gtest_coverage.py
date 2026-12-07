#!/usr/bin/env python3
"""Run a component's GoogleTests with fresh counters and enforce 95% line coverage."""

import argparse
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SEQUENCE_FILES = (
    "CascadiaPipeline.cpp", "CascadiaMzmlReader.cpp", "CascadiaPeptideTokenizer.cpp",
    "CascadiaSequenceForward.cpp", "CascadiaOutput.h", "CascadiaRunStats.h",
)
# Shared sources also implement unrelated search commands. Select the complete
# functions called by multi_indexing, including their lambdas and cold paths.
SEARCH_FILES = {
    "hibf/multi_indexing.cpp": (),
    "hibf/peptide_assignment.hpp": (),
    "hibf/hibf_util.cpp": ("HIBF::HIBF", "HIBF::~HIBF", "HIBF::buildSingleIBF", "HIBF::computeBinSizeIBF"),
    "hibf/hibf_util.hpp": ("HIBF::loadBlackList",),
    "mutate/mutate.cpp": ("Mutate::Mutate", "Mutate::~Mutate", "Mutate::loadMatrix",
                          "Mutate::processMatrix", "Mutate::compareAminoAcids", "Mutate::scoreSetter",
                          "Mutate::scoreGetter", "Mutate::scoring", "Mutate::mutateSingleSequenceHashes"),
    "mutate/mutate.hpp": ("PairHash::operator()", "Mutate::hashQMer"),
    "mutate/sequence.hpp": ("AminoAcidsProcessing::mapCharToIndex", "AminoAcidsProcessing::convertIndexToAminoAcid"),
    "megax_util/minimiser_hashes.hpp": (),
}


def llvm(tool):
    if shutil.which(tool):
        return tool
    return subprocess.check_output(["xcrun", "--find", tool], text=True).strip()


def sequence(build, tmp):
    binary = build / "sequence_tests"
    raw = tmp / "sequence.profraw"
    subprocess.run([binary], env={**os.environ, "LLVM_PROFILE_FILE": str(raw)}, check=True)
    profile = tmp / "sequence.profdata"
    subprocess.run([llvm("llvm-profdata"), "merge", "-sparse", raw, "-o", profile], check=True)
    files = [ROOT / "src_libtorch" / name for name in SEQUENCE_FILES]
    report = subprocess.check_output([llvm("llvm-cov"), "export", binary, "-summary-only",
                                      "-instr-profile", profile, *files])
    result = {}
    for entry in json.loads(report)["data"][0]["files"]:
        lines = entry["summary"]["lines"]
        result[Path(entry["filename"]).name] = (lines["covered"], lines["count"])
    if set(result) != set(SEQUENCE_FILES):
        raise RuntimeError("Incomplete instrumentation for sequencing")
    return result


def search(build, tmp, gcov):
    subprocess.run([build / "test/multi_indexing_tests"], check=True, env={
        **os.environ, "GCOV_PREFIX": str(tmp), "GCOV_PREFIX_STRIP": "0"})
    lines = {file: {} for file in SEARCH_FILES}
    found = {file: set() for file in SEARCH_FILES}
    for unit in ("multi_indexing", "hibf_util", "mutate"):
        notes, = build.rglob(unit + ".cpp.gcno")
        counts, = tmp.rglob(unit + ".cpp.gcda")
        counts.with_suffix(".gcno").symlink_to(notes)
        subprocess.run([gcov, "--json-format", counts], cwd=tmp, stdout=subprocess.DEVNULL, check=True)
        with gzip.open(tmp / (unit + ".cpp.gcov.json.gz")) as report:
            for entry in json.load(report)["files"]:
                path = Path(entry["file"]).resolve()
                if not path.is_relative_to(ROOT / "src"):
                    continue
                name = path.relative_to(ROOT / "src").as_posix()
                if name not in lines:
                    continue
                ranges = []
                for fn in entry["functions"]:
                    for method in SEARCH_FILES[name]:
                        # Templated operator() has template arguments before its parameter list.
                        if method + "(" in fn["demangled_name"] or method + "<" in fn["demangled_name"]:
                            ranges.append(range(fn["start_line"], fn["end_line"] + 1))
                            found[name].add(method)
                for item in entry["lines"]:
                    n = item["line_number"]
                    if not SEARCH_FILES[name] or any(n in span for span in ranges):
                        lines[name][n] = lines[name].get(n, False) or item["count"] > 0
    for name, methods in SEARCH_FILES.items():
        if not lines[name] or found[name] != set(methods):
            raise RuntimeError(f"Incomplete instrumentation for {name}: {set(methods) - found[name]}")
    return {name: (sum(data.values()), len(data)) for name, data in lines.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("component", choices=["sequence", "multi_indexing"])
    parser.add_argument("build", type=Path)
    parser.add_argument("--gcov", default="gcov", help="gcov matching the search build's GCC")
    args = parser.parse_args()
    build = args.build.resolve()
    with tempfile.TemporaryDirectory(prefix="megapx-coverage-") as directory:
        tmp = Path(directory)
        result = sequence(build, tmp) if args.component == "sequence" else search(build, tmp, args.gcov)
    for name, (hit, total) in result.items():
        print(f"{name:34} {hit:4}/{total:<4} {100 * hit / total:6.2f}%")
    hits, total = map(sum, zip(*result.values()))
    print(f"{args.component} line coverage: {hits}/{total} ({100 * hits / total:.2f}%, minimum 95%)")
    return int(hits * 100 < total * 95)


if __name__ == "__main__":
    raise SystemExit(main())
