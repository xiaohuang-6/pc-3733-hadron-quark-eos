#!/usr/bin/env python3
"""Pure-stdlib validator for PC-003733 primary-source errata ledger.

In default self-contained mode (used in public clean-clone verify.sh, where no
copyrighted arXiv .tex files are redistributed), validates schema completeness,
severity counts, unique IDs, and literal-snippet presence metadata.
With --sources-dir <path>, additionally asserts verbatim substring presence at
the exact recorded file and line number in the locally cached OA arXiv sources.
"""
import argparse
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEDGER = os.path.join(REPO, "data", "errata_ledger.json")

if not __debug__:
    raise RuntimeError("Refusing to run under python -O (assertions disabled)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources-dir", default=None, help="Optional local OA arXiv source directory")
    args = ap.parse_args()

    with open(LEDGER) as f:
        data = json.load(f)

    errata = data["errata"]
    assert data["problem"] == "PC-003733"
    assert data["count"] == len(errata) == 12
    ids = [e["id"] for e in errata]
    assert len(set(ids)) == len(ids) == 12
    major = sum(1 for e in errata if e["severity"] == "major")
    moderate = sum(1 for e in errata if e["severity"] == "moderate")
    minor = sum(1 for e in errata if e["severity"] == "minor")
    assert major == data["major_count"] == 3
    assert moderate == data["moderate_count"] == 3
    assert minor == data["minor_count"] == 6
    assert len(data["verified_ok_audits"]) == 7

    req_keys = {"id", "arxiv", "file", "line", "severity", "category", "literal_snippet", "defect", "correction"}
    for e in errata:
        assert req_keys.issubset(e.keys()), f"missing keys in {e.get('id')}"
        assert isinstance(e["line"], int) and e["line"] >= 1
        assert len(e["literal_snippet"]) >= 12
        assert len(e["defect"]) >= 20
        assert len(e["correction"]) >= 15

    if args.sources_dir:
        hits = 0
        for e in errata:
            fp = os.path.join(args.sources_dir, e["arxiv"], e["file"])
            assert os.path.isfile(fp), f"missing source file: {fp}"
            with open(fp, errors="replace") as f:
                lines = f.readlines()
            line_txt = lines[e["line"] - 1]
            assert e["literal_snippet"] in line_txt, (
                f"{e['id']} snippet not found at {fp}:{e['line']}:\n"
                f"  want: {e['literal_snippet']!r}\n  got : {line_txt!r}"
            )
            hits += 1
        print(f"ERRATA_LITERAL_CHECKS={hits}/{len(errata)}")

    print(f"ERRATA_LEDGER_VALIDATED={len(errata)}/{len(errata)} (major={major}, moderate={moderate}, minor={minor})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
