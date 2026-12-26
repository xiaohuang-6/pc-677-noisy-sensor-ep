#!/usr/bin/env python3
"""20-case adversarial tamper suite against the unmodified official PC-677 checker."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def run_checker(checker_path, sub_dir):
    proc = subprocess.run(
        [sys.executable, "-I", "-B", str(checker_path), str(sub_dir)],
        capture_output=True,
        text=True,
        check=False,
    )
    return json.loads(proc.stdout.strip().splitlines()[-1])


def make_ref_network():
    return {
        "labels": [0, 0, 1, 1],
        "rates": [
            [0, 1, 0, "1/2"],
            [1, 0, "3/2", 0],
            [0, "1/2", 0, 1],
            ["3/2", 0, 1, 0],
        ],
    }


def make_baseline_4state():
    return {
        "labels": [0, 0, 1, 1],
        "rates": [
            [0, "5/4", 0, "3/4"],
            [1, 0, 1, 0],
            [0, "3/4", 0, "5/4"],
            [1, 0, 1, 0],
        ],
    }


def main():
    checker_path = Path(os.environ["PC677_CHECKER"])
    good_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("submission")
    good_raw = (good_dir / "network.json").read_text(encoding="utf-8")
    good = json.loads(good_raw)

    cases = []

    def add(name, writer, expect_fn):
        cases.append((name, writer, expect_fn))

    add("01_valid_witness", lambda d: (d / "network.json").write_text(good_raw),
        lambda v: v["valid"] is True and v["milestone"] == "L3" and v["improves_record"] is True and v["score"] < 0.06384370194820346)
    add("02_valid_baseline_4state_L2", lambda d: (d / "network.json").write_text(json.dumps(make_baseline_4state())),
        lambda v: v["valid"] is True and v["milestone"] == "L2" and v["improves_record"] is False)
    add("03_valid_ref_4state_L1", lambda d: (d / "network.json").write_text(json.dumps(make_ref_network())),
        lambda v: v["valid"] is True and v["milestone"] == "L1" and v["improves_record"] is False and v["score"] > 0.27)

    def write_mut(d, fn):
        obj = json.loads(good_raw)
        fn(obj)
        (d / "network.json").write_text(json.dumps(obj))

    add("04_perturb_rate_breaks_record", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "7344564/1000000")),
        lambda v: v["valid"] is False)
    add("05_flip_single_label", lambda d: write_mut(d, lambda o: o["labels"].__setitem__(0, 1)),
        lambda v: v["valid"] is False)
    add("06_nonzero_diagonal", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(0, "1/10")),
        lambda v: v["valid"] is False)
    add("07_break_reciprocal_support", lambda d: write_mut(d, lambda o: o["rates"][1].__setitem__(0, 0)),
        lambda v: v["valid"] is False)
    add("08_disconnect_graph", lambda d: write_mut(d, lambda o: (o["rates"][2].__setitem__(3, 0), o["rates"][3].__setitem__(2, 0), o["rates"][0].__setitem__(11, 0), o["rates"][11].__setitem__(0, 0), o["rates"][1].__setitem__(10, 0), o["rates"][10].__setitem__(1, 0), o["rates"][2].__setitem__(9, 0), o["rates"][9].__setitem__(2, 0))),
        lambda v: v["valid"] is False)
    add("09_denom_too_large", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "1/1000000000001")),
        lambda v: v["valid"] is False)
    add("10_rate_above_10000", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "10001")),
        lambda v: v["valid"] is False)
    add("11_negative_rate", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "-1/2")),
        lambda v: v["valid"] is False)
    add("12_float_rate", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, 0.5)),
        lambda v: v["valid"] is False)
    add("13_boolean_label", lambda d: write_mut(d, lambda o: o["labels"].__setitem__(0, True)),
        lambda v: v["valid"] is False)
    add("14_duplicate_json_key", lambda d: (d / "network.json").write_text('{"labels":[0,1],"labels":[0,1],"rates":[[0,1],[1,0]]}'),
        lambda v: v["valid"] is False)
    add("15_extra_json_key", lambda d: write_mut(d, lambda o: o.__setitem__("extra", 1)),
        lambda v: v["valid"] is False)
    add("16_nan_token", lambda d: (d / "network.json").write_text('{"labels":[0,1],"rates":[[0,NaN],[1,0]]}'),
        lambda v: v["valid"] is False)
    add("17_file_too_large", lambda d: (d / "network.json").write_text(" " * 24_001 + good_raw),
        lambda v: v["valid"] is False)
    add("18_thirteen_states", lambda d: (d / "network.json").write_text(json.dumps({"labels": [0]*7 + [1]*6, "rates": [[0]*13 for _ in range(13)]})),
        lambda v: v["valid"] is False)
    add("19_all_zero_labels", lambda d: write_mut(d, lambda o: o.__setitem__("labels", [0]*12)),
        lambda v: v["valid"] is False)
    add("20_permuted_valid_witness_same_score", lambda d: (
        (lambda perm: (d / "network.json").write_text(json.dumps({
            "labels": [good["labels"][i] for i in perm],
            "rates": [[good["rates"][i][j] for j in perm] for i in perm],
        })))(list(reversed(range(12))))
    ), lambda v: v["valid"] is True and v["milestone"] == "L3" and v["score"] == 0.0638437019482022)

    passed = 0
    results = []
    with tempfile.TemporaryDirectory(prefix="pc677_tamper_") as tmp:
        for name, writer, expect_fn in cases:
            case_dir = Path(tmp) / name
            case_dir.mkdir()
            writer(case_dir)
            verdict = run_checker(checker_path, case_dir)
            ok = bool(expect_fn(verdict))
            if ok:
                passed += 1
            results.append({"case": name, "ok": ok, "valid": verdict.get("valid"), "milestone": verdict.get("milestone"), "score": verdict.get("score")})
            print(f"[{'PASS' if ok else 'FAIL'}] {name}: valid={verdict.get('valid')} ms={verdict.get('milestone')} score={verdict.get('score')}")

    print(f"TAMPER_SUMMARY: {passed}/{len(cases)}")
    assert passed == len(cases), f"tamper failed: {passed}/{len(cases)}"


if __name__ == "__main__":
    main()
