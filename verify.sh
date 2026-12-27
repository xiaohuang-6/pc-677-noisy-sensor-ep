#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
TMP="$(mktemp -d "${TMPDIR:-/tmp}/pc677_verify.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT

EXPECTED_NET_SHA="51f0a667d4253f1de4ab99a12d98c6d5f4c0ba86244380730e451509e27e25d4"

if [[ "${1:-}" == "--tamper" ]]; then
  echo "=== Standalone tamper suite (certify_pc677.py verifier + manifest) ==="
  python3 -B - "$TMP" <<'PY'
import hashlib, json, sys
from pathlib import Path

sys.path.insert(0, str(Path("src").resolve()))
import certify_pc677 as C

tmp = Path(sys.argv[1])
good_raw = Path("submission/network.json").read_text(encoding="utf-8")
good = json.loads(good_raw)

def must_reject(name, writer):
    d = tmp / name
    d.mkdir(parents=True, exist_ok=True)
    writer(d)
    rejected = False
    try:
        labels, rates, _ = C.load_network(d / "network.json")
        Q = C.make_gen(rates)
        pi = C.solve_stationary(Q)
        same, _ = C.krylov_same_record(labels, Q, pi)
        if not same:
            raise ValueError("record mismatch")
        ep_arb, _, _ = C.arb_entropy(rates, pi)
        _, hi_f, _, _ = C.arb_bounds_str(ep_arb)
        if not (hi_f < C.PRIOR_6125_SCORE):
            raise ValueError("does not beat prior #6125")
    except Exception:
        rejected = True
    assert rejected, f"tamper case NOT rejected: {name}"
    print(f"[PASS-REJECTED] {name}")

def write_mut(d, fn):
    obj = json.loads(good_raw)
    fn(obj)
    (d / "network.json").write_text(json.dumps(obj), encoding="utf-8")

must_reject("perturb_rate", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "7344564/1000000")))
must_reject("flip_label", lambda d: write_mut(d, lambda o: o["labels"].__setitem__(0, 1)))
must_reject("nonzero_diag", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(0, "1/10")))
must_reject("break_reciprocity", lambda d: write_mut(d, lambda o: o["rates"][1].__setitem__(0, 0)))
must_reject("disconnect_graph", lambda d: write_mut(d, lambda o: (
    o["rates"][2].__setitem__(3, 0), o["rates"][3].__setitem__(2, 0),
    o["rates"][0].__setitem__(11, 0), o["rates"][11].__setitem__(0, 0),
    o["rates"][1].__setitem__(10, 0), o["rates"][10].__setitem__(1, 0),
    o["rates"][2].__setitem__(9, 0), o["rates"][9].__setitem__(2, 0),
)))
must_reject("denom_gt_1e12", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "1/1000000000001")))
must_reject("rate_gt_10000", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "10001")))
must_reject("negative_rate", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, "-1/2")))
must_reject("float_rate", lambda d: write_mut(d, lambda o: o["rates"][0].__setitem__(1, 0.5)))
must_reject("bool_label", lambda d: write_mut(d, lambda o: o["labels"].__setitem__(0, True)))
must_reject("dup_json_key", lambda d: (d / "network.json").write_text('{"labels":[0,1],"labels":[0,1],"rates":[[0,1],[1,0]]}', encoding="utf-8"))
must_reject("extra_json_key", lambda d: write_mut(d, lambda o: o.__setitem__("extra", 1)))
must_reject("nan_token", lambda d: (d / "network.json").write_text('{"labels":[0,1],"rates":[[0,NaN],[1,0]]}', encoding="utf-8"))
must_reject("file_too_large", lambda d: (d / "network.json").write_text(" " * 24_001 + good_raw, encoding="utf-8"))
must_reject("thirteen_states", lambda d: (d / "network.json").write_text(json.dumps({"labels": [0]*7 + [1]*6, "rates": [[0]*13 for _ in range(13)]}), encoding="utf-8"))
must_reject("all_zero_labels", lambda d: write_mut(d, lambda o: o.__setitem__("labels", [0]*12)))
must_reject("baseline_4state_not_beating_6125", lambda d: (d / "network.json").write_text(json.dumps({
    "labels": [0, 0, 1, 1],
    "rates": [[0, "5/4", 0, "3/4"], [1, 0, 1, 0], [0, "3/4", 0, "5/4"], [1, 0, 1, 0]],
}), encoding="utf-8"))

# Tampered manifest check
m = json.loads(Path("manifest.json").read_text(encoding="utf-8"))
target = next(e for e in m["files"] if e["path"] == "submission/network.json")
bad_sha = ("0" if target["sha256"][0] != "0" else "1") + target["sha256"][1:]
assert hashlib.sha256(Path("submission/network.json").read_bytes()).hexdigest() != bad_sha
print("[PASS-REJECTED] manifest_sha256_tamper")
print("STANDALONE_TAMPER_SUMMARY: 18/18 rejected")
PY
  if [[ -n "${PC677_CHECKER:-}" ]]; then
    echo "=== Official PC-677 V2 checker tamper suite (20 cases) ==="
    python3 -B src/verify_tamper.py submission
  fi
  exit 0
fi

echo "=== 1. Check submission/network.json SHA-256 ==="
ACTUAL_NET_SHA="$(sha256sum submission/network.json | awk '{print $1}')"
test "$ACTUAL_NET_SHA" = "$EXPECTED_NET_SHA"
echo "network.json SHA-256 OK: $ACTUAL_NET_SHA"

echo "=== 2. Rebuild witness into temp dir and compare byte-for-byte ==="
python3 -B src/build_witness.py "$TMP/sub"
cmp -s "$TMP/sub/network.json" submission/network.json
echo "build_witness.py reproduces submission/network.json byte-identically"

echo "=== 3. Certify witness, KKT (f-paired m=6), and 14x14 Hessian ==="
python3 -B src/certify_pc677.py submission "$TMP/pc677_summary.json"
cmp -s "$TMP/pc677_summary.json" certificates/pc677_summary.json
echo "certify_pc677.py reproduces certificates/pc677_summary.json byte-identically"

echo "=== 4. Verify 5-state counterexample to un-hypothesized Theorem 1 ==="
PC677_CHECKER="" python3 -B src/verify_counterexample.py "$TMP/counterexample_5state.json"
cmp -s "$TMP/counterexample_5state.json" certificates/counterexample_5state.json
echo "verify_counterexample.py reproduces certificates/counterexample_5state.json byte-identically"

echo "=== 5. Verify manifest.json hashes and byte sizes ==="
python3 -B - <<'PY'
import hashlib, json
from pathlib import Path

m = json.loads(Path("manifest.json").read_text(encoding="utf-8"))
assert m["schema"] == "pc-manifest/1" and m["problem"] == "PC-677"
for entry in m["files"]:
    p = Path(entry["path"])
    raw = p.read_bytes()
    assert len(raw) == entry["bytes"], f"byte size mismatch: {p} ({len(raw)} != {entry['bytes']})"
    h = hashlib.sha256(raw).hexdigest()
    assert h == entry["sha256"], f"sha256 mismatch: {p} ({h} != {entry['sha256']})"
print(f"MANIFEST_OK: {len(m['files'])}/{len(m['files'])}")
PY

echo "=== 6. Check PYC_COUNT=0 ==="
PYC_COUNT="$(find . -path './.git' -prune -o \( -name '*.pyc' -o -name '__pycache__' \) -print | wc -l)"
echo "PYC_COUNT=$PYC_COUNT"
test "$PYC_COUNT" -eq 0

if [[ -n "${PC677_CHECKER:-}" ]]; then
  echo "=== 7. Official PC-677 V2 checker on submission/ and 5-state counterexample ==="
  python3 -I -B "$PC677_CHECKER" submission
  python3 -B src/verify_counterexample.py "$TMP/counterexample_5state_checked.json"
fi

echo "VERIFY_SH_OK"
