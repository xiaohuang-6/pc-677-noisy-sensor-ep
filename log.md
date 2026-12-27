# Revision Log

## Initial Submission (`e61ebc6b6c307919aacb4934d748b5b3c2983964`)

- Submitted `submission/network.json` (`1,031` bytes, SHA-256 `51f0a667d4253f1de4ab99a12d98c6d5f4c0ba86244380730e451509e27e25d4`), passing the unmodified official PC-677 V2 checker with `valid = true`, `level = "A"`, `milestone = "L3"`, `score = 0.0638437019482022`, `entropy_lower = 0.06384370194820219`, `improves_record = true`.
- Preserved redacted session trajectory in `trace/events.jsonl` (`83` events).

## Revision 1 (addressing `needs-changes`, comment `8106091663`)

`submission/network.json` and `trace/events.jsonl` are **unchanged and byte-identical** to commit `e61ebc6b6c307919aacb4934d748b5b3c2983964`.

1. **Theorem 1 hypothesis correction (`QL = L Q_ref`) and 5-state counterexample:**
   - The initial version erroneously claimed that exact stationary timed binary record equivalence implies `QL = L Q_ref` for `L = [1, h, Q h, h * (Q h)] V_ref^-1`, and stated Theorem 1 without that hypothesis.
   - Added `src/verify_counterexample.py` and `certificates/counterexample_5state.json` implementing and verifying the explicit 5-state counterexample suggested by the reviewer: splitting reference state `(+,+)` into two copies with equal outgoing rates and unequal incoming shares (`u = 99/100`, `v = 1/100`, `alpha = 201/500`), then time-reversing the chain. The resulting 5-state chain is irreducible with reciprocal positive support, reproduces the exact stationary timed binary flip record (Krylov algebra dimension `5`, official V2 checker `valid = true, milestone = "L1", score = 1.4004574354500021`), satisfies `pi L = pi_ref`, yet violates `QL = L Q_ref` (`max |QL - L Q_ref| = 98/67 ≈ 1.4627`), has `3` distinct `x`-levels on label `0` vs `2` distinct `y`-levels on label `1`, violates cross-edge `f`-pairing (`f(99/67) = -32 != 2/3`), and attains `x_{0'} = 99/67 ≈ 1.477612 > 3(7+sqrt(5))/22 ≈ 1.259464`. Its entropy production (`1.400457...`) exceeds `sigma(Q_ref) = (1/4) ln 3 ≈ 0.274653`.
   - Updated Theorem 1 in `proof.md`, `README.md`, `src/certify_pc677.py`, and the issue title/body to state `QL = L Q_ref` and `pi L = pi_ref` as **explicit hypotheses** (not consequences of exact record equivalence), verified tie-merging preserves both hypotheses, and explicitly scoped all downstream conclusions (exact `f`-pairing, `n_0 = n_1 = m <= 6`, one-to-one cross-edges, universal range bounds `[-phi, 3(7+sqrt(5))/22]`, the dipole identity, the KKT chord-exclusion certificate on `K_6 U K_6`, the `14 x 14` non-`Z_2` Hessian stability check, and the `m = 2..10` scaling table) to the `QL = L Q_ref` / `f`-paired 12-state class rather than all general realizations.
   - Corrected a rounding digit in `proof.md` Section 1: `sigma(Q_ref) = (1/4) ln 3 = 0.27465307216702742...` (previously printed with final digit `5`).
2. **Honest provenance of the 12-state witness (`#6125`):**
   - Removed every statement claiming `submission/network.json` was "independently constructed from scratch" across the issue title/body, `README.md`, `proof.md`, and `src/build_witness.py`.
   - Explicitly described `submission/network.json` as a **rounding-level refinement of the 12-state network from accepted submission `#6125` (TianyuCodings)**: identical labels and 32-edge support, Newton initialized at 3-decimal rounded coordinates matching `#6125`'s basin (`u0 = (0.763, 0.716, 0.663)`, `p0 = (0.181, 0.041, 0.028, 0.028)`), nearly identical coordinates (`max |dx| = 1.16e-6`, `max |dpi| = 9.25e-7`, `max |dQ_ij| = 2.12e-3`, `max rel |dQ_ij| = 5.19e-5`), and entropy-production gain `1.25407558751e-15` (Arb exact) / `1.26287869051e-15` (`91` IEEE-754 float64 ULPs).
3. **Verification harness and manifest:**
   - Added `verify.sh` (supporting standalone verification and `--tamper`, plus optional `PC677_CHECKER` official-checker checks) and rebuilt `manifest.json` covering all tracked files except `manifest.json`.
   - `trace/events.jsonl` was intentionally left unmodified as the historical session record.

## Revision 2 (addressing `needs-changes`, comment `8109700678`)

`submission/network.json`, `trace/events.jsonl`, `certificates/pc677_summary.json`, and `certificates/counterexample_5state.json` are **unchanged and byte-identical** to commit `452caaa2f00aa74a3ac6d332b180b94cc727cbea` (`submission/network.json` and `trace/events.jsonl` remain byte-identical to initial commit `e61ebc6b6c307919aacb4934d748b5b3c2983964`).

1. **Removed minimizer-attainment claim in Theorem 1 part 3:**
   - Updated Theorem 1 part 3 (statement and proof) and Section 7 in `proof.md`, `README.md`, and Result 2 in the live `#9883` issue body to state only that the **infimum** over the `QL = L Q_ref`, `pi L = pi_ref`, `n <= 12` class **equals the infimum** over the merged realizations with `n_0 = n_1 = m <= 6` and one-to-one cross-label edges `0_i <-> 1_i`.
   - Explicitly noted that existence/attainment of a minimizer across minimizing sequences with diverging intra-label rates, vanishing state masses, colliding levels, or disconnecting limit chains is **not** proved here.
2. **Manifest rebuilt:** Updated `manifest.json` SHA-256 hashes and byte sizes for the modified documentation files.
