#!/usr/bin/env python3
"""Exact verification of a 5-state counterexample showing that exact record
equivalence does NOT imply Q L = L Q_ref (or the conclusions of Theorem 1).

Construction:
Start with the 4-state reference chain Q_ref on states (0a, 0b, 1a, 1b) with
labels (0, 0, 1, 1) and stationary distribution pi_ref = (5/16, 3/16, 5/16, 3/16).
Split reference state 0a = (+,+) into two copies 0' and 0'' (both label 0) with
stationary masses alpha*(5/16) and (1-alpha)*(5/16), identical outgoing rates
(1 to 0b, 1/2 to 1b), and unequal incoming flux shares u from 0b and v from 1b
satisfying 2u + 3v = 5*alpha (taking u = 99/100, v = 1/100, alpha = 201/500).
The forward 5-state chain Q_fwd is strongly lumpable onto Q_ref and has exact
record equivalence. Time-reversing Q_fwd yields Q_rev (same stationary
distribution, irreducible, reciprocal positive support). Because the stationary
binary flip record of Q_ref is time-reversible, Q_rev reproduces the exact
stationary timed binary flip record, yet:
  - Q_rev L != L Q_ref (max |Q_rev L - L Q_ref| = 98/67 ~ 1.4627),
  - Krylov observable-algebra dimension is 5 (not 4),
  - Label 0 has 3 distinct x-levels while label 1 has 2 distinct y-levels,
  - Cross-jump pairing fails: state 0' (x = 99/67) jumps only to state 1b
    (y = 2/3), whereas f(99/67) = -32 != 2/3,
  - x_{0'} = 99/67 ~ 1.477612 exceeds 3*(7 + sqrt(5))/22 ~ 1.259464.
Its entropy production (~1.400457) is far above sigma(Q_ref) and 0.063844, so
it does not improve the dissipation bound.
"""

from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import flint

sys.path.insert(0, str(Path(__file__).resolve().parent))
import certify_pc677 as C

flint.ctx.dps = 100
ZERO = Fraction(0)
ONE = Fraction(1)


def vmat(M, h):
    sz = len(h)
    v0 = [ONE] * sz
    v1 = [Fraction(x) for x in h]
    v2 = [sum((M[i][j] * v1[j] for j in range(sz)), ZERO) for i in range(sz)]
    v3 = [v1[i] * v2[i] for i in range(sz)]
    return [[v0[i], v1[i], v2[i], v3[i]] for i in range(sz)]


def fmt_rate(r):
    if r == ZERO:
        return 0
    if r.denominator == 1:
        return int(r.numerator)
    return f"{r.numerator}/{r.denominator}"


def f_map(x):
    return Fraction(3) * (ONE - x) / (Fraction(3) - Fraction(2) * x)


def build_counterexample(u=Fraction(99, 100), v=Fraction(1, 100)):
    assert ZERO < u < ONE and ZERO < v < ONE
    alpha = (2 * u + 3 * v) / 5
    labels = [0, 0, 0, 1, 1]
    pi_tilde = [
        alpha * Fraction(5, 16),
        (ONE - alpha) * Fraction(5, 16),
        Fraction(3, 16),
        Fraction(5, 16),
        Fraction(3, 16),
    ]
    F_fwd = [[ZERO] * 5 for _ in range(5)]
    F_fwd[0][2] = pi_tilde[0] * ONE
    F_fwd[0][4] = pi_tilde[0] * Fraction(1, 2)
    F_fwd[1][2] = pi_tilde[1] * ONE
    F_fwd[1][4] = pi_tilde[1] * Fraction(1, 2)
    F_fwd[2][0] = pi_tilde[2] * ONE * u
    F_fwd[2][1] = pi_tilde[2] * ONE * (ONE - u)
    F_fwd[2][3] = pi_tilde[2] * Fraction(3, 2)
    F_fwd[3][4] = pi_tilde[3] * ONE
    F_fwd[3][2] = pi_tilde[3] * Fraction(1, 2)
    F_fwd[4][3] = pi_tilde[4] * ONE
    F_fwd[4][0] = pi_tilde[4] * Fraction(3, 2) * v
    F_fwd[4][1] = pi_tilde[4] * Fraction(3, 2) * (ONE - v)

    for i in range(5):
        assert sum(F_fwd[i], ZERO) == sum((F_fwd[j][i] for j in range(5)), ZERO)

    rates_fwd = [[F_fwd[i][j] / pi_tilde[i] if i != j else ZERO for j in range(5)] for i in range(5)]
    rates_rev = [[F_fwd[j][i] / pi_tilde[i] if i != j else ZERO for j in range(5)] for i in range(5)]
    return labels, rates_fwd, rates_rev, pi_tilde, u, v, alpha


def main():
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("certificates/counterexample_5state.json")
    labels, rates_fwd, rates_rev, pi_tilde, u, v, alpha = build_counterexample()

    Q_ref = C.make_gen(C.REF_RATES)
    pi_ref = C.solve_stationary(Q_ref)
    Q_fwd = C.make_gen(rates_fwd)
    Q_rev = C.make_gen(rates_rev)
    pi_fwd = C.solve_stationary(Q_fwd)
    pi_rev = C.solve_stationary(Q_rev)
    assert pi_fwd == pi_tilde and pi_rev == pi_tilde

    # Verify reciprocal positive support and irreducibility
    for i in range(5):
        assert rates_rev[i][i] == ZERO
        for j in range(i):
            assert bool(rates_rev[i][j]) == bool(rates_rev[j][i])
    seen = {0}
    stack = [0]
    while stack:
        a = stack.pop()
        for b, r in enumerate(rates_rev[a]):
            if r and b not in seen:
                seen.add(b)
                stack.append(b)
    assert len(seen) == 5

    # Forward lumpability onto Q_ref
    L_fwd = [
        [ONE, ZERO, ZERO, ZERO],
        [ONE, ZERO, ZERO, ZERO],
        [ZERO, ONE, ZERO, ZERO],
        [ZERO, ZERO, ONE, ZERO],
        [ZERO, ZERO, ZERO, ONE],
    ]
    assert C.mat_mul(Q_fwd, L_fwd) == C.mat_mul(L_fwd, Q_ref)
    assert [sum((pi_fwd[i] * L_fwd[i][j] for i in range(5)), ZERO) for j in range(4)] == pi_ref

    # Reference time-reversal has the exact same stationary timed binary record
    rates_ref_rev = [
        [(pi_ref[j] * C.REF_RATES[j][i] / pi_ref[i]) if i != j else ZERO for j in range(4)]
        for i in range(4)
    ]
    Q_ref_rev = C.make_gen(rates_ref_rev)
    pi_ref_rev = C.solve_stationary(Q_ref_rev)
    ref_rev_same, ref_rev_dim = C.krylov_same_record(list(C.REF_LABELS), Q_ref_rev, pi_ref_rev)
    assert ref_rev_same and ref_rev_dim == 4

    # Exact record equivalence for Q_fwd and Q_rev
    fwd_same, fwd_dim = C.krylov_same_record(labels, Q_fwd, pi_fwd)
    rev_same, rev_dim = C.krylov_same_record(labels, Q_rev, pi_rev)
    assert fwd_same and fwd_dim == 4
    assert rev_same and rev_dim == 5

    # Canonical matrix L for Q_rev
    L = C.mat_mul(vmat(Q_rev, labels), C.mat_inv(vmat(Q_ref, C.REF_LABELS)))
    piL = [sum((pi_rev[i] * L[i][j] for i in range(5)), ZERO) for j in range(4)]
    assert piL == pi_ref
    QL = C.mat_mul(Q_rev, L)
    LR = C.mat_mul(L, Q_ref)
    ql_eq_lr = QL == LR
    assert not ql_eq_lr

    max_diff = max((abs(QL[i][j] - LR[i][j]), i, j, QL[i][j] - LR[i][j]) for i in range(5) for j in range(4))
    x_vals = [L[i][0] for i in range(3)]
    y_vals = [L[i][2] for i in range(3, 5)]
    assert len(set(x_vals)) == 3 and len(set(y_vals)) == 2

    # Check cross-jump mismatch and upper range violation
    # 5-state indices: 0=0', 1=0'', 2=0b, 3=1a, 4=1b (reference state 1b = y_vals[1])
    cross_targets_0 = [j for j in (3, 4) if rates_rev[0][j] > ZERO]
    assert cross_targets_0 == [4]
    f_x0 = f_map(x_vals[0])
    assert f_x0 != y_vals[1]

    upper_arb = flint.arb(3) * (7 + flint.arb(5).sqrt()) / 22
    x0_arb = C.frac_to_arb(x_vals[0])
    assert bool(x0_arb > upper_arb)

    ep_rev_arb, _, _ = C.arb_entropy(rates_rev, pi_rev)
    ep_fwd_arb, _, _ = C.arb_entropy(rates_fwd, pi_fwd)
    ref_ep_arb = flint.arb(3).log() / 4
    assert bool(ep_rev_arb > ref_ep_arb)

    payload = {
        "labels": labels,
        "rates": [[fmt_rate(r) for r in row] for row in rates_rev],
    }

    checker_verdict = None
    checker_env = os.environ.get("PC677_CHECKER")
    if checker_env:
        with tempfile.TemporaryDirectory(prefix="pc677_ce5_") as td:
            (Path(td) / "network.json").write_text(json.dumps(payload, separators=(",", ":")) + "\n", encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, "-I", "-B", checker_env, td],
                capture_output=True,
                text=True,
                check=False,
            )
            checker_verdict = json.loads(proc.stdout.strip().splitlines()[-1])
            assert checker_verdict["valid"] is True and checker_verdict["milestone"] == "L1"

    summary = {
        "purpose": "Counterexample showing exact record equivalence does NOT imply QL = L Q_ref, pairing, r = s, or x <= 3(7+sqrt(5))/22",
        "parameters": {"u": str(u), "v": str(v), "alpha": str(alpha)},
        "network": payload,
        "stationary_pi": [str(p) for p in pi_rev],
        "max_denominator": max(r.denominator for row in rates_rev for r in row),
        "max_rate_f64": max(float(r) for row in rates_rev for r in row),
        "forward_lumpable_onto_Qref": True,
        "reference_reversal_same_record": True,
        "reference_reversal_krylov_dim": ref_rev_dim,
        "forward_same_record": True,
        "forward_krylov_dim": fwd_dim,
        "reversed_same_record": True,
        "reversed_krylov_dim": rev_dim,
        "piL_eq_piref": True,
        "QL_eq_LQref": ql_eq_lr,
        "max_abs_QL_minus_LQref_exact": str(max_diff[0]),
        "signed_QL_minus_LQref_max_entry_exact": str(max_diff[3]),
        "max_abs_QL_minus_LQref_entry": [max_diff[1], max_diff[2]],
        "max_abs_QL_minus_LQref_f64": float(max_diff[0]),
        "state_order": ["0'", "0''", "0b", "1a", "1b"],
        "x_coords_exact": [str(x) for x in x_vals],
        "x_coords_f64": [round(float(x), 12) for x in x_vals],
        "y_coords_exact": [str(y) for y in y_vals],
        "y_coords_f64": [round(float(y), 12) for y in y_vals],
        "distinct_x_count": len(set(x_vals)),
        "distinct_y_count": len(set(y_vals)),
        "state_0_prime_cross_target_index": cross_targets_0[0],
        "state_0_prime_cross_target_name": "1b",
        "state_0_prime_cross_target_y": str(y_vals[1]),
        "f_of_x0_prime": str(f_x0),
        "theorem1_upper_bound_f64": float(upper_arb),
        "x0_prime_minus_upper_bound_f64": float(x0_arb - upper_arb),
        "entropy_rev_arb_36d": ep_rev_arb.str(36, radius=False),
        "entropy_fwd_arb_36d": ep_fwd_arb.str(36, radius=False),
        "entropy_ref_arb_36d": ref_ep_arb.str(36, radius=False),
        "exceeds_reference_entropy": True,
    }
    if checker_verdict is not None:
        summary["official_checker_verdict"] = checker_verdict

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "valid_counterexample": True,
        "QL_eq_LQref": ql_eq_lr,
        "reversed_same_record": rev_same,
        "reversed_krylov_dim": rev_dim,
        "distinct_x_count": len(set(x_vals)),
        "distinct_y_count": len(set(y_vals)),
        "x0_prime": str(x_vals[0]),
        "x0_prime_f64": float(x_vals[0]),
        "theorem1_upper_bound_f64": float(upper_arb),
        "entropy_rev_arb_18d": ep_rev_arb.str(18, radius=False),
        "official_checker_valid": checker_verdict["valid"] if checker_verdict else None,
    }))


if __name__ == "__main__":
    main()
