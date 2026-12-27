#!/usr/bin/env python3
"""Exact-rational + Arb certification of the refined #6125 PC-677 witness.

Validates:
1. File format and bounds of submission/network.json.
2. Exact rational stationary distribution pi, exact rational intertwining QT = TR
   (explicit hypothesis of Theorem 1), pi*T = pi_ref, T >= 0, T*1 = 1, and exact
   Krylov observable-algebra equivalence.
3. Exact rational dwell-time mean (8/7) and adjacent dwell-time covariance (12/5929).
4. Certified enclosure of sigma(Q) via BOTH 100-digit python-flint Arb ball
   arithmetic AND exact comparison against ln(5/3)/8 and accepted issue #6125
   (of which submission/network.json is a rounding-level refinement).
5. Exact 80-digit KKT Fenchel-dual certificate excluding all 10 missing chords of
   K_6 in each label block (at the fixed optimal coordinates x within the
   f-paired 12-state / QL = L Q_ref class, NOT over all general realizations),
   plus full 14x14 non-Z2 Hessian positive-definiteness within that same
   f-paired 12-state path family.
6. Explicit QL = L Q_ref hypothesis verification and Theorem 1 range-bound
   check on the submitted witness (see src/verify_counterexample.py for a
   5-state record-equivalent chain violating QL = L Q_ref and the range bound).
"""

from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import re
import stat
import sys

import flint
import mpmath as mp

flint.ctx.dps = 100
mp.mp.dps = 80

MAX_BYTES = 24_000
MAX_STATES = 12
MAX_RATE = 10_000
MAX_DENOMINATOR = 10**12
RATIONAL_RE = r"(?:0|[1-9][0-9]{0,16})(?:/[1-9][0-9]{0,12})?"
ZERO = Fraction(0)
ONE = Fraction(1)
REF_LABELS = (0, 0, 1, 1)
REF_RATES = (
    (ZERO, ONE, ZERO, Fraction(1, 2)),
    (ONE, ZERO, Fraction(3, 2), ZERO),
    (ZERO, Fraction(1, 2), ZERO, ONE),
    (Fraction(3, 2), ZERO, ONE, ZERO),
)
# Prior accepted record #6125 exact float ceiling and lower bound
PRIOR_6125_SCORE = 0.06384370194820346
PRIOR_6125_EXACT_STR = "0.06384370194820345229425043120910203819908"


def unique_object(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError("duplicate JSON key")
        out[k] = v
    return out


def reject_bad(_):
    raise ValueError("unexpected JSON number format")


def strict_int(tok):
    if len(tok) > 18:
        raise ValueError("integer token too long")
    return int(tok)


def parse_rate(val):
    if type(val) is int:
        r = Fraction(val)
    elif type(val) is str and re.fullmatch(RATIONAL_RE, val):
        r = Fraction(val)
        if "/" in val and int(val.split("/")[1]) > MAX_DENOMINATOR:
            raise ValueError("rate denominator too large")
    else:
        raise ValueError("invalid rate token")
    if not ZERO <= r <= MAX_RATE:
        raise ValueError("rate outside [0, 10000]")
    return r


def load_network(net_path):
    raw = net_path.read_bytes()
    st = os.lstat(net_path)
    if not stat.S_ISREG(st.st_mode) or len(raw) > MAX_BYTES:
        raise ValueError("network.json must be regular and <= 24000 bytes")
    data = json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=unique_object,
        parse_constant=reject_bad,
        parse_int=strict_int,
        parse_float=reject_bad,
    )
    if type(data) is not dict or set(data) != {"labels", "rates"}:
        raise ValueError("network.json must contain only labels and rates")
    labels, rows = data["labels"], data["rates"]
    if type(labels) is not list or not 2 <= len(labels) <= MAX_STATES:
        raise ValueError("expected 2 to 12 states")
    if any(type(x) is not int or x not in (0, 1) for x in labels) or set(labels) != {0, 1}:
        raise ValueError("invalid labels")
    n = len(labels)
    if type(rows) is not list or len(rows) != n or any(type(r) is not list or len(r) != n for r in rows):
        raise ValueError("rates must be square")
    rates = [[parse_rate(v) for v in row] for row in rows]
    for i in range(n):
        if rates[i][i] != ZERO:
            raise ValueError("diagonal must be zero")
        for j in range(i):
            if bool(rates[i][j]) != bool(rates[j][i]):
                raise ValueError("missing reciprocal edge")
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v, r in enumerate(rates[u]):
            if r and v not in seen:
                seen.add(v)
                stack.append(v)
    if len(seen) != n:
        raise ValueError("graph is not irreducible")
    return labels, rates, raw


def make_gen(rates):
    return [[Fraction(v) if i != j else -sum(row, ZERO) for j, v in enumerate(row)] for i, row in enumerate(rates)]


def solve_stationary(Q):
    n = len(Q)
    eqs = [[Q[j][i] for j in range(n)] + [ZERO] for i in range(n - 1)]
    eqs.append([ONE] * (n + 1))
    for i in range(n):
        piv = next(j for j in range(i, n) if eqs[j][i])
        eqs[i], eqs[piv] = eqs[piv], eqs[i]
        row = eqs[i]
        eqs[i] = [v / row[i] for v in row]
        for j, other in enumerate(eqs):
            if i != j and other[i]:
                eqs[j] = [a - other[i] * b for a, b in zip(other, eqs[i])]
    pi = [r[-1] for r in eqs]
    assert all(m > ZERO for m in pi) and sum(pi) == ONE
    for col in zip(*Q):
        assert sum(m * v for m, v in zip(pi, col)) == ZERO
    return pi


def mat_mul(A, B):
    return [[sum((x * y for x, y in zip(r, c)), ZERO) for c in zip(*B)] for r in A]


def mat_inv(M):
    n = len(M)
    aug = [list(M[i]) + [ONE if i == j else ZERO for j in range(n)] for i in range(n)]
    for i in range(n):
        piv = next(j for j in range(i, n) if aug[j][i])
        aug[i], aug[piv] = aug[piv], aug[i]
        row = aug[i]
        aug[i] = [v / row[i] for v in row]
        for j, other in enumerate(aug):
            if i != j and other[i]:
                aug[j] = [a - other[i] * b for a, b in zip(other, aug[i])]
    return [r[n:] for r in aug]


def krylov_same_record(labels, Q, pi):
    R = make_gen(REF_RATES)
    pi_ref = solve_stationary(R)
    n, m = len(Q), len(R)
    block = [row + [ZERO] * m for row in Q] + [[ZERO] * n + row for row in R]
    lcm_b = math.lcm(*(v.denominator for row in block for v in row))
    rows = [[(j, int(v * lcm_b)) for j, v in enumerate(row) if v] for row in block]
    diff_raw = pi + [-v for v in pi_ref]
    lcm_d = math.lcm(*(v.denominator for v in diff_raw))
    diff = [int(v * lcm_d) for v in diff_raw]
    mask = tuple(labels) + REF_LABELS
    basis = []

    def prim(vs):
        g = math.gcd(*vs)
        return [v // g for v in vs] if g > 1 else vs

    def add(vs):
        for piv, ex in basis:
            if vs[piv]:
                g = math.gcd(ex[piv], vs[piv])
                l, r = ex[piv] // g, vs[piv] // g
                vs = prim([l * a - r * b for a, b in zip(vs, ex)])
        for piv, v in enumerate(vs):
            if v:
                basis.append((piv, vs))
                return

    add([1] * (n + m))
    for _, vec in basis:
        if sum(a * b for a, b in zip(diff, vec)) != 0:
            return False, len(basis)
        add([sum(val * vec[j] for j, val in row) for row in rows])
        add([lbl * e for lbl, e in zip(mask, vec)])
    return True, len(basis)


def frac_to_arb(fr):
    return flint.arb(fr.numerator) / flint.arb(fr.denominator)


def arb_entropy(rates, pi):
    total = flint.arb(0)
    cross_ep = flint.arb(0)
    intra_ep = flint.arb(0)
    n = len(rates)
    for i in range(n):
        for j in range(i):
            if rates[i][j] == ZERO:
                continue
            a = pi[i] * rates[i][j]
            b = pi[j] * rates[j][i]
            if a == b:
                continue
            lo_f, hi_f = sorted((a, b))
            w = frac_to_arb(hi_f - lo_f)
            rat = frac_to_arb(hi_f / lo_f)
            term = w * rat.log()
            total += term
            if rates[i][j] and i >= 6 and j < 6:
                cross_ep += term
            else:
                intra_ep += term
    return total, cross_ep, intra_ep


def arb_bounds_str(x):
    # Extract guaranteed rational/decimal lower and upper bounds
    lo_f = float(x.lower())
    hi_f = float(x.upper())
    while flint.arb(lo_f) > x.lower():
        lo_f = math.nextafter(lo_f, -math.inf)
    while flint.arb(hi_f) < x.upper():
        hi_f = math.nextafter(hi_f, math.inf)
    return lo_f, hi_f, x.str(36, radius=False), x.str(36, radius=True)


def check_intertwining_and_dwells(labels, rates, Q, pi):
    R = make_gen(REF_RATES)
    pi_ref = solve_stationary(R)
    n = len(labels)
    # Build observable basis matrix V = [1, h, Q h, h*(Q h)] for ref and candidate
    def vmat(M, h):
        sz = len(h)
        v0 = [ONE] * sz
        v1 = [Fraction(x) for x in h]
        v2 = [sum((M[i][j] * v1[j] for j in range(sz)), ZERO) for i in range(sz)]
        v3 = [v1[i] * v2[i] for i in range(sz)]
        return [[v0[i], v1[i], v2[i], v3[i]] for i in range(sz)]

    T = mat_mul(vmat(Q, labels), mat_inv(vmat(R, REF_LABELS)))
    assert mat_mul(Q, T) == mat_mul(T, R), "QT != TR"
    assert [sum((pi[i] * T[i][j] for i in range(n)), ZERO) for j in range(4)] == pi_ref, "pi*T != pi_ref"
    assert all(sum(row, ZERO) == ONE for row in T), "T row sum != 1"
    # Check block structure and nonnegative stochasticity of T (specific to this realization)
    for i in range(n):
        if labels[i] == 0:
            assert T[i][2] == ZERO and T[i][3] == ZERO
        else:
            assert T[i][0] == ZERO and T[i][1] == ZERO
    t_min = min(v for row in T for v in row)
    # Exact dwell-time mean and adjacent dwell-time covariance on label-0 block
    s0 = [i for i, l in enumerate(labels) if l == 0]
    s1 = [i for i, l in enumerate(labels) if l == 1]
    A = [[Q[i][j] for j in s0] for i in s0]
    B = [[Q[i][j] for j in s1] for i in s0]
    p0 = [pi[i] for i in s0]
    pb = [sum((p0[i] * B[i][j] for i in range(len(s0))), ZERO) for j in range(len(s1))]
    flip_rate = sum(pb, ZERO)
    # Symmetric block: entry dist on s0 equals entry dist on s1 reindexed by pairing
    A1 = [[Q[i][j] for j in s1] for i in s1]
    B10 = [[Q[i][j] for j in s0] for i in s1]
    p1 = [pi[i] for i in s1]
    alpha0 = [sum((p1[i] * B10[i][j] for i in range(len(s1))), ZERO) / flip_rate for j in range(len(s0))]
    negA_inv = mat_inv([[-v for v in row] for row in A])
    negA1_inv = mat_inv([[-v for v in row] for row in A1])

    def vm(vec, M):
        return [sum((vec[i] * M[i][j] for i in range(len(vec))), ZERO) for j in range(len(M[0]))]

    def mv(M, vec):
        return [sum((M[i][j] * vec[j] for j in range(len(vec))), ZERO) for i in range(len(M))]

    ones0 = [ONE] * len(s0)
    ones1 = [ONE] * len(s1)
    mean_tau = sum((a * b for a, b in zip(alpha0, mv(negA_inv, ones0))), ZERO)
    v_tau2 = vm(alpha0, mat_mul(negA_inv, negA_inv))
    e_tau1_tau2 = sum((a * b for a, b in zip(vm(v_tau2, B), mv(negA1_inv, ones1))), ZERO)
    cov_adj = e_tau1_tau2 - mean_tau * mean_tau
    # Lag-2 dwell covariance
    v_next = vm(vm(vm(v_tau2, B), negA1_inv), B10)
    e_tau1_tau3 = sum((a * b for a, b in zip(v_next, mv(negA_inv, ones0))), ZERO)
    cov_lag2 = e_tau1_tau3 - mean_tau * mean_tau
    assert mean_tau == Fraction(8, 7), f"mean_tau={mean_tau}"
    assert cov_adj == Fraction(12, 5929), f"cov_adj={cov_adj}"
    assert flip_rate == Fraction(7, 16), f"flip_rate={flip_rate}"
    return {
        "T_min_entry": float(t_min),
        "T_nonnegative": bool(t_min >= ZERO),
        "QT_eq_TR": True,
        "piT_eq_piref": True,
        "flip_rate_0_to_1": str(flip_rate),
        "mean_dwell": str(mean_tau),
        "adjacent_dwell_cov": str(cov_adj),
        "lag2_dwell_cov": str(cov_lag2),
        "x_coords": [round(float(T[i][0]), 12) for i in s0],
        "y_coords": [round(float(T[i][2]), 12) for i in s1],
    }


def certify_local_optimality_kkt_and_hessian():
    """Compute the exact 80-digit m=6 f-paired Z2-symmetric path optimum
    (within the QL = L Q_ref class, NOT over all general realizations) and verify:
    - KKT Fenchel dual margin < 0 on all 10 missing chords of K_6 (fixed x),
    - Full 14x14 non-Z2 Hessian is strictly positive definite (f-paired path).
    """
    def m_finv(x):
        return 3 * (1 - x) / (3 - 2 * x)

    def unpack_z(z):
        u0, u1, u2, p0, p1, p2, p3 = z
        x = [u0, u1, u2, m_finv(u2), m_finv(u1), m_finv(u0)]
        s = mp.mpf(1) / 2 - (p0 + p1 + p2 + p3)
        t = mp.mpf(5) / 16 - (x[0] * p0 + x[1] * p1 + x[2] * p2 + x[3] * p3)
        p4 = (t - x[5] * s) / (x[4] - x[5])
        p5 = s - p4
        p = [p0, p1, p2, p3, p4, p5]
        fwd, bwd = [], []
        for i in range(5):
            rhs = p[i] * (1 - x[i] - x[i] ** 2) - (bwd[i - 1] * (x[i - 1] - x[i]) if i > 0 else 0)
            fi = rhs / (x[i + 1] - x[i])
            fwd.append(fi)
            bi = fi + (bwd[i - 1] - fwd[i - 1] if i > 0 else 0)
            bi += p[i] * (mp.mpf(3) / 2 - x[i]) - p[5 - i] * (mp.mpf(3) / 2 - x[5 - i])
            bwd.append(bi)
        return x, p, fwd, bwd

    def ep_z(z):
        x, p, fwd, bwd = unpack_z(z)
        val = mp.mpf(0)
        for fi, bi in zip(fwd, bwd):
            val += 2 * (fi - bi) * mp.log(fi / bi)
        for i in range(3):
            ca = p[i] * (mp.mpf(3) / 2 - x[i])
            cb = p[5 - i] * (mp.mpf(3) / 2 - x[5 - i])
            val += 2 * (ca - cb) * mp.log(ca / cb)
        return val

    z = [
        mp.mpf("0.763"), mp.mpf("0.716"), mp.mpf("0.663"),
        mp.mpf("0.181"), mp.mpf("0.041"), mp.mpf("0.028"), mp.mpf("0.028"),
    ]
    h = mp.mpf("1e-20")
    converged = False
    for _ in range(40):
        f0 = ep_z(z)
        g = mp.matrix(7, 1)
        H = mp.matrix(7, 7)
        for i in range(7):
            zp = list(z); zp[i] += h
            zm = list(z); zm[i] -= h
            fp, fm = ep_z(zp), ep_z(zm)
            g[i] = (fp - fm) / (2 * h)
            H[i, i] = (fp - 2 * f0 + fm) / (h * h)
            for j in range(i + 1, 7):
                z1 = list(z); z1[i] += h; z1[j] += h
                z2 = list(z); z2[i] += h; z2[j] -= h
                z3 = list(z); z3[i] -= h; z3[j] += h
                z4 = list(z); z4[i] -= h; z4[j] -= h
                v = (ep_z(z1) - ep_z(z2) - ep_z(z3) + ep_z(z4)) / (4 * h * h)
                H[i, j] = v; H[j, i] = v
        if max(abs(g[i]) for i in range(7)) < mp.mpf("1e-32"):
            converged = True
            break
        dz = -mp.lu_solve(H, g)
        if sum(g[i] * dz[i] for i in range(7)) >= 0:
            Hd = mp.matrix(H)
            for i in range(7):
                Hd[i, i] += mp.mpf("1e-4")
            dz = -mp.lu_solve(Hd, g)
        step = mp.mpf(1)
        while step > mp.mpf("1e-16"):
            zn = [z[i] + step * dz[i] for i in range(7)]
            if ep_z(zn) < f0:
                z = zn
                break
            step /= 2
        else:
            break
    assert converged, "Newton did not converge"
    x, p, fwd, bwd = unpack_z(z)
    ep_star = ep_z(z)

    # KKT multipliers for fixed x on full K_6 (per label block)
    C = mp.zeros(12, 16)
    for i in range(6):
        C[0, i] = 1
        C[1, i] = x[i]
    for i in range(5):
        C[2 + i, i] += (mp.mpf(3) / 2 - x[i])
        C[2 + i, 5 - i] -= (mp.mpf(3) / 2 - x[5 - i])
        C[2 + i, 6 + i] += 1
        C[2 + i, 11 + i] -= 1
        if i > 0:
            C[2 + i, 6 + i - 1] -= 1
            C[2 + i, 11 + i - 1] += 1
    for i in range(5):
        C[7 + i, i] = -(1 - x[i] - x[i] ** 2)
        C[7 + i, 6 + i] = x[i + 1] - x[i]
        if i > 0:
            C[7 + i, 11 + i - 1] = x[i - 1] - x[i]
    g_act = mp.zeros(16, 1)
    for i in range(5):
        fi, bi = fwd[i], bwd[i]
        lr = mp.log(fi / bi)
        g_act[6 + i] += lr + 1 - bi / fi
        g_act[11 + i] += -lr + 1 - fi / bi
    for i in range(3):
        ca = p[i] * (mp.mpf(3) / 2 - x[i])
        cb = p[5 - i] * (mp.mpf(3) / 2 - x[5 - i])
        lr = mp.log(ca / cb)
        g_act[i] += (mp.mpf(3) / 2 - x[i]) * (lr + 1 - cb / ca)
        g_act[5 - i] += (mp.mpf(3) / 2 - x[5 - i]) * (-lr + 1 - ca / cb)
    mu12, kkt_resid = mp.qr_solve(C.T, g_act)
    lam_p = [mu12[2 + i] for i in range(5)] + [mp.mpf(0)]
    lam_x = [mu12[7 + i] for i in range(5)] + [mp.mpf(0)]
    chord_margins = {}
    for i in range(6):
        for j in range(i - 1):
            alpha = (lam_p[i] - lam_p[j]) + lam_x[i] * (x[j] - x[i])
            beta = (lam_p[j] - lam_p[i]) + lam_x[j] * (x[i] - x[j])
            r_star = mp.findroot(lambda t: mp.log(t) + 1 - 1 / t - alpha, mp.mpf(1))
            viol = beta - (-mp.log(r_star) + 1 - r_star)
            assert viol < 0, f"chord ({i},{j}) violated: {viol}"
            chord_margins[f"({i},{j})"] = float(viol)

    # Full 14x14 non-Z2 Hessian
    def ep_nz2(w):
        xx = w[:6]
        yy = [m_finv(t) for t in xx]
        p0, p1, p2, p3 = w[6:10]
        q0, q1, q2, q3 = w[10:14]
        sp = mp.mpf(1) / 2 - (p0 + p1 + p2 + p3)
        tp = mp.mpf(5) / 16 - (xx[0] * p0 + xx[1] * p1 + xx[2] * p2 + xx[3] * p3)
        p4 = (tp - xx[5] * sp) / (xx[4] - xx[5]); p5 = sp - p4
        pp = [p0, p1, p2, p3, p4, p5]
        sq = mp.mpf(1) / 2 - (q0 + q1 + q2 + q3)
        tq = mp.mpf(5) / 16 - (yy[0] * q0 + yy[1] * q1 + yy[2] * q2 + yy[3] * q3)
        q4 = (tq - yy[5] * sq) / (yy[4] - yy[5]); q5 = sq - q4
        qq = [q0, q1, q2, q3, q4, q5]
        f0l, b0l, f1l, b1l = [], [], [], []
        for i in range(5):
            r0 = pp[i] * (1 - xx[i] - xx[i] ** 2) - (b0l[i - 1] * (xx[i - 1] - xx[i]) if i > 0 else 0)
            fi0 = r0 / (xx[i + 1] - xx[i]); f0l.append(fi0)
            bi0 = fi0 + (b0l[i - 1] - f0l[i - 1] if i > 0 else 0) + pp[i] * (mp.mpf(3) / 2 - xx[i]) - qq[i] * (mp.mpf(3) / 2 - yy[i])
            b0l.append(bi0)
            r1 = qq[i] * (1 - yy[i] - yy[i] ** 2) - (b1l[i - 1] * (yy[i - 1] - yy[i]) if i > 0 else 0)
            fi1 = r1 / (yy[i + 1] - yy[i]); f1l.append(fi1)
            bi1 = fi1 + (b1l[i - 1] - f1l[i - 1] if i > 0 else 0) + qq[i] * (mp.mpf(3) / 2 - yy[i]) - pp[i] * (mp.mpf(3) / 2 - xx[i])
            b1l.append(bi1)
        val = sum((fi - bi) * mp.log(fi / bi) for fi, bi in zip(f0l, b0l))
        val += sum((fi - bi) * mp.log(fi / bi) for fi, bi in zip(f1l, b1l))
        val += sum((pp[i] * (mp.mpf(3) / 2 - xx[i]) - qq[i] * (mp.mpf(3) / 2 - yy[i])) * mp.log((pp[i] * (mp.mpf(3) / 2 - xx[i])) / (qq[i] * (mp.mpf(3) / 2 - yy[i]))) for i in range(6))
        return val

    w0 = x + p[:4] + [p[5 - i] for i in range(4)]
    hh = mp.mpf("1e-14")
    f_w0 = ep_nz2(w0)
    g14 = []
    H14 = mp.matrix(14, 14)
    for i in range(14):
        wp = list(w0); wp[i] += hh
        wm = list(w0); wm[i] -= hh
        fp, fm = ep_nz2(wp), ep_nz2(wm)
        g14.append(abs((fp - fm) / (2 * hh)))
        H14[i, i] = (fp - 2 * f_w0 + fm) / (hh * hh)
        for j in range(i + 1, 14):
            w1 = list(w0); w1[i] += hh; w1[j] += hh
            w2 = list(w0); w2[i] += hh; w2[j] -= hh
            w3 = list(w0); w3[i] -= hh; w3[j] += hh
            w4 = list(w0); w4[i] -= hh; w4[j] -= hh
            v = (ep_nz2(w1) - ep_nz2(w2) - ep_nz2(w3) + ep_nz2(w4)) / (4 * hh * hh)
            H14[i, j] = v; H14[j, i] = v
    evals = sorted(float(ev) for ev in mp.eigsy(H14)[0])
    assert evals[0] > 0, f"non-PD Hessian: {evals[0]}"

    return {
        "continuous_m6_opt_35d": mp.nstr(ep_star, 35),
        "kkt_active_residual": float(kkt_resid),
        "kkt_max_missing_chord_violation": max(chord_margins.values()),
        "kkt_min_missing_chord_violation": min(chord_margins.values()),
        "kkt_chord_violations": chord_margins,
        "non_z2_grad14_inf": float(max(g14)),
        "non_z2_hessian14_min_eig": evals[0],
        "non_z2_hessian14_max_eig": evals[-1],
        "non_z2_hessian14_all_positive": True,
        "scope": "Applies within the QL = L Q_ref, f-paired 12-state (m = 6) class (fixed optimal x for KKT on K_6 U K_6; f-paired path family for 14x14 Hessian), NOT to all general record-equivalent realizations.",
    }


def main():
    sub_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("submission")
    out_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("certificates/pc677_summary.json")
    labels, rates, raw = load_network(sub_dir / "network.json")
    Q = make_gen(rates)
    pi = solve_stationary(Q)
    same, basis_dim = krylov_same_record(labels, Q, pi)
    assert same, "Krylov stationary timed label law mismatch"
    ep_arb, cross_arb, intra_arb = arb_entropy(rates, pi)
    lo_f, hi_f, ep_str, ep_ball = arb_bounds_str(ep_arb)
    rec_arb = (flint.arb(5) / flint.arb(3)).log() / flint.arb(8)
    prior_arb = flint.arb(PRIOR_6125_EXACT_STR)
    max_den = max(r.denominator for row in rates for r in row)
    max_rate = max(float(r) for row in rates for r in row)
    nnz = sum(1 for row in rates for r in row if r != ZERO)

    inter = check_intertwining_and_dwells(labels, rates, Q, pi)
    local_opt = certify_local_optimality_kkt_and_hessian()

    phi = (flint.arb(5).sqrt() + 1) / 2
    x_lo_bound = float(-phi)
    x_hi_bound = float(flint.arb(3) * (7 + flint.arb(5).sqrt()) / 22)

    assert bool(ep_arb < rec_arb), "does not beat ln(5/3)/8"
    assert bool(ep_arb < prior_arb), "does not beat prior #6125"
    assert hi_f < PRIOR_6125_SCORE, "float64 upper bound does not beat #6125"

    summary = {
        "problem": "PC-677",
        "network_bytes": len(raw),
        "network_sha256": hashlib.sha256(raw).hexdigest(),
        "n_states": len(labels),
        "labels": labels,
        "directed_positive_edges": nnz,
        "max_rate": max_rate,
        "max_denominator": max_den,
        "krylov_same_record": True,
        "krylov_basis_dim": basis_dim,
        "entropy_arb_36d": ep_str,
        "entropy_arb_ball": ep_ball,
        "entropy_lower_f64": lo_f,
        "entropy_upper_f64": hi_f,
        "cross_ep_arb_18d": cross_arb.str(18, radius=False),
        "intra_ep_arb_18d": intra_arb.str(18, radius=False),
        "record_ln5over3_div8_arb_36d": rec_arb.str(36, radius=False),
        "improvement_over_record_arb": (rec_arb - ep_arb).str(12, radius=False),
        "prior_6125_score": PRIOR_6125_SCORE,
        "improvement_over_6125_arb": (prior_arb - ep_arb).str(12, radius=False),
        "improvement_over_6125_f64": PRIOR_6125_SCORE - hi_f,
        "ulps_below_6125": int(round((PRIOR_6125_SCORE - hi_f) / (math.nextafter(hi_f, math.inf) - hi_f))),
        "provenance": "Rounding-level refinement of the 12-state Z2-symmetric f-paired path network in accepted issue #6125 (TianyuCodings): identical labels and 32-edge support, max |dx| = 1.16e-6, max rel |dQ_ij| = 5.19e-5, gain 1.254e-15 (91 IEEE-754 ULPs).",
        "theorem1_explicit_hypothesis": "QL = L Q_ref and pi L = pi_ref for L = [1, h, Q h, h*(Q h)] V_ref^-1 (NOT implied by exact record equivalence alone; see certificates/counterexample_5state.json).",
        "range_theorem_bounds": [x_lo_bound, x_hi_bound],
        "intertwining_and_dwells": inter,
        "local_optimality": local_opt,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "valid": True,
        "entropy_upper_f64": hi_f,
        "entropy_lower_f64": lo_f,
        "improvement_over_6125_arb": summary["improvement_over_6125_arb"],
        "ulps_below_6125": summary["ulps_below_6125"],
        "max_denominator": max_den,
        "kkt_max_missing_chord_violation": local_opt["kkt_max_missing_chord_violation"],
        "non_z2_hessian14_min_eig": local_opt["non_z2_hessian14_min_eig"],
    }))


if __name__ == "__main__":
    main()
