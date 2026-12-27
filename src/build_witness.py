#!/usr/bin/env python3
"""Rounding-level refinement of the 12-state PC-677 network from issue #6125.

Builds directly on accepted Physics Commons submission #6125 (TianyuCodings),
which discovered this 12-state Z2-symmetric f-paired path topology and
coordinates. The pipeline refines #6125's basin to tighten rational rounding:
1. Initialize 80-digit damped Newton at 3-decimal rounded coordinates matching
   #6125's basin (u0 = (0.763, 0.716, 0.663), p0 = (0.181, 0.041, 0.028, 0.028))
   to locate the local 7-variable f-paired Z2-symmetric path optimum.
2. Enumerate continued-fraction convergents/semiconvergents of the optimal
   cross-label rates (a0, a1, a2) with denominators <= 30,000 and error < 1e-8.
3. For each triple (a0, a1, a2), re-solve the exact optimal interior rates via
   4-variable Newton, then solve the exact 2D linear Diophantine congruence
   for each interior row (Q[i,i-1], Q[i,i+1]) sharing a common denominator
   S <= 10^12 using 1D continued-fraction approximation.
4. Select the valid rational realization minimizing the certified upper bound
   on sigma(Q) and write submission/network.json deterministically (gain of
   ~1.254e-15 / 91 IEEE-754 ULPs over #6125, identical 32-edge support).
"""

from fractions import Fraction
import json
import math
from pathlib import Path
import sys

import mpmath as mp

mp.mp.dps = 80

LOG_SCALE = 2**96
LOG_TERMS = 32
ONE = Fraction(1)
ZERO = Fraction(0)
MAX_RATE = 10_000
MAX_DENOMINATOR = 10**12


def m_finv(x):
    return 3 * (1 - x) / (3 - 2 * x)


def f_finv(x):
    return Fraction(3) * (1 - x) / (3 - 2 * x)


def atanh_series(z):
    sq = z * z
    pw = z
    total = ZERO
    for order in range(1, 2 * LOG_TERMS, 2):
        total += pw / order
        pw *= sq
    lo = 2 * total
    hi = lo + 2 * pw / ((2 * LOG_TERMS + 1) * (1 - sq))
    return lo, hi


def grid_lo(v):
    return Fraction((v.numerator * LOG_SCALE) // v.denominator, LOG_SCALE)


def grid_hi(v):
    return -grid_lo(-v)


LOG2_LO, LOG2_HI = atanh_series(Fraction(1, 3))


def log_bounds(ratio):
    shift = ratio.numerator.bit_length() - ratio.denominator.bit_length()
    mant = ratio / (1 << shift)
    if mant < ONE:
        shift -= 1
        mant *= 2
    z = (mant - 1) / (mant + 1)
    lo = atanh_series(grid_lo(z))[0] + shift * LOG2_LO
    hi = atanh_series(grid_hi(z))[1] + shift * LOG2_HI
    return grid_lo(lo), grid_hi(hi)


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


def ep_from_z(z):
    x, p, fwd, bwd = unpack_z(z)
    if any(v <= 0 for v in p + fwd + bwd):
        return mp.mpf("inf")
    val = mp.mpf(0)
    for fi, bi in zip(fwd, bwd):
        val += 2 * (fi - bi) * mp.log(fi / bi)
    for i in range(3):
        ca = p[i] * (mp.mpf(3) / 2 - x[i])
        cb = p[5 - i] * (mp.mpf(3) / 2 - x[5 - i])
        val += 2 * (ca - cb) * mp.log(ca / cb)
    return val


def solve_continuous_optimum():
    z = [
        mp.mpf("0.763"), mp.mpf("0.716"), mp.mpf("0.663"),
        mp.mpf("0.181"), mp.mpf("0.041"), mp.mpf("0.028"), mp.mpf("0.028"),
    ]
    h = mp.mpf("1e-20")
    lam = mp.mpf("1e-12")
    converged = False
    for _ in range(40):
        f0 = ep_from_z(z)
        assert f0 < mp.mpf("inf"), f"infeasible iterate: {z}"
        g = mp.matrix(7, 1)
        H = mp.matrix(7, 7)
        for i in range(7):
            zp = list(z); zp[i] += h
            zm = list(z); zm[i] -= h
            fp, fm = ep_from_z(zp), ep_from_z(zm)
            g[i] = (fp - fm) / (2 * h)
            H[i, i] = (fp - 2 * f0 + fm) / (h * h)
            for j in range(i + 1, 7):
                z1 = list(z); z1[i] += h; z1[j] += h
                z2 = list(z); z2[i] += h; z2[j] -= h
                z3 = list(z); z3[i] -= h; z3[j] += h
                z4 = list(z); z4[i] -= h; z4[j] -= h
                v = (ep_from_z(z1) - ep_from_z(z2) - ep_from_z(z3) + ep_from_z(z4)) / (4 * h * h)
                H[i, j] = v
                H[j, i] = v
        gnorm = max(abs(g[i]) for i in range(7))
        if gnorm < mp.mpf("1e-32"):
            converged = True
            break
        # Try pure Newton first; fall back to LM damping if needed
        dz = -mp.lu_solve(H, g)
        if sum(g[i] * dz[i] for i in range(7)) >= 0:
            Hd = mp.matrix(H)
            for i in range(7):
                Hd[i, i] += max(lam, mp.mpf("1e-4"))
            dz = -mp.lu_solve(Hd, g)
        step = mp.mpf(1)
        while step > mp.mpf("1e-16"):
            zn = [z[i] + step * dz[i] for i in range(7)]
            fn = ep_from_z(zn)
            if fn < f0:
                z = zn
                break
            step /= 2
        else:
            break
    assert converged, f"Newton did not converge: gnorm={gnorm}"
    x, p, fwd, bwd = unpack_z(z)
    a_opt = [mp.mpf(3) / 2 - x[i] for i in range(3)]
    return a_opt, p[:4], ep_from_z(z)


def opt_for_a(a0, a1, a2, p_init):
    u = [mp.mpf(3) / 2 - mp.mpf(a.numerator) / a.denominator for a in (a0, a1, a2)]
    pv = list(p_init)
    h = mp.mpf("1e-20")

    def ep_p(pvec):
        return ep_from_z(u + list(pvec))

    for _ in range(8):
        f0 = ep_p(pv)
        g = mp.matrix(4, 1)
        H = mp.matrix(4, 4)
        for i in range(4):
            pp = list(pv); pp[i] += h
            pm = list(pv); pm[i] -= h
            fp, fm = ep_p(pp), ep_p(pm)
            g[i] = (fp - fm) / (2 * h)
            H[i, i] = (fp - 2 * f0 + fm) / (h * h)
            for j in range(i + 1, 4):
                p1 = list(pv); p1[i] += h; p1[j] += h
                p2 = list(pv); p2[i] += h; p2[j] -= h
                p3 = list(pv); p3[i] -= h; p3[j] += h
                p4 = list(pv); p4[i] -= h; p4[j] -= h
                v = (ep_p(p1) - ep_p(p2) - ep_p(p3) + ep_p(p4)) / (4 * h * h)
                H[i, j] = v
                H[j, i] = v
        dz = -mp.lu_solve(H, g)
        pv = [pv[i] + dz[i] for i in range(4)]
        if max(abs(dz[i]) for i in range(4)) < mp.mpf("1e-28"):
            break
    _, p, _, bwd = unpack_z(u + list(pv))
    return [bwd[i] / p[i + 1] for i in range(4)]


def cf_small(val, max_d, max_err):
    out = set()
    x = val
    h0, h1 = 0, 1
    k0, k1 = 1, 0
    for _ in range(40):
        ai = int(mp.floor(x))
        for t in range(1, ai + 1):
            hh, kk = t * h1 + h0, t * k1 + k0
            if kk > max_d:
                break
            r = Fraction(hh, kk)
            if abs(val - mp.mpf(hh) / kk) < max_err:
                out.add(r)
        h2, k2 = ai * h1 + h0, ai * k1 + k0
        if k2 > max_d:
            break
        h0, h1 = h1, h2
        k0, k1 = k1, k2
        rem = x - ai
        if rem == 0:
            break
        x = 1 / rem
    return sorted(out, key=lambda r: (abs(val - mp.mpf(r.numerator) / r.denominator), r.denominator, r.numerator))


def best_common_denom(A, B, C, target_b, max_S=MAX_DENOMINATOR):
    g = math.gcd(abs(A), abs(B), abs(C))
    A //= g; B //= g; C //= g
    gAB = math.gcd(abs(A), abs(B))
    s_mult = gAB // math.gcd(gAB, abs(C))
    A //= gAB; B //= gAB; C = (C * s_mult) // gAB
    invA = pow(A, -1, abs(B))
    alpha = (C * invA) % abs(B)
    theta = (mp.mpf(alpha) - target_b * s_mult) / mp.mpf(abs(B))
    max_s = max_S // s_mult
    t = -theta
    neg = False
    if t < 0:
        t = -t
        neg = True
    h0, h1 = 0, 1
    k0, k1 = 1, 0
    x = t
    best = (mp.mpf("inf"), None, None)

    def eval_sk(k_abs, s):
        nonlocal best
        if s < 1 or s > max_s:
            return
        k = -k_abs if neg else k_abs
        S = s * s_mult
        m1 = s * alpha + k * abs(B)
        num2 = C * s - A * m1
        if num2 % B != 0:
            return
        m2 = num2 // B
        if m1 <= 0 or m2 <= 0:
            return
        qb = Fraction(m1, S)
        qf = Fraction(m2, S)
        if qb <= MAX_RATE and qf <= MAX_RATE and max(qb.denominator, qf.denominator) <= max_S:
            err = abs(mp.mpf(m1) / S - target_b)
            if err < best[0]:
                best = (err, qb, qf)

    for _ in range(80):
        ai = int(mp.floor(x))
        h2, k2 = ai * h1 + h0, ai * k1 + k0
        if k2 > max_s:
            tt = (max_s - k0) // k1
            if tt >= 1:
                eval_sk(tt * h1 + h0, tt * k1 + k0)
            break
        eval_sk(h2, k2)
        h0, h1 = h1, h2
        k0, k1 = k1, k2
        rem = x - ai
        if rem == 0:
            break
        x = 1 / rem
    return best


def exact_stationary_and_ep_upper(rates):
    n = len(rates)
    Q = [[Fraction(v) if i != j else -sum(row, ZERO) for j, v in enumerate(row)] for i, row in enumerate(rates)]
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
    lo = hi = ZERO
    for i in range(n):
        for j in range(i):
            a, b = sorted((pi[i] * rates[i][j], pi[j] * rates[j][i]))
            if a != b:
                l_b, h_b = log_bounds(b / a)
                lo += (b - a) * l_b
                hi += (b - a) * h_b
    return lo, hi


def build_best_network():
    a_opt, p_init, ep_star = solve_continuous_optimum()
    a0s = cf_small(a_opt[0], 30_000, mp.mpf("1e-8"))
    a1s = cf_small(a_opt[1], 30_000, mp.mpf("1e-8"))
    a2s = cf_small(a_opt[2], 30_000, mp.mpf("1e-8"))

    best = None
    for a0 in a0s:
        for a1 in a1s:
            for a2 in a2s:
                x = [Fraction(3, 2) - a for a in (a0, a1, a2)]
                x = x + [f_finv(t) for t in reversed(x)]
                aa = [Fraction(3, 2) - t for t in x]
                Qf = [None] * 5
                Qb = [None] * 5
                Qf[0] = (1 - x[0] - x[0] * x[0]) / (x[1] - x[0])
                Qb[4] = (1 - x[5] - x[5] * x[5]) / (x[4] - x[5])
                if any(r <= 0 or r > MAX_RATE or r.denominator > MAX_DENOMINATOR for r in (Qf[0], Qb[4])):
                    continue
                qbs_opt = opt_for_a(a0, a1, a2, p_init)
                ok = True
                for i in range(1, 5):
                    fa = x[i - 1] - x[i]
                    fb = x[i + 1] - x[i]
                    fc = 1 - x[i] - x[i] * x[i]
                    L = math.lcm(fa.denominator, fb.denominator, fc.denominator)
                    _, qb, qf = best_common_denom(int(fa * L), int(fb * L), int(fc * L), qbs_opt[i - 1])
                    if qb is None:
                        ok = False
                        break
                    Qb[i - 1] = qb
                    Qf[i] = qf
                if not ok:
                    continue
                rates = [[ZERO] * 12 for _ in range(12)]
                for i in range(6):
                    rates[i][11 - i] = aa[i]
                    rates[6 + i][5 - i] = aa[i]
                for i in range(5):
                    rates[i][i + 1] = Qf[i]
                    rates[i + 1][i] = Qb[i]
                    rates[6 + i][6 + i + 1] = Qf[i]
                    rates[6 + i + 1][6 + i] = Qb[i]
                lo, hi = exact_stationary_and_ep_upper(rates)
                key = (hi, max(r.denominator for row in rates for r in row), (a0, a1, a2))
                if best is None or key < best[0]:
                    best = (key, lo, hi, rates, (a0, a1, a2))
    assert best is not None, "no rational witness found"
    _, lo, hi, rates, aaa = best
    return rates, lo, hi, aaa, ep_star


def format_rate(r):
    if r == ZERO:
        return 0
    if r.denominator == 1:
        return int(r.numerator)
    return f"{r.numerator}/{r.denominator}"


def main():
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("submission")
    out_dir.mkdir(parents=True, exist_ok=True)
    rates, lo, hi, aaa, ep_star = build_best_network()
    payload = {
        "labels": [0] * 6 + [1] * 6,
        "rates": [[format_rate(r) for r in row] for row in rates],
    }
    text = json.dumps(payload, separators=(",", ":")) + "\n"
    out_file = out_dir / "network.json"
    out_file.write_text(text, encoding="utf-8")
    print(f"wrote {out_file} ({len(text.encode('utf-8'))} bytes)")
    print(f"a0,a1,a2 = {aaa}")
    print(f"continuous_opt_80d = {mp.nstr(ep_star, 35)}")
    print(f"rat_lo = {mp.nstr(mp.mpf(lo.numerator) / lo.denominator, 32)}")
    print(f"rat_hi = {mp.nstr(mp.mpf(hi.numerator) / hi.denominator, 32)}")


if __name__ == "__main__":
    main()
