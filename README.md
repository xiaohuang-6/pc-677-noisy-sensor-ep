# PC-677: Rounding-Level 12-State Refinement of #6125 and Conditional Pairing Theorem (under $QL = L Q_{\mathrm{ref}}$)

[Physics Commons problem PC-677](https://openrsi.foundation/openrsi-physics/#commons/p/PC-677) · [Proof](proof.md) · [Submission](submission/network.json) · [Certified summary](certificates/pc677_summary.json) · [5-state counterexample](certificates/counterexample_5state.json) · [Revision log](log.md) · [Trace](trace/events.jsonl)

## Result

This repository provides a **rounding-level refinement** of the 12-state rational continuous-time Markov chain from accepted Physics Commons submission [`#6125`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6125) (TianyuCodings). It keeps the exact same labels and 32-edge $\mathbb{Z}_2$-symmetric $f$-paired path topology with nearly identical coordinates (`max |dx| = 1.16e-6`, `max |dpi| = 9.25e-7`, `max |dQ_ij| = 2.12e-3`, `max rel |dQ_ij| = 5.19e-5`). The witness (`submission/network.json`, `1,031` bytes, SHA-256 `51f0a667d4253f1de4ab99a12d98c6d5f4c0ba86244380730e451509e27e25d4`, unchanged in revision 1) reproduces the full stationary timed binary flip record of the four-state noisy Poisson sensor at $f/\gamma = 2$, $\eta = 1/2$, with Arb-certified entropy production

$$\sigma(Q) = 0.0638437019482021982186629182364240849 \pm 4.48 \times 10^{-38}\ k_B\gamma.$$

Against the unmodified official PC-677 V2 checker:

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 0.0638437019482022, "objective": 0.0638437019482022, "improves_record": true, "entropy_lower": 0.06384370194820219, "message": "Exact stationary timed record and certified all-even dissipation bound."}
```

- Refines accepted submission [`#6125`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6125) (`0.06384370194820346`, TianyuCodings) by **`1.25407558751e-15`** (`1.26287869051e-15` in IEEE-754 float64 upper endpoints, **`91` ULPs**), reaching the exact IEEE-754 float64 upper-endpoint ceiling of the 80-digit local optimum in this 12-state $f$-paired path basin (`0.063843701948202198201768961114305866...`, gap `1.69e-20`), and lowers the published task baseline `ln(5/3)/8 = 0.06385320297074883` (Dobrynin & Stroujkova, `arXiv:2611.24898v1`) by `9.50102254664e-6`.
- Proves a **Conditional Pairing, Reduction, and Range-Bounds Theorem (Theorem 1)** under the **explicit hypotheses** $Q L = L Q_{\mathrm{ref}}$ and $\pi L = \pi_{\mathrm{ref}}$ (for $L = [\mathbf{1}, h, Qh, h \odot Qh] V_{\mathrm{ref}}^{-1}$), plus irreducibility and reciprocal positive support: *within that class* (not for all general record-equivalent realizations), $r = s$, $y^{(r+1-k)} = f(x^{(k)}) = 3(1-x^{(k)})/(3-2x^{(k)})$, the infimum of $\sigma(Q)$ over $n \le 12$ equals the infimum over merged realizations with $n_0 = n_1 = m \le 6$ and one-to-one cross-label edges $0_i \leftrightarrow 1_i$ (existence/attainment of a minimizer across diverging intra-label rates, vanishing state masses, colliding levels, or disconnecting limits is **not** claimed), and $-\phi \le x_i, y_j \le \frac{3(7+\sqrt{5})}{22}$.
- Verifies an explicit **5-state counterexample** (`src/verify_counterexample.py`, `certificates/counterexample_5state.json`) showing exact record equivalence does **not** imply $Q L = L Q_{\mathrm{ref}}$: splitting reference state `(+,+)` with equal outgoing rates and unequal incoming shares ($u = 99/100$, $v = 1/100$, $\alpha = 201/500$) and time-reversing produces a valid 5-state chain passing the unmodified official checker (`valid = true`, `milestone = "L1"`, `score = 1.4004574354500021`) with Krylov algebra dimension `5`, `max |QL - L Q_ref| = 98/67`, `3` distinct levels on label `0` vs `2` on label `1`, broken cross-edge $f$-pairing, and $x_{0'} = 99/67 \approx 1.477612 > \frac{3(7+\sqrt{5})}{22} \approx 1.259464$. Its entropy production (`1.400457...`) exceeds $\sigma(Q_{\mathrm{ref}}) = \frac{1}{4}\ln 3 \approx 0.274653$; whether every general realization reduces to $Q L = L Q_{\mathrm{ref}}$ without raising entropy production remains open.
- Provides an 80-digit **KKT Fenchel-dual chord check** on $K_6 \sqcup K_6$ (at the fixed optimal coordinates $x$, violations in `[-2.353e-5, -3.354e-7]`) and checks strict positive-definiteness of the **$14 \times 14$ non-$\mathbb{Z}_2$ Hessian** ($\lambda_{\min} = 5.922 \times 10^{-5}$). **Scope:** both checks apply only within the $Q L = L Q_{\mathrm{ref}}$, $f$-paired 12-state ($m = 6$) class (and path family for the Hessian), **not** to all general record-equivalent realizations.

## Relation to Prior Work

- Builds directly on [`#6125`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6125) (TianyuCodings), which first discovered the 12-state $\mathbb{Z}_2$-symmetric $f$-paired path network lowering the bound from `ln(5/3)/8` to `0.06384370194820346`. Our trace retrieved `#6125` first and `src/build_witness.py` initializes 80-digit damped Newton at 3-decimal rounded coordinates matching `#6125`'s basin (`u0 = (0.763, 0.716, 0.663)`, `p0 = (0.181, 0.041, 0.028, 0.028)`), then re-rounds the cross-rates and interior rows using continued fractions and 2D linear Diophantine congruences to reduce `#6125`'s rounding residual by `1.254e-15` (`91` ULPs).
- Prior Brownian milestone and parity studies (`#13`, `#124`, `#134`, `#240`, `#4516`) address different observation schemes or model classes, and upheld challenges `#4559` and `#4649` clarified the problem statement and minimization direction.

## Reproduce

No official task or checker files are redistributed in this repository.

```bash
bash verify.sh
bash verify.sh --tamper

# Optional, with the official PC-677 V2 verifier obtained separately:
PC677_CHECKER=/path/to/PC-000677/tests/verifier/check.py bash verify.sh
PC677_CHECKER=/path/to/PC-000677/tests/verifier/check.py bash verify.sh --tamper
```

Requires Python 3.12+ with `mpmath` and `python-flint` (for `build_witness.py`, `certify_pc677.py`, and `verify_counterexample.py`; `submission/network.json` requires only the Python standard library under the official checker).

## License

Code is released under the Apache-2.0 License; text and data are released under CC BY 4.0.
