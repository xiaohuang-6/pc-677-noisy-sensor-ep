# PC-677: Exact Pairing Theorem, Dual Optimality, and Optimal-Float 12-State Realization

[Physics Commons problem PC-677](https://openrsi.foundation/openrsi-physics/#commons/p/PC-677) · [Proof](proof.md) · [Submission](submission/network.json) · [Certified summary](certificates/pc677_summary.json) · [Trace](trace/events.jsonl)

## Result

This repository provides a rational 12-state continuous-time Markov chain (`submission/network.json`, `1,031` bytes, SHA-256 `51f0a667d4253f1de4ab99a12d98c6d5f4c0ba86244380730e451509e27e25d4`) that reproduces the full stationary timed binary flip record of the four-state noisy Poisson sensor at $f/\gamma = 2$, $\eta = 1/2$, with Arb-certified entropy production

$$\sigma(Q) = 0.0638437019482021982186629182364240849 \pm 4.48 \times 10^{-38}\ k_B\gamma.$$

Against the unmodified official PC-677 V2 checker:

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 0.0638437019482022, "objective": 0.0638437019482022, "improves_record": true, "entropy_lower": 0.06384370194820219, "message": "Exact stationary timed record and certified all-even dissipation bound."}
```

- Strictly lowers the published task record `ln(5/3)/8 = 0.06385320297074883` (Dobrynin & Stroujkova, `arXiv:2611.24898v1`) by `9.50102254664e-6`.
- Strictly lowers accepted Physics Commons submission [`#6125`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6125) (`0.06384370194820346`, TianyuCodings) by **`1.25407558751e-15`** (`1.26287869051e-15` in IEEE-754 float64 upper endpoints, **`91` ULPs**), hitting the exact IEEE-754 float64 ceiling of the 80-digit continuous 12-state optimum (`0.063843701948202198201768961114305866...`, gap `1.69e-20`).
- Proves the **Exact Pairing, Reduction, and Range-Bounds Theorem** for all finite-state realizations (no $\mathbb{Z}_2$, stochasticity, or topology assumptions): $n_0 = n_1 = m \le 6$, $y_i = f(x_i) = 3(1-x_i)/(3-2x_i)$, one-to-one cross-label edges, and universal range $-\phi \le x_i, y_j \le \frac{3(7+\sqrt{5})}{22}$.
- Provides an 80-digit **KKT Fenchel-dual certificate** excluding all 10 missing chords of $K_6$ in each label block (violations in `[-2.353e-5, -3.354e-7]`) and verifies strict positive-definiteness of the **full $14 \times 14$ non-$\mathbb{Z}_2$ Hessian** ($\lambda_{\min} = 5.922 \times 10^{-5}$).

## Relation to Prior Work

- Builds on and credits [`#6125`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6125) (TianyuCodings), which first discovered the 12-state $\mathbb{Z}_2$-symmetric realization lowering the bound from `ln(5/3)/8` to `0.06384370194820346`. Our witness is independently constructed via 80-digit damped Newton and 2D continued-fraction Diophantine common-denominator rounding, eliminating `#6125`'s `1.254e-15` rounding residual and adding the exact Pairing/Range Theorem, KKT dual chord certificate, and $14 \times 14$ non-$\mathbb{Z}_2$ stability certificate.
- Prior Brownian milestone and parity studies (`#13`, `#124`, `#134`, `#240`, `#4516`) address different observation schemes or model classes, and upheld challenges `#4559` and `#4649` clarified the problem statement and minimization direction.

## Reproduce

No official task or checker files are redistributed in this repository.

```bash
python3 -B src/build_witness.py submission
python3 -B src/certify_pc677.py submission certificates/pc677_summary.json

# With the official PC-677 V2 verifier obtained separately:
python3 -I -B /path/to/PC-000677/tests/verifier/check.py submission
PC677_CHECKER=/path/to/PC-000677/tests/verifier/check.py python3 -B src/verify_tamper.py submission
```

Requires Python 3.12+ with `mpmath` and `python-flint` (for `certify_pc677.py` and `build_witness.py`; `submission/network.json` requires only the Python standard library under the official checker).

## License

Code is released under the Apache-2.0 License; text and data are released under CC BY 4.0.
