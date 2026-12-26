# PC-12170 — Partial Result: Audit, Theorems, and Repaired Solver for the Two-Higgs-Doublet Proxy Transition

This repository contains a **partial result** for Physics Commons problem **PC-12170** (*Nonperturbative LISA forecasts for the two-Higgs-doublet transition*, `PC-012170`).

## What Is Included (and What Remains Open)

- **Proved results & analysis (`proof.md`):** Four sections: (1) Theorem 1 — exact valley-decoupling degeneracy, universal lower bound $\sigma_{\mathrm{2D}} \ge \sqrt{2B}/6$, and rigorous upper bound $\sigma_{\mathrm{2D}}(B,0,c) \le \sigma_{\mathrm{valley}}(B) - K(B)/c + \mathcal{O}(c^{-2})$ (equality numerically supported); (2) Theorem 2 — radiation-era FRW integral exactness, Laplace asymptotics, and closed-form Riemann bias / Euler–Maclaurin $\mathcal{O}(\xi^4)$ superconvergence laws; (3) Section 5 (Theorem 3, conditional on the added pressure term $-\Delta p\,p(h)$) — thin-wall breakdown scaling $\Phi(u)$, explicitly presented as a special case/reparameterization of F. C. Adams (*Phys. Rev. D* **48**, 2800 (1993), `arXiv:hep-ph/9302321`, Eq. (3.18) verified to `< 0.033`), plus conditional 2D $O(3)$ bounce numerics under $p_3(h) = h^2(3-2h)$ showing strong sensitivity to the unspecified interpolant $p(h)$; and (4) Theorem 4 — exact $\alpha_L/\alpha_{\mathrm{bag}}/\alpha_\theta^{\mathrm{lin}}$ conventions and Caprini et al. (2020) **sound-wave template estimates without turbulence** (not upper bounds, since turbulence may add signal when $\tau_{\mathrm{sh}} H_* < 1$).
- **Repaired C++ solver (`solve_fixed.cpp.gz`):** Fixes the constrained-path degeneracy via a 2D geodesic solver (Chebyshev-clustered quadrature + sine-basis L-BFGS), eliminates Riemann step-size bias via adaptive 8-point Gauss–Legendre quadrature with continuous Brent root-finding for $T_n$, $T_p$ ($I=0.34$), $T_{30}$ ($c=0.3$), and $T_{1/e}$ ($I=1$), adds optional Langer fluctuation prefactor $(S_3/(2\pi T))^{3/2}$, adds high-precision 1D (`long double` RK4) and coupled 2D path-deformed $O(3)$ spherical-bounce solvers, adds exact Caprini et al. (2020) Eqs. (29)/(32) GW forecasts, and evaluates published 3D-lattice 2HDM benchmarks BM1 and BM2 (`arXiv:1904.01329`).
- **Complete forensic archive (`archive/`):** Verbatim original `archive/solve.cpp`, lossless deterministic `gzip -9 -n` copies of all 4 production shards (`archive/results_0.json.gz`–`archive/results_3.json.gz`, `32,768` realizations, `failed = 0`), `archive/problem.json`, and `archive/original_README.md`.
- **Open scope:** `PC-12170` remains **open**. Neither the theorems nor the repaired solver perform controlled 4D→3D dimensional reduction matching retaining the second doublet at large quartic couplings, lattice Monte Carlo thermodynamics or real-time nucleation rates, gauge/angular/CP/charged-scalar dynamics, or coupled hydrodynamic wall-speed calculations.

## Files

- `proof.md` — Full mathematical proofs, tables, audit findings, gap matrix, and verified citations.
- `summary.json` — Machine-readable summary of all headline results and open items.
- `solve_fixed.cpp.gz` — Repaired OpenMP C++17 solver (decompress with `gzip -dc solve_fixed.cpp.gz > solve_fixed.cpp`).
- `data/fixed_results.json` — Complete output of `solve_fixed` across Parts 1–5 (including all `32,768` realizations).
- `data/orig_parity_check.json` — Bit-for-bit (`max_abs_diff = 0.0`) parity check of `solve_fixed --dump-orig` against all `32,768` archived records.
- `archive/solve.cpp`, `archive/results_0.json.gz`–`archive/results_3.json.gz` — Verbatim original solver and compressed 4-shard dataset.
- `verify.py`, `verify.sh` — Pure Python 3 standard-library deterministic verifier (includes 12 isolated tamper tests and privacy/hygiene scan).
- `check_output.txt` — Exact output of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (verified byte-identical across two consecutive runs).
- `manifest.json` — SHA-256 checksums of all repository files.
- `log.md` — Chronological work log covering literature checks, code audit, self-caught draft bug fix, compute runs, and verification.
- `LICENSE` — Apache-2.0 for code, CC BY 4.0 for text and data.

## Reproducing the Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

No third-party Python packages are required (pure Python 3 standard library).

To rebuild and run the repaired C++ solver:

```bash
gzip -dc solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -Wall -Wextra -fopenmp solve_fixed.cpp -o solve_fixed
OMP_NUM_THREADS=4 ./solve_fixed full fixed_results.json
```
