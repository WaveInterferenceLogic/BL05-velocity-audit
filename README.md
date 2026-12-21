# J-PARC MLF BL05 Velocity-Stratified Neutron Lifetime & Space-Charge Audit Suite (`v3.0.0`, Rev. 2)

[![Preprint DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25469391.svg)](https://doi.org/10.5281/zenodo.25469391)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25468667.svg)](https://doi.org/10.5281/zenodo.25468667)


Reproducible, zero-dependency ISO C++17 and Python 3.10+ / NumPy verification suite accompanying the *Physical Review C* manuscript and Supplemental Material:

> **Proposed Resolution of the Free Neutron Lifetime Anomaly via Velocity-Stratified In-Beam Spectroscopy and Space-Charge Inversion: High-Fidelity Simulation and Audit Protocol**
> Justin L. Cameron (Wave Interference Logic, Clinton, Massachusetts 01510, USA; ORCID: `0009-0006-6335-2400`)

---

## Architectural Overview

1. **Core-Regularized TPC Electrostatics & Banach Fixed-Point ToF Inverter:** Positive-sign cylindrical drift kernel $G(y; y_0, r_0)$ ($G_{\max} = 1.574213$ at $y_0 = 0.085\,\mathrm{m}$, $r_0 = 0.018\,\mathrm{m}$), rank-one Fisher collinearity reduction onto $\eta_{\mathrm{sc}} = \alpha\lambda_{\mathrm{ref}}$, $C^\infty$ odd-symmetric vertex restoration $R_{\mathrm{sc}}(x_{\mathrm{rec}}, y_{\mathrm{rec}})$, and Banach ToF solver ($|g'(v)| \le 1.09 \times 10^{-7}$ nominal; $\kappa \le 1.84 \times 10^{-3}$ guard bound).
2. **200-Panel Composite Simpson Dwell Quadrature:** Exact harmonic dwell-time cohort integration over pulsed cold-neutron flux envelope $\Phi(v)$ eliminating midpoint bin-curvature bias across localized transitions.
3. **Cholesky-Whitened Covariance & Symmetric $1/v$ Nuisance Profiling:** Pure-loop lower-triangular factorization $\Sigma_{\mathrm{tot}} = LL^T$ ($\det\Sigma_{\mathrm{tot}} = 1.23201356\,\mathrm{s}^{12}$, $\|LL^T - \Sigma_{\mathrm{tot}}\|_F = 2.48 \times 10^{-16}$) profiling centered $1/v$ drift amplitude $\beta_{\mathrm{sc}} \sim \mathcal{N}(0, \sigma_\beta^2)$ identically under $H_0$ and $H_1$.
4. **Born-Rule Fresnel 5-Mode Closure & Variable-Projection Brent Solver:** Impedance-locked reflectance $R_{\mathcal{T}} = 2.0188580 \times 10^{-3}$ ($\tau_0 = 877.75\,\mathrm{s} \to \tau_\infty = 886.7006\,\mathrm{s}$, $\Delta k = 1$ scale parameter $v_c \in [300, 2000]\,\mathrm{m/s}$) and secondary Fibonacci-prime schedule $\mathcal{M}_{\mathcal{FP}} = \{1, 2, 3, 5, 13\}$, solved via exact $2\times 2$ inner GLS, 65-point grid bracketing, and safeguarded parabolic/golden-section refinement (`rel_tol = 1e-12`).
5. **Two-Tier FIPS 180-4 SHA-256 Cohort Blinding:** Deterministic big-endian 64-bit digest mapping (`BL05-PRC-2026-AUDIT-SALT-V3`) generating global offset $\Delta_{\mathrm{glob}} = -1.7872\,\mathrm{s}$ and zero-sum Box-Muller cohort mask $\delta_i^{\mathrm{SHA}}$ ($\mathrm{RMS} = 1.50\,\mathrm{s}$).
6. **Compiler-Independent 10,000-Trial Non-Nested Monte Carlo Calibrator:** Explicit `PortablePolarNormal01` Box-Muller generator over 64-bit Mersenne Twister (`rng_seed = 20261202`), ensuring identical frequentist look-elsewhere critical quantiles and detection powers across GCC (`libstdc++`), Clang (`libc++`), MSVC, and Python.

---

## Repository Manifest

| File | Role |
|---|---|
| `bl05_velocity_audit.cpp` | Self-contained standard-library ISO C++17 reference engine, fixture generator/verifier, and 10,000-trial MC calibrator |
| `verify_bl05_v3_golden.py` | Independent Python 3.10+ / NumPy cross-verification engine with exact `MT19937_64` + `PortablePolarNormal01` replica |
| `bl05_audit_config.ini` | Deterministic geometry, guardrail, flux, cohort, covariance, optimizer, CKM, and blinding configuration schema |
| `golden_bl05_fixture.json` | 27-entry IEEE-754 `binary64` golden benchmark fixture verified to `< 2.0e-13` (`0.000e+00` on POSIX/UCRT64) |
| `run_parity.sh` | Turnkey bash build, 27-entry parity verifier, and optional `--mc` cross-language Monte Carlo diff runner |
| `Makefile` / `CMakeLists.txt` | Standard Make (`make`, `make check`, `make mc`, `make audit`) and CMake (`ctest`) build files |
| `.github/workflows/ci_parity_audit.yml` | Automated GitHub Actions CI workflow running strict `-Werror` compilation, 27-entry parity, and 10,000-trial MC |
| `CITATION.cff` / `LICENSE` | Software citation metadata (`v3.0.0`) and MIT open-source license |

---

## Quick Start (Linux / macOS / Windows MSYS2 UCRT64)

### 1. One-Command Build & Parity Audit
```bash
bash ./run_parity.sh          # Compile + summary + 27-entry C++17 & Python golden parity
bash ./run_parity.sh --mc     # Full audit including 10,000-trial C++17 vs. Python MC diff
```

### 2. Manual Compilation & Verification
```bash
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Werror \
    -fno-fast-math -ffp-contract=off bl05_velocity_audit.cpp -o bl05_velocity_audit -lm

# Print deterministic physics, Table 1/2 Asimov sweeps, and CKM summary
./bl05_velocity_audit --config bl05_audit_config.ini

# Verify all 27 entries of golden_bl05_fixture.json + run 10,000-trial non-nested MC
./bl05_velocity_audit --config bl05_audit_config.ini \
    --verify-golden golden_bl05_fixture.json --run-mc 10000

# Independent Python/NumPy cross-verification + bit-identical 10,000-trial MC
python3 verify_bl05_v3_golden.py --config bl05_audit_config.ini \
    --verify-golden golden_bl05_fixture.json --run-mc 10000
```

---

## Reference 10,000-Trial Non-Nested Monte Carlo Output (`rng_seed = 20261202`)

Running `--run-mc 10000` in either `bl05_velocity_audit` (C++17) or `verify_bl05_v3_golden.py` (Python) reproduces Section 5.2 of the Main Manuscript and Table S1 of the Supplemental Material verbatim:

| Campaign & Inference Mode | Naive $\Delta\chi^2 \ge 6.63$ Type-I ($H_0$) | Null $\Delta\chi^2_{\mathrm{crit},95\%}$ | Null $\Delta\chi^2_{\mathrm{crit},99\%}$ | $H_1$ Power (95% CL) | $H_1$ Power (99% CL) |
|---|---|---|---|---|---|
| Regime (A) (`gen=0.65 s, fit=0.00 s`) | `3.9%` | `5.92` | `10.16` | `71.0%` | `44.6%` |
| Regime (A) (`gen=0.65 s, fit=0.65 s`) | `1.9%` | `4.72` | `7.58` | `70.4%` | `44.9%` |
| Regime (B) (`gen=0.65 s, fit=0.00 s`) | `9.1%` | `11.07` | `22.66` | `82.8%` | `56.7%` |
| Regime (B) (`gen=0.65 s, fit=0.65 s`) | `2.3%` | `4.76` | `8.42` | `90.4%` | `73.2%` |
| Regime (B) (`gen=0.25 s, fit=0.25 s`) | `1.2%` | `2.69` | `7.30` | `99.2%` | `95.6%` |

---

## Independent Referee Mutation & Regeneration Checks

```bash
# Regenerate golden JSON from C++17 and verify byte-exact match
./bl05_velocity_audit --config bl05_audit_config.ini --write-golden /tmp/fresh_golden.json
diff -u golden_bl05_fixture.json /tmp/fresh_golden.json

# Negative mutation check (confirm non-zero exit code on perturbed R_T)
sed 's/"02_R_T": 0.002018858/"02_R_T": 0.002018999/' golden_bl05_fixture.json > /tmp/perturbed.json
./bl05_velocity_audit --config bl05_audit_config.ini --verify-golden /tmp/perturbed.json || echo "Caught mutation (C++)"
python3 verify_bl05_v3_golden.py --config bl05_audit_config.ini --verify-golden /tmp/perturbed.json || echo "Caught mutation (Python)"
rm -f /tmp/fresh_golden.json /tmp/perturbed.json
```
