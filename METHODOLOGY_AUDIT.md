# Methodological Conservativeness & Statistical Audit (`v3.0.0`)

This note documents the four defensive statistical and metrological safeguards enforced in `BL05-velocity-audit` (`v3.0.0`) to prevent confirmation bias, $1/v$ drift leakage, and look-elsewhere inflation in velocity-stratified gas-TPC neutron lifetime spectroscopy.

---

In the stepped alternative hypothesis $H_1$, the Born-rule Fresnel power reflection factor $R_{\mathcal{T}} = 2.0188580 \times 10^{-3}$ and the five-mode velocity ladder $v_k = v_c(k/3)^{5/3}$ are locked *a priori*, leaving only a single bounded scale parameter $v_c \in [300, 2000]\,\mathrm{m/s}$ ($\Delta k = 1$) beyond $H_0$.

* **Why Wilks' theorem does not apply:** Because $R_{\mathcal{T}} > 0$ is fixed rather than floated through zero, $H_0$ is non-nested in $H_1$ over $[300, 2000]\,\mathrm{m/s}$. Downward noise fluctuations yield $\Delta\chi^2 < 0$, while scanning $v_c$ over upward fluctuations introduces a 1D look-elsewhere trials factor.
* **Frequentist calibration:** Rather than quoting naive asymptotic $\chi^2_1$ thresholds ($\Delta\chi^2 \ge 6.63$), the audit suite calibrates exact empirical 95% and 99% null quantiles directly from 10,000-trial Monte Carlo ensembles (`rng_seed = 20261202`) using a compiler-independent Polar Box–Muller generator (`PortablePolarNormal01` over `std::mt19937_64`), yielding identical thresholds across GCC (`libstdc++`), Clang (`libc++`), MSVC, and Python.

---

Positive-ion space-charge drift in a pulsed gas TPC scales approximately as $1/v$. Across the single-campaign Regime (A) window $[390, 1650)\,\mathrm{m/s}$, the centered $1/v$ nuisance vector $u_{1/v,i} = 950/v_i - 1$ exhibits an $86.9\%$ $\Sigma_{\mathrm{tot}}^{-1}$-weighted squared correlation with $\bar{\tau}_i(H_1)$ ($75.7\%$ in seven-cohort Regime B).

* **Deliberate sensitivity trade-off for false-positive control:** Profiling $\beta_{\mathrm{sc}} \sim \mathcal{N}(0, \sigma_\beta^2)$ identically under both $H_0$ and $H_1$ inside the Cholesky-whitened likelihood ($\Sigma_{\mathrm{tot}} = LL^{\mathsf{T}}$, $\rho_{\mathrm{edge}} = 0.25$) intentionally reduces Regime (A) Asimov sensitivity from $\Delta\chi^2 = 7.86$ (fixed $\beta_{\mathrm{sc}} = 0$) to $5.54$ at $\sigma_\beta = 0.65\,\mathrm{s}$.
* **Quantified impact:** Leaving $\beta_{\mathrm{sc}} = 0$ fixed under realistic $\sigma_{\beta,\mathrm{gen}} = 0.65\,\mathrm{s}$ drift scatter inflates naive $\Delta\chi^2 \ge 6.63$ false positives to $3.9\%$ in Regime (A) and $9.1\%$ in Regime (B) (pushing 99% null tails to $10.16$ and $22.66$). Symmetric profiling suppresses drift leakage, stabilizing calibrated 99% thresholds at $7.58$ (Regime A) and $8.42$ (Regime B) and lifting Regime (B) 99%-CL discovery power from $56.7\%$ to $73.2\%$ ($95.6\%$ when external drift calibration constrains $\sigma_\beta \le 0.25\,\mathrm{s}$).

---

## 3. Unaltered CKM Unitarity Propagation

Restoring the $v \to 0$ rest-frame anchor $\hat{\tau}_0 = 877.75\,\mathrm{s}$ yields $|V_{ud}|_0 = 0.97442$ and a first-row CKM unitarity residual $\Delta_{\mathrm{CKM}} = -0.00018$ (under the Czarnecki–Marciano–Sirlin radiative-correction benchmark with post-2002 $g_A = 1.27622$), with consistent sub-$1\sigma$ residuals across Seng *et al.* radiative corrections and PERKEO III / PDG $g_A$ conventions. No parameter is tuned to force $\Delta_{\mathrm{CKM}} = 0$.

---

## 4. Two-Tier FIPS 180-4 SHA-256 Cohort Blinding

To eliminate experimenter confirmation bias during fiducial cut selection, space-charge core radius ($r_0$) tuning, and covariance calibration, unblinded cohort estimators $\hat{\tau}_i$ are masked using a deterministic FIPS 180-4 SHA-256 protocol (`BL05-PRC-2026-AUDIT-SALT-V3`):

1. **Global anchor mask:** Big-endian 64-bit digest of `salt + ":GLOBAL"` maps uniformly onto $\Delta_{\mathrm{glob}} \in [-15.0, +15.0]\,\mathrm{s}$ (`-1.7872 s` for the default salt), concealing $\tau_0$ and $|V_{ud}|$.
2. **Zero-sum cohort shape mask:** Paired digests (`:COHORT:i:A`, `:COHORT:i:B`) generate Box–Muller normal draws centered to exact zero sum ($\sum_i \delta_i^{\mathrm{SHA}} = 0$, $\mathrm{RMS} = 1.50\,\mathrm{s}$), concealing velocity-dependent step structure until cut freeze and public hash verification.