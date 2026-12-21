#!/usr/bin/env python3
"""
scripts/generate_figures.py
===========================
Generates publication-quality Figure 1 for the J-PARC MLF BL05 Physical Review C
manuscript strictly from golden_bl05_fixture.json and bl05_audit_config.ini
with zero hardcoded physics numbers.

Displays:
  - Regime (A) six-cohort Asimov expectations (unblinded) and SHA-256 blinded points
  - Exact Born-rule Fresnel 5-mode curve H_1 (tau_0 = 877.75 s, v_c = 939.02 m/s)
  - Profiled H_0 + 1/v nuisance baseline (illustrating 86.9% collinearity)
  - Vertical node markers v_2, v_3, v_4 spanning [390, 1650) m/s

Usage:
    python3 scripts/generate_figures.py --output figures/Figure1_BL05_Audit.pdf
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from verify_bl05_v3_golden import (  # noqa: E402
    AuditConfig,
    load_ini_config,
    psi_activation,
)


def generate_figure_1(
    cfg: AuditConfig,
    golden_path: str,
    output_path: str,
) -> None:
    with open(golden_path, "r", encoding="utf-8") as f:
        entries = json.load(f)["entries"]

    R_T = float(entries["02_R_T"])
    tau_inf = float(entries["03_tau_inf_s"])
    tau_asimov = np.asarray(entries["10_cohort_asimov_tau_A"], dtype=np.float64)
    tau_blind = np.asarray(entries["13_sha256_blinded_tau_A_s"], dtype=np.float64)
    r2_A = float(entries["16_collinearity_r2_regime_A"]) * 100.0
    h0_tau0 = float(entries["18_null_fit_matched_A_tau0_s"])
    h0_beta = float(entries["19_null_fit_matched_A_beta_sc_s"])
    h1_tau0 = float(entries["20_varpro_h1_A_tau0_s"])
    h1_vc = float(entries["21_varpro_h1_A_vc_mps"])

    v_cent = np.asarray(cfg.v_cent_A, dtype=np.float64)
    sig_stat = np.asarray(cfg.sigma_stat_A, dtype=np.float64)
    sig_edge = np.asarray(cfg.sigma_edge_A, dtype=np.float64)
    sig_tot = np.sqrt(sig_stat ** 2 + sig_edge ** 2)

    v_grid = np.linspace(320.0, 1720.0, 1000)
    tau_h1_curve = np.array(
        [h1_tau0 / (1.0 - R_T * psi_activation(float(v), h1_vc, "5mode", cfg)) for v in v_grid]
    )
    tau_h0_curve = h0_tau0 + h0_beta * ((cfg.v_ref_mps / v_grid) - 1.0)

    # In-band transition nodes k = 2, 3, 4
    phi_3d = cfg.T_M / cfg.K_3
    in_band_nodes = [(k, h1_vc * math.pow(float(k) / cfg.K_3, phi_3d)) for k in (2, 3, 4)]

    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)

    # Smooth model curves
    ax.plot(
        v_grid,
        tau_h1_curve,
        color="#1f4e79",
        linewidth=2.0,
        label=rf"$H_1$: Fresnel 5-mode ($\tau_0={h1_tau0:.2f}\,\mathrm{{s}},\ v_c={h1_vc:.2f}\,\mathrm{{m/s}}$)",
        zorder=3,
    )
    ax.plot(
        v_grid,
        tau_h0_curve,
        color="#c0392b",
        linestyle="--",
        linewidth=1.8,
        label=rf"$H_0 + 1/v$ profiled ($\sigma_\beta={cfg.sigma_beta_matched_s:.2f}\,\mathrm{{s}},\ R^2_{{1/v}}={r2_A:.1f}\%$)",
        zorder=2,
    )

    # Reference plateaus
    ax.axhline(cfg.tau_0_s, color="#555555", linestyle=":", linewidth=1.0, alpha=0.8)
    ax.axhline(tau_inf, color="#555555", linestyle=":", linewidth=1.0, alpha=0.8)
    ax.text(630.0, cfg.tau_0_s - 0.32, rf"$\tau_0 = {cfg.tau_0_s:.2f}\,\mathrm{{s}}$", fontsize=8, color="#444444")
    ax.text(630.0, tau_inf + 0.14, rf"$\tau_\infty = {tau_inf:.2f}\,\mathrm{{s}}$", fontsize=8, color="#444444")

    # Vertical node markers
    for k, vk in in_band_nodes:
        ax.axvline(vk, color="#8e44ad", linestyle="-.", linewidth=0.9, alpha=0.55, zorder=1)
        ax.text(vk + 14.0, 886.95, rf"$v_{k}$", fontsize=8.5, color="#6c3483")

    # Cohort points (unblinded Asimov + SHA-256 blinded audit column)
    ax.errorbar(
        v_cent,
        tau_asimov,
        yerr=sig_tot,
        fmt="o",
        color="#1f4e79",
        markersize=5.5,
        capsize=3,
        linewidth=1.2,
        label=r"Regime (A) Asimov $\bar{\tau}_i(H_1)$",
        zorder=4,
    )
    ax.errorbar(
        v_cent + 14.0,
        tau_blind,
        yerr=sig_tot,
        fmt="s",
        color="#7f8c8d",
        markerfacecolor="white",
        markersize=5.0,
        capsize=2.5,
        linewidth=1.0,
        alpha=0.85,
        label=r"SHA-256 blinded $\hat{\tau}_i^{\mathrm{blind}}$",
        zorder=3,
    )

    ax.set_xlim(320.0, 1720.0)
    ax.set_ylim(875.5, 887.8)
    ax.set_xlabel(r"Reconstructed Neutron Velocity $v\ [\mathrm{m/s}]$", fontsize=10)
    ax.set_ylabel(r"Cohort Lifetime $\tau_n(v)\ [\mathrm{s}]$", fontsize=10)
    ax.set_title("J-PARC MLF BL05 Regime (A) Velocity-Stratified Audit Benchmark", fontsize=10.5, pad=8)
    ax.grid(True, linestyle=":", alpha=0.4)
    ax.legend(loc="lower right", fontsize=8, frameon=True, framealpha=0.92)

    out_dir = os.path.dirname(output_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)
    print(f"[OK] Saved Figure 1 to {output_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate Figure 1 from golden_bl05_fixture.json")
    parser.add_argument("--config", type=str, default=str(REPO_ROOT / "bl05_audit_config.ini"))
    parser.add_argument("--golden", type=str, default=str(REPO_ROOT / "golden_bl05_fixture.json"))
    parser.add_argument("--output", type=str, default=str(REPO_ROOT / "Figure1_BL05_Audit.pdf"))
    args = parser.parse_args()

    cfg = load_ini_config(args.config) if os.path.isfile(args.config) else AuditConfig()
    generate_figure_1(cfg, args.golden, args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())