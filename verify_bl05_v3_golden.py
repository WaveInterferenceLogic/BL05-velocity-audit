#!/usr/bin/env python3
"""
verify_bl05_v3_golden.py
========================
Independent Python 3.10+ / NumPy Cross-Verification Engine (Version 3.0.0)
for Velocity-Stratified In-Beam Neutron Lifetime Spectroscopy & Gas-TPC
Space-Charge Inversion at J-PARC MLF BL05.

Author: Justin L. Cameron (Wave Interference Logic, Clinton, MA 01510, USA)
ORCID:  0009-0006-6335-2400 | justinlcameron@gmail.com

Enforces strict IEEE-754 binary64 loop-order parity (< 2e-13 relative error,
achieving 0.000e+00 exact parity on x86_64/ARM64 libm) across all 27 entries of
golden_bl05_fixture.json against bl05_velocity_audit.cpp.
"""

from __future__ import annotations

import argparse
import configparser
import dataclasses
import hashlib
import json
import math
import os
import sys
from typing import Dict, List, Sequence, Tuple

import numpy as np

PI_VAL: float = 3.141592653589793238462643383279502884
UINT64_MAX_F: float = float(0xFFFFFFFFFFFFFFFF)
TWO_POW_64_F: float = 18446744073709551616.0


@dataclasses.dataclass
class AuditConfig:
    K_3: float = 3.0
    T_M: float = 5.000000
    T_A: float = 5.4704554
    eta_w: float = 0.04
    tau_0_s: float = 877.75
    vc_benchmark_mps: float = 939.02

    L_tof_m: float = 16.5
    x_0_m: float = 0.0
    y_0_m: float = 0.085
    r_0_m: float = 0.018
    v_ref_mps: float = 950.0
    eta_sc_nominal_s: float = 1.2e-9
    eta_sc_guard_s: float = 2.0e-5
    G_guard_bound: float = 1.6
    delta_perp_0_m: float = 2.5e-4
    delta_par_0_m: float = 1.8e-4

    dt_eff_min_s: float = 1.0e-6
    v_min_mps: float = 50.0
    v_max_mps: float = 10000.0
    x_min_m: float = -0.150
    x_max_m: float = 0.150
    y_min_m: float = 0.005
    y_max_m: float = 0.165
    banach_rel_tol: float = 1.0e-14
    banach_max_iter: int = 24

    v_peak_mps: float = 850.0
    sigma_v_mps: float = 450.0
    power_exp: float = 1.2
    simpson_panels: int = 200

    rho_edge: float = 0.25
    sigma_beta_matched_s: float = 0.65
    sigma_beta_sweep_s: List[float] = dataclasses.field(
        default_factory=lambda: [0.0, 0.25, 0.65, 1.25, 2.00]
    )
    regime_B_lum_scale: float = 2.5
    regime_B_edge_divisor: float = 2.0

    v_min_A: List[float] = dataclasses.field(
        default_factory=lambda: [390.0, 520.0, 715.0, 910.0, 1135.0, 1395.0]
    )
    v_max_A: List[float] = dataclasses.field(
        default_factory=lambda: [520.0, 715.0, 910.0, 1135.0, 1395.0, 1650.0]
    )
    v_cent_A: List[float] = dataclasses.field(
        default_factory=lambda: [450.0, 620.0, 810.0, 1020.0, 1260.0, 1550.0]
    )
    sigma_stat_A: List[float] = dataclasses.field(
        default_factory=lambda: [1.10, 0.90, 0.80, 0.85, 1.00, 1.25]
    )
    sigma_edge_A: List[float] = dataclasses.field(
        default_factory=lambda: [0.45, 0.35, 0.28, 0.24, 0.22, 0.20]
    )

    b0_v_min: float = 180.0
    b0_v_max: float = 390.0
    b0_v_cent: float = 260.0
    b0_sigma_stat: float = 1.15
    b0_sigma_edge: float = 0.28

    vc_min_mps: float = 300.0
    vc_max_mps: float = 2000.0
    grid_points: int = 65
    brent_rel_tol: float = 1.0e-12
    brent_max_iter: int = 100

    salt_passphrase: str = "BL05-PRC-2026-AUDIT-SALT-V3"
    global_half_span_s: float = 15.0
    cohort_mask_rms_s: float = 1.50

    K_eff_cms_s: float = 4905.7
    K_eff_seng_s: float = 4900.6
    g_A_post2002: float = 1.27622
    g_A_perkeo3: float = 1.27641
    g_A_pdg: float = 1.2754
    V_us: float = 0.2243
    V_ub: float = 0.00382

    default_trials: int = 10000
    rng_seed: int = 20261202
    parity_rel_tol: float = 2.0e-13


def _parse_csv(raw: str) -> List[float]:
    return [float(tok.strip()) for tok in raw.split(",") if tok.strip()]


def load_ini_config(path: str) -> AuditConfig:
    cfg = AuditConfig()
    cp = configparser.ConfigParser(inline_comment_prefixes=("#",))
    cp.optionxform = str  # type: ignore[assignment]
    with open(path, "r", encoding="utf-8") as f:
        cp.read_file(f)

    if "constitutive" in cp:
        s = cp["constitutive"]
        cfg.K_3 = float(s.get("K_3", cfg.K_3))
        cfg.T_M = float(s.get("T_M", cfg.T_M))
        cfg.T_A = float(s.get("T_A", cfg.T_A))
        cfg.eta_w = float(s.get("eta_w", cfg.eta_w))
        cfg.tau_0_s = float(s.get("tau_0_s", cfg.tau_0_s))
        cfg.vc_benchmark_mps = float(s.get("vc_benchmark_mps", cfg.vc_benchmark_mps))

    if "tpc_geometry" in cp:
        s = cp["tpc_geometry"]
        cfg.L_tof_m = float(s.get("L_tof_m", cfg.L_tof_m))
        cfg.x_0_m = float(s.get("x_0_m", cfg.x_0_m))
        cfg.y_0_m = float(s.get("y_0_m", cfg.y_0_m))
        cfg.r_0_m = float(s.get("r_0_m", cfg.r_0_m))
        cfg.v_ref_mps = float(s.get("v_ref_mps", cfg.v_ref_mps))
        cfg.eta_sc_nominal_s = float(s.get("eta_sc_nominal_s", cfg.eta_sc_nominal_s))
        cfg.eta_sc_guard_s = float(s.get("eta_sc_guard_s", cfg.eta_sc_guard_s))
        cfg.G_guard_bound = float(s.get("G_guard_bound", cfg.G_guard_bound))
        cfg.delta_perp_0_m = float(s.get("delta_perp_0_m", cfg.delta_perp_0_m))
        cfg.delta_par_0_m = float(s.get("delta_par_0_m", cfg.delta_par_0_m))

    if "guardrails" in cp:
        s = cp["guardrails"]
        cfg.dt_eff_min_s = float(s.get("dt_eff_min_s", cfg.dt_eff_min_s))
        cfg.v_min_mps = float(s.get("v_min_mps", cfg.v_min_mps))
        cfg.v_max_mps = float(s.get("v_max_mps", cfg.v_max_mps))
        cfg.x_min_m = float(s.get("x_min_m", cfg.x_min_m))
        cfg.x_max_m = float(s.get("x_max_m", cfg.x_max_m))
        cfg.y_min_m = float(s.get("y_min_m", cfg.y_min_m))
        cfg.y_max_m = float(s.get("y_max_m", cfg.y_max_m))
        cfg.banach_rel_tol = float(s.get("banach_rel_tol", cfg.banach_rel_tol))
        cfg.banach_max_iter = int(s.get("banach_max_iter", cfg.banach_max_iter))

    if "flux_quadrature" in cp:
        s = cp["flux_quadrature"]
        cfg.v_peak_mps = float(s.get("v_peak_mps", cfg.v_peak_mps))
        cfg.sigma_v_mps = float(s.get("sigma_v_mps", cfg.sigma_v_mps))
        cfg.power_exp = float(s.get("power_exp", cfg.power_exp))
        cfg.simpson_panels = int(s.get("simpson_panels", cfg.simpson_panels))

    if "covariance" in cp:
        s = cp["covariance"]
        cfg.rho_edge = float(s.get("rho_edge", cfg.rho_edge))
        cfg.sigma_beta_matched_s = float(s.get("sigma_beta_matched_s", cfg.sigma_beta_matched_s))
        if "sigma_beta_sweep_s" in s:
            cfg.sigma_beta_sweep_s = _parse_csv(s["sigma_beta_sweep_s"])
        cfg.regime_B_lum_scale = float(s.get("regime_B_lum_scale", cfg.regime_B_lum_scale))
        cfg.regime_B_edge_divisor = float(s.get("regime_B_edge_divisor", cfg.regime_B_edge_divisor))

    if "cohorts_regime_A" in cp:
        s = cp["cohorts_regime_A"]
        if "v_min_mps" in s:
            cfg.v_min_A = _parse_csv(s["v_min_mps"])
        if "v_max_mps" in s:
            cfg.v_max_A = _parse_csv(s["v_max_mps"])
        if "v_cent_mps" in s:
            cfg.v_cent_A = _parse_csv(s["v_cent_mps"])
        if "sigma_stat_s" in s:
            cfg.sigma_stat_A = _parse_csv(s["sigma_stat_s"])
        if "sigma_edge_s" in s:
            cfg.sigma_edge_A = _parse_csv(s["sigma_edge_s"])

    if "cohort_B0_vcn" in cp:
        s = cp["cohort_B0_vcn"]
        cfg.b0_v_min = float(s.get("v_min_mps", cfg.b0_v_min))
        cfg.b0_v_max = float(s.get("v_max_mps", cfg.b0_v_max))
        cfg.b0_v_cent = float(s.get("v_cent_mps", cfg.b0_v_cent))
        cfg.b0_sigma_stat = float(s.get("sigma_stat_s", cfg.b0_sigma_stat))
        cfg.b0_sigma_edge = float(s.get("sigma_edge_s", cfg.b0_sigma_edge))

    if "varpro_optimizer" in cp:
        s = cp["varpro_optimizer"]
        cfg.vc_min_mps = float(s.get("vc_min_mps", cfg.vc_min_mps))
        cfg.vc_max_mps = float(s.get("vc_max_mps", cfg.vc_max_mps))
        cfg.grid_points = int(s.get("grid_points", cfg.grid_points))
        cfg.brent_rel_tol = float(s.get("brent_rel_tol", cfg.brent_rel_tol))
        cfg.brent_max_iter = int(s.get("brent_max_iter", cfg.brent_max_iter))

    if "blinding" in cp:
        s = cp["blinding"]
        cfg.salt_passphrase = s.get("salt_passphrase", cfg.salt_passphrase).strip()
        cfg.global_half_span_s = float(s.get("global_half_span_s", cfg.global_half_span_s))
        cfg.cohort_mask_rms_s = float(s.get("cohort_mask_rms_s", cfg.cohort_mask_rms_s))

    if "ckm_electroweak" in cp:
        s = cp["ckm_electroweak"]
        cfg.K_eff_cms_s = float(s.get("K_eff_cms_s", cfg.K_eff_cms_s))
        cfg.K_eff_seng_s = float(s.get("K_eff_seng_s", cfg.K_eff_seng_s))
        cfg.g_A_post2002 = float(s.get("g_A_post2002", cfg.g_A_post2002))
        cfg.g_A_perkeo3 = float(s.get("g_A_perkeo3", cfg.g_A_perkeo3))
        cfg.g_A_pdg = float(s.get("g_A_pdg", cfg.g_A_pdg))
        cfg.V_us = float(s.get("V_us", cfg.V_us))
        cfg.V_ub = float(s.get("V_ub", cfg.V_ub))

    if "monte_carlo" in cp:
        s = cp["monte_carlo"]
        cfg.default_trials = int(s.get("default_trials", cfg.default_trials))
        cfg.rng_seed = int(s.get("rng_seed", cfg.rng_seed))
        cfg.parity_rel_tol = float(s.get("parity_rel_tol", cfg.parity_rel_tol))

    return cfg


def clip_val(x: float, lo: float, hi: float) -> float:
    return lo if x < lo else (hi if x > hi else x)


def geom_kernel_g(y: float, y0: float, r0: float) -> float:
    num = y0 * y0 + r0 * r0
    dy = y - y0
    den = dy * dy + r0 * r0
    return 0.5 * math.log(num / den)


def restore_vertex(x_rec: float, y_rec: float, v: float, cfg: AuditConfig) -> Tuple[float, float, bool]:
    dx = x_rec - cfg.x_0_m
    dy = y_rec - cfg.y_0_m
    r_sc = math.sqrt(dx * dx + dy * dy + cfg.r_0_m * cfg.r_0_m)
    scale = cfg.v_ref_mps / v
    x_raw = x_rec - (cfg.delta_perp_0_m * scale) * (dx / r_sc)
    y_raw = y_rec - (cfg.delta_par_0_m * scale) * (dy / r_sc)
    x_cl = clip_val(x_raw, cfg.x_min_m, cfg.x_max_m)
    y_cl = clip_val(y_raw, cfg.y_min_m, cfg.y_max_m)
    return x_cl, y_cl, (x_cl != x_raw or y_cl != y_raw)


def solve_banach_tof(
    dt_raw: float, y_true: float, eta_sc: float, cfg: AuditConfig
) -> Tuple[float, int, bool]:
    if dt_raw <= cfg.dt_eff_min_s:
        return 0.0, 0, True
    v_curr = clip_val(cfg.L_tof_m / dt_raw, cfg.v_min_mps, cfg.v_max_mps)
    g_val = geom_kernel_g(y_true, cfg.y_0_m, cfg.r_0_m)
    for m in range(1, cfg.banach_max_iter + 1):
        dt_drift = eta_sc * (cfg.v_ref_mps / v_curr) * g_val
        dt_eff = dt_raw - dt_drift
        if dt_eff <= cfg.dt_eff_min_s:
            return 0.0, m, True
        v_next = clip_val(cfg.L_tof_m / dt_eff, cfg.v_min_mps, cfg.v_max_mps)
        if abs(v_next - v_curr) <= cfg.banach_rel_tol * v_next:
            return v_next, m, False
        v_curr = v_next
    return v_curr, cfg.banach_max_iter, False


def flux_envelope(v: float, cfg: AuditConfig) -> float:
    z = (v - cfg.v_peak_mps) / cfg.sigma_v_mps
    return math.exp(-0.5 * z * z) * math.pow(v / cfg.v_peak_mps, cfg.power_exp)


def psi_activation(v: float, vc: float, schedule: str, cfg: AuditConfig) -> float:
    phi_3d = cfg.T_M / cfg.K_3
    sum_s = 0.0
    if schedule == "5mode":
        for k in range(1, 6):
            vk = vc * math.pow(float(k) / cfg.K_3, phi_3d)
            sum_s += 0.5 * (1.0 + math.tanh((v - vk) / (cfg.eta_w * vk)))
        return sum_s
    for n in (1, 2, 3, 5, 13):
        vn = vc * math.pow(float(n) / cfg.K_3, phi_3d)
        sum_s += 0.5 * (1.0 + math.tanh((v - vn) / (cfg.eta_w * vn)))
    return (cfg.T_M / 4.0) * sum_s


def compute_dwell_gains(
    v_min_vec: Sequence[float],
    v_max_vec: Sequence[float],
    vc: float,
    R_T: float,
    schedule: str,
    cfg: AuditConfig,
) -> List[float]:
    n_pan = max(2, cfg.simpson_panels)
    if (n_pan % 2) != 0:
        n_pan += 1

    gains: List[float] = []
    for vmin, vmax in zip(v_min_vec, v_max_vec):
        h = (vmax - vmin) / float(n_pan)
        i_num = 0.0
        i_den = 0.0
        for j in range(n_pan + 1):
            vj = vmin + float(j) * h
            if j == 0 or j == n_pan:
                cj = 1.0
            else:
                cj = 4.0 if (j % 2) == 1 else 2.0
            w_dwell = cj * (flux_envelope(vj, cfg) / vj)
            psi_val = psi_activation(vj, vc, schedule, cfg)
            i_num += w_dwell * (1.0 - R_T * psi_val)
            i_den += w_dwell
        num_int = (h / 3.0) * i_num
        den_int = (h / 3.0) * i_den
        gains.append(1.0 / (num_int / den_int))
    return gains


def build_covariance(
    sig_stat: Sequence[float], sig_edge: Sequence[float], rho_edge: float
) -> List[List[float]]:
    n = len(sig_stat)
    cov = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            corr = 1.0 if i == j else rho_edge
            val = corr * sig_edge[i] * sig_edge[j]
            if i == j:
                val += sig_stat[i] * sig_stat[i]
            cov[i][j] = val
    return cov


def cholesky_lower(A: Sequence[Sequence[float]]) -> List[List[float]]:
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = A[i][j]
            for k in range(j):
                s -= L[i][k] * L[j][k]
            if i == j:
                if s <= 0.0:
                    raise ValueError("Covariance matrix is not positive definite")
                L[i][i] = math.sqrt(s)
            else:
                L[i][j] = s / L[j][j]
    return L


def forward_substitute(L: Sequence[Sequence[float]], b: Sequence[float]) -> List[float]:
    n = len(L)
    x = [0.0] * n
    for i in range(n):
        s = b[i]
        for k in range(i):
            s -= L[i][k] * x[k]
        x[i] = s / L[i][i]
    return x


def dot_vec(a: Sequence[float], b: Sequence[float]) -> float:
    s = 0.0
    for xa, xb in zip(a, b):
        s += xa * xb
    return s


def cholesky_det_from_L(L: Sequence[Sequence[float]]) -> float:
    det_l = 1.0
    for i in range(len(L)):
        det_l *= L[i][i]
    return det_l * det_l


def cholesky_frobenius_residual(
    L: Sequence[Sequence[float]], A: Sequence[Sequence[float]]
) -> float:
    n = len(A)
    sum_sq = 0.0
    for i in range(n):
        for j in range(n):
            prod = 0.0
            k_max = i if i < j else j
            for k in range(k_max + 1):
                prod += L[i][k] * L[j][k]
            diff = prod - A[i][j]
            sum_sq += diff * diff
    return math.sqrt(sum_sq)


def weighted_collinearity_r2(
    L: Sequence[Sequence[float]], y_vec: Sequence[float], u_vec: Sequence[float]
) -> float:
    ones = [1.0] * len(y_vec)
    yw = forward_substitute(L, y_vec)
    uw = forward_substitute(L, u_vec)
    ow = forward_substitute(L, ones)

    oo = dot_vec(ow, ow)
    oy = dot_vec(ow, yw)
    ou = dot_vec(ow, uw)

    y_perp = [yw[i] - (oy / oo) * ow[i] for i in range(len(yw))]
    u_perp = [uw[i] - (ou / oo) * ow[i] for i in range(len(uw))]
    yu = dot_vec(y_perp, u_perp)
    yy = dot_vec(y_perp, y_perp)
    uu = dot_vec(u_perp, u_perp)
    return (yu * yu) / (yy * uu)


def solve_inner_gls(
    yw: Sequence[float], gw: Sequence[float], uw: Sequence[float], sigma_beta: float
) -> Tuple[float, float, float]:
    gg = dot_vec(gw, gw)
    gy = dot_vec(gw, yw)
    if sigma_beta <= 0.0:
        tau_hat = gy / gg
        rss = 0.0
        for i in range(len(yw)):
            r = yw[i] - tau_hat * gw[i]
            rss += r * r
        return rss, tau_hat, 0.0

    gu = dot_vec(gw, uw)
    uu_pen = dot_vec(uw, uw) + 1.0 / (sigma_beta * sigma_beta)
    uy = dot_vec(uw, yw)
    det = gg * uu_pen - gu * gu

    tau_hat = (uu_pen * gy - gu * uy) / det
    beta_hat = (-gu * gy + gg * uy) / det

    rss = 0.0
    for i in range(len(yw)):
        r = yw[i] - tau_hat * gw[i] - beta_hat * uw[i]
        rss += r * r
    pen = (beta_hat / sigma_beta) * (beta_hat / sigma_beta)
    return rss + pen, tau_hat, beta_hat


def fit_varpro_h1(
    L: Sequence[Sequence[float]],
    y_obs: Sequence[float],
    u_1v: Sequence[float],
    v_min_vec: Sequence[float],
    v_max_vec: Sequence[float],
    R_T: float,
    sigma_beta: float,
    schedule: str,
    cfg: AuditConfig,
) -> Tuple[float, float, float, float]:
    yw = forward_substitute(L, y_obs)
    uw = forward_substitute(L, u_1v)

    def eval_profile(vc_trial: float) -> Tuple[float, float, float]:
        g_vec = compute_dwell_gains(v_min_vec, v_max_vec, vc_trial, R_T, schedule, cfg)
        gw = forward_substitute(L, g_vec)
        return solve_inner_gls(yw, gw, uw, sigma_beta)

    n_grid = max(3, cfg.grid_points)
    step = (cfg.vc_max_mps - cfg.vc_min_mps) / float(n_grid - 1)
    vc_grid = [cfg.vc_min_mps + float(g) * step for g in range(n_grid)]
    grid_res = [eval_profile(vc_val) for vc_val in vc_grid]

    best_idx = 0
    for g in range(1, n_grid):
        if grid_res[g][0] < grid_res[best_idx][0]:
            best_idx = g

    x = vc_grid[best_idx]
    fx_res = grid_res[best_idx]
    if best_idx == 0:
        a, b = vc_grid[0], vc_grid[1]
        x = 0.5 * (a + b)
        fx_res = eval_profile(x)
    elif best_idx == n_grid - 1:
        a, b = vc_grid[n_grid - 2], vc_grid[n_grid - 1]
        x = 0.5 * (a + b)
        fx_res = eval_profile(x)
    else:
        a, b = vc_grid[best_idx - 1], vc_grid[best_idx + 1]

    cgold = 0.38196601125010515
    zeps = 1.0e-15

    w = x
    v = x
    fx = fx_res[0]
    fw = fx
    fv = fx
    d = 0.0
    e = 0.0

    for _ in range(cfg.brent_max_iter):
        xm = 0.5 * (a + b)
        tol1 = cfg.brent_rel_tol * abs(x) + zeps
        tol2 = 2.0 * tol1
        if abs(x - xm) <= (tol2 - 0.5 * (b - a)):
            break

        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            etemp = e
            e = d
            if abs(p) >= abs(0.5 * q * etemp) or p <= q * (a - x) or p >= q * (b - x):
                e = (a - x) if x >= xm else (b - x)
                d = cgold * e
            else:
                d = p / q
                u_try = x + d
                if (u_try - a) < tol2 or (b - u_try) < tol2:
                    d = tol1 if xm >= x else -tol1
        else:
            e = (a - x) if x >= xm else (b - x)
            d = cgold * e

        u = (x + d) if abs(d) >= tol1 else (x + (tol1 if d > 0.0 else -tol1))
        fu_res = eval_profile(u)
        fu = fu_res[0]

        if fu <= fx:
            if u >= x:
                a = x
            else:
                b = x
            v, fv = w, fw
            w, fw = x, fx
            x, fx = u, fu
            fx_res = fu_res
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu

    if grid_res[best_idx][0] < fx_res[0]:
        best_g = grid_res[best_idx]
        return best_g[0], best_g[1], best_g[2], vc_grid[best_idx]
    return fx_res[0], fx_res[1], fx_res[2], x


def _sha256_u64_be(msg: str) -> int:
    digest = hashlib.sha256(msg.encode("utf-8")).digest()
    return int.from_bytes(digest[:8], byteorder="big", signed=False)


def compute_sha256_blinding(
    tau_asimov: Sequence[float], cfg: AuditConfig
) -> Tuple[float, List[float], List[float]]:
    u0 = _sha256_u64_be(cfg.salt_passphrase + ":GLOBAL")
    u0_unit = float(u0) / UINT64_MAX_F
    delta_glob = -cfg.global_half_span_s + 2.0 * cfg.global_half_span_s * u0_unit

    n_c = len(tau_asimov)
    z_raw = [0.0] * n_c
    z_mean = 0.0
    for k in range(n_c):
        cohort_idx = k + 1
        prefix = f"{cfg.salt_passphrase}:COHORT:{cohort_idx}"
        ua = _sha256_u64_be(prefix + ":A")
        ub = _sha256_u64_be(prefix + ":B")
        u1 = (float(ua) + 0.5) / TWO_POW_64_F
        u2 = (float(ub) + 0.5) / TWO_POW_64_F
        rad = math.sqrt(-2.0 * math.log(u1))
        z_raw[k] = rad * math.cos(2.0 * PI_VAL * u2)
        z_mean += z_raw[k]
    z_mean /= float(n_c)

    sum_sq = 0.0
    for k in range(n_c):
        z_raw[k] -= z_mean
        sum_sq += z_raw[k] * z_raw[k]
    pop_rms = math.sqrt(sum_sq / float(n_c))

    mask = [cfg.cohort_mask_rms_s * (z_raw[k] / pop_rms) for k in range(n_c)]
    blinded = [tau_asimov[k] + delta_glob + mask[k] for k in range(n_c)]
    return delta_glob, mask, blinded


def evaluate_golden_27(cfg: AuditConfig) -> Dict[str, object]:
    gamma_T = (cfg.T_A - cfg.T_M) / (cfg.T_A + cfg.T_M)
    R_T = gamma_T * gamma_T
    tau_inf_s = cfg.tau_0_s / (1.0 - cfg.T_M * R_T)

    G_max = geom_kernel_g(cfg.y_0_m, cfg.y_0_m, cfg.r_0_m)
    nom_g_prime = (cfg.eta_sc_nominal_s * cfg.v_ref_mps * G_max) / cfg.L_tof_m
    guard_kappa = (cfg.eta_sc_guard_s * cfg.v_ref_mps * cfg.G_guard_bound) / cfg.L_tof_m

    x_t0, y_t0, _ = restore_vertex(cfg.x_0_m, cfg.y_0_m, cfg.v_ref_mps, cfg)
    dx_center = x_t0 - cfg.x_0_m
    dy_center = y_t0 - cfg.y_0_m

    gains_A = compute_dwell_gains(cfg.v_min_A, cfg.v_max_A, cfg.vc_benchmark_mps, R_T, "5mode", cfg)
    tau_A = [cfg.tau_0_s * g for g in gains_A]

    delta_glob, mask_A, blind_A = compute_sha256_blinding(tau_A, cfg)

    stat_div = math.sqrt(cfg.regime_B_lum_scale)
    v_min_B = [cfg.b0_v_min] + list(cfg.v_min_A)
    v_max_B = [cfg.b0_v_max] + list(cfg.v_max_A)
    v_cent_B = [cfg.b0_v_cent] + list(cfg.v_cent_A)
    sig_stat_B = [cfg.b0_sigma_stat] + [s / stat_div for s in cfg.sigma_stat_A]
    sig_edge_B = [cfg.b0_sigma_edge] + [s / cfg.regime_B_edge_divisor for s in cfg.sigma_edge_A]

    gains_B = compute_dwell_gains(v_min_B, v_max_B, cfg.vc_benchmark_mps, R_T, "5mode", cfg)
    tau_B = [cfg.tau_0_s * g for g in gains_B]

    Sigma_A = build_covariance(cfg.sigma_stat_A, cfg.sigma_edge_A, cfg.rho_edge)
    L_A = cholesky_lower(Sigma_A)
    det_sig_A = cholesky_det_from_L(L_A)
    frob_err_A = cholesky_frobenius_residual(L_A, Sigma_A)

    Sigma_B = build_covariance(sig_stat_B, sig_edge_B, cfg.rho_edge)
    L_B = cholesky_lower(Sigma_B)

    u_A = [(cfg.v_ref_mps / v) - 1.0 for v in cfg.v_cent_A]
    u_B = [(cfg.v_ref_mps / v) - 1.0 for v in v_cent_B]

    r2_A = weighted_collinearity_r2(L_A, tau_A, u_A)
    r2_B = weighted_collinearity_r2(L_B, tau_B, u_B)

    yw_A = forward_substitute(L_A, tau_A)
    ow_A = forward_substitute(L_A, [1.0] * len(tau_A))
    uw_A = forward_substitute(L_A, u_A)
    h0_chi2_m, h0_tau0_m, h0_beta_m = solve_inner_gls(yw_A, ow_A, uw_A, cfg.sigma_beta_matched_s)

    h1_chi2_A, h1_tau0_A, _, h1_vc_A = fit_varpro_h1(
        L_A, tau_A, u_A, cfg.v_min_A, cfg.v_max_A, R_T, cfg.sigma_beta_matched_s, "5mode", cfg
    )

    yw_B = forward_substitute(L_B, tau_B)
    ow_B = forward_substitute(L_B, [1.0] * len(tau_B))
    uw_B = forward_substitute(L_B, u_B)

    sweep_A: List[float] = []
    sweep_B: List[float] = []
    for sb in cfg.sigma_beta_sweep_s:
        c0_a, _, _ = solve_inner_gls(yw_A, ow_A, uw_A, sb)
        c1_a, _, _, _ = fit_varpro_h1(L_A, tau_A, u_A, cfg.v_min_A, cfg.v_max_A, R_T, sb, "5mode", cfg)
        sweep_A.append(c0_a - c1_a)

        c0_b, _, _ = solve_inner_gls(yw_B, ow_B, uw_B, sb)
        c1_b, _, _, _ = fit_varpro_h1(L_B, tau_B, u_B, v_min_B, v_max_B, R_T, sb, "5mode", cfg)
        sweep_B.append(c0_b - c1_b)

    fp_chi2_A, _, _, fp_vc_A = fit_varpro_h1(
        L_A, tau_A, u_A, cfg.v_min_A, cfg.v_max_A, R_T, cfg.sigma_beta_matched_s, "fibprime_s0", cfg
    )

    vud2 = cfg.K_eff_cms_s / (cfg.tau_0_s * (1.0 + 3.0 * cfg.g_A_post2002 * cfg.g_A_post2002))
    v_ud_rest = math.sqrt(vud2)
    ckm_res = vud2 + cfg.V_us * cfg.V_us + cfg.V_ub * cfg.V_ub - 1.0

    # NumPy array cross-check assertion on Cholesky factorization
    np_L = np.linalg.cholesky(np.asarray(Sigma_A, dtype=np.float64))
    assert float(np.max(np.abs(np_L - np.asarray(L_A, dtype=np.float64)))) < 1.0e-14

    return {
        "01_gamma_T": gamma_T,
        "02_R_T": R_T,
        "03_tau_inf_s": tau_inf_s,
        "04_G_max": G_max,
        "05_nominal_g_prime_max": nom_g_prime,
        "06_guard_kappa_max": guard_kappa,
        "07_vertex_centerline_dx_m": dx_center,
        "08_vertex_centerline_dy_m": dy_center,
        "09_cohort_dwell_gains_A": gains_A,
        "10_cohort_asimov_tau_A": tau_A,
        "11_sha256_delta_glob_s": delta_glob,
        "12_sha256_cohort_mask_A_s": mask_A,
        "13_sha256_blinded_tau_A_s": blind_A,
        "14_cholesky_det_sigma_A": det_sig_A,
        "15_cholesky_frobenius_err_A": frob_err_A,
        "16_collinearity_r2_regime_A": r2_A,
        "17_collinearity_r2_regime_B": r2_B,
        "18_null_fit_matched_A_tau0_s": h0_tau0_m,
        "19_null_fit_matched_A_beta_sc_s": h0_beta_m,
        "20_varpro_h1_A_tau0_s": h1_tau0_A,
        "21_varpro_h1_A_vc_mps": h1_vc_A,
        "22_varpro_h1_A_chi2": h1_chi2_A,
        "23_asimov_dchi2_sweep_A": sweep_A,
        "24_asimov_dchi2_sweep_B": sweep_B,
        "25_fibprime_s0_A_dchi2_and_vc": [h0_chi2_m - fp_chi2_A, fp_vc_A],
        "26_ckm_V_ud_rest": v_ud_rest,
        "27_ckm_unitarity_residual_rest": ckm_res,
    }


def _pair_rel_err(calc_val: float, ref_val: float) -> float:
    if calc_val == ref_val:
        return 0.0
    diff = abs(calc_val - ref_val)
    scale = 1.0 if abs(ref_val) < 1.0e-12 else abs(ref_val)
    return diff / scale


def verify_against_golden(
    entries: Dict[str, object], golden_path: str, tol: float
) -> bool:
    with open(golden_path, "r", encoding="utf-8") as f:
        payload = json.load(f)
    ref_entries = payload["entries"]

    print("==========================================================================")
    print(" PYTHON/NUMPY GOLDEN FIXTURE PARITY AUDIT (27 DETERMINISTIC ENTRIES, v3.0.0)")
    print("==========================================================================")

    max_rel = 0.0
    all_ok = True

    for key, val in entries.items():
        if key not in ref_entries:
            print(f"  [FAIL] Missing key in golden fixture: {key}")
            all_ok = False
            continue
        ref_val = ref_entries[key]
        if isinstance(val, list):
            arr_c = [float(x) for x in val]
            arr_r = [float(x) for x in ref_val]
            if len(arr_c) != len(arr_r):
                print(f"  [FAIL] Vector length mismatch on {key}")
                all_ok = False
                continue
            err = max(_pair_rel_err(c, r) for c, r in zip(arr_c, arr_r))
        else:
            err = _pair_rel_err(float(val), float(ref_val))

        max_rel = max(max_rel, err)
        ok = err <= tol
        if not ok:
            all_ok = False
        status = "PASS" if ok else "FAIL"
        print(f"  [{status}] {key:<34s} rel_err = {err:.3e}")

    print("--------------------------------------------------------------------------")
    verdict = "ALL 27 ENTRIES PASSED" if all_ok else "PARITY FAILURE"
    print(f"  max_rel_err = {max_rel:.3e} (threshold = {tol:.3e}) -> {verdict}")
    print("==========================================================================")
    return all_ok




class MT19937_64:
    """Exact ISO C++17 std::mt19937_64 bit-level replica for cross-language MC parity."""

    def __init__(self, seed: int = 5489) -> None:
        self.mt = [0] * 312
        self.index = 312
        self.mt[0] = seed & 0xFFFFFFFFFFFFFFFF
        for i in range(1, 312):
            prev = self.mt[i - 1]
            self.mt[i] = (6364136223846793005 * (prev ^ (prev >> 62)) + i) & 0xFFFFFFFFFFFFFFFF

    def __call__(self) -> int:
        if self.index >= 312:
            self._twist()
        x = self.mt[self.index]
        self.index += 1
        x ^= (x >> 29) & 0x5555555555555555
        x ^= (x << 17) & 0x71D67FFFEDA60000
        x ^= (x << 37) & 0xFFF7EEE000000000
        x ^= (x >> 43)
        return x & 0xFFFFFFFFFFFFFFFF

    def _twist(self) -> None:
        mag01 = (0, 0xB5026F5AA96619E9)
        for i in range(312):
            x = (self.mt[i] & 0xFFFFFFFF80000000) | (self.mt[(i + 1) % 312] & 0x7FFFFFFF)
            self.mt[i] = self.mt[(i + 156) % 312] ^ (x >> 1) ^ mag01[x & 1]
        self.index = 0


class PortablePolarNormal01:
    """Bit-identical Polar Box-Muller N(0, 1) matching bl05_velocity_audit.cpp."""

    def __init__(self) -> None:
        self.has_saved = False
        self.saved = 0.0

    def __call__(self, rng: MT19937_64) -> float:
        if self.has_saved:
            self.has_saved = False
            return self.saved
        while True:
            x = 2.0 * (float(rng()) / TWO_POW_64_F) - 1.0
            y = 2.0 * (float(rng()) / TWO_POW_64_F) - 1.0
            r2 = x * x + y * y
            if 0.0 < r2 <= 1.0:
                break
        mult = math.sqrt(-2.0 * math.log(r2) / r2)
        self.saved = x * mult
        self.has_saved = True
        return y * mult


def run_non_nested_mc_py(n_trials: int, cfg: AuditConfig) -> None:
    gamma_T = (cfg.T_A - cfg.T_M) / (cfg.T_A + cfg.T_M)
    R_T = gamma_T * gamma_T
    n_dense = 513
    vc_dense = np.linspace(cfg.vc_min_mps, cfg.vc_max_mps, n_dense, dtype=np.float64)

    def run_regime(
        label: str,
        vmin: Sequence[float],
        vmax: Sequence[float],
        vcent: Sequence[float],
        sstat: Sequence[float],
        sedge: Sequence[float],
        sigma_beta_gen: float,
        sb_infer_list: Sequence[float],
    ) -> None:
        nc = len(vmin)
        Sigma = build_covariance(sstat, sedge, cfg.rho_edge)
        L = cholesky_lower(Sigma)
        u = [(cfg.v_ref_mps / v) - 1.0 for v in vcent]
        ow = np.asarray(forward_substitute(L, [1.0] * nc), dtype=np.float64)
        uw = np.asarray(forward_substitute(L, u), dtype=np.float64)

        g_true = compute_dwell_gains(vmin, vmax, cfg.vc_benchmark_mps, R_T, "5mode", cfg)
        gw_true = np.asarray(forward_substitute(L, g_true), dtype=np.float64)

        gw_grid = np.zeros((n_dense, nc), dtype=np.float64)
        for g_idx, vc_val in enumerate(vc_dense):
            gv = compute_dwell_gains(vmin, vmax, float(vc_val), R_T, "5mode", cfg)
            gw_grid[g_idx, :] = forward_substitute(L, gv)

        gg_grid = np.sum(gw_grid * gw_grid, axis=1)
        gu_grid = gw_grid @ uw

        rng = MT19937_64(cfg.rng_seed)
        norm01 = PortablePolarNormal01()

        yw_h0 = np.zeros((n_trials, nc), dtype=np.float64)
        yw_h1 = np.zeros((n_trials, nc), dtype=np.float64)
        for r in range(n_trials):
            b_draw = sigma_beta_gen * norm01(rng)
            for i in range(nc):
                z0 = norm01(rng)
                z1 = norm01(rng)
                yw_h0[r, i] = cfg.tau_0_s * ow[i] + b_draw * uw[i] + z0
                yw_h1[r, i] = cfg.tau_0_s * gw_true[i] + b_draw * uw[i] + z1

        oo = float(np.dot(ow, ow))
        ou = float(np.dot(ow, uw))
        uu = float(np.dot(uw, uw))

        for sb in sb_infer_list:
            def eval_dc(yw_mat: np.ndarray) -> np.ndarray:
                yy = np.sum(yw_mat * yw_mat, axis=1)
                oy = yw_mat @ ow
                gy = yw_mat @ gw_grid.T
                if sb <= 0.0:
                    c0 = yy - (oy * oy) / oo
                    c1 = np.min(yy[:, None] - (gy * gy) / gg_grid[None, :], axis=1)
                    return c0 - c1
                uy = yw_mat @ uw
                uup = uu + 1.0 / (sb * sb)
                det0 = oo * uup - ou * ou
                c0 = yy - (uup * oy * oy - 2.0 * ou * oy * uy + oo * uy * uy) / det0
                det1 = gg_grid * uup - gu_grid * gu_grid
                quad1 = (
                    uup * (gy * gy)
                    - 2.0 * gu_grid[None, :] * gy * uy[:, None]
                    + gg_grid[None, :] * (uy[:, None] ** 2)
                ) / det1[None, :]
                c1 = np.min(yy[:, None] - quad1, axis=1)
                return c0 - c1

            dc0 = eval_dc(yw_h0)
            dc1 = eval_dc(yw_h1)
            fpr = 100.0 * float(np.mean(dc0 >= 6.63))
            dc0_sorted = np.sort(dc0)
            c95 = float(dc0_sorted[int(0.95 * n_trials)])
            c99 = float(dc0_sorted[int(0.99 * n_trials)])
            p95 = 100.0 * float(np.mean(dc1 >= c95))
            p99 = 100.0 * float(np.mean(dc1 >= c99))
            print(
                f"  {label} (gen={sigma_beta_gen:.2f} s, fit={sb:.2f} s)"
                f" | FPR@6.63={fpr:.1f}% | crit95={c95:.2f} | crit99={c99:.2f}"
                f" | P95={p95:.1f}% | P99={p99:.1f}%"
            )

    print(f"\n[MONTE CARLO] PYTHON 2-WAY NON-NESTED NULL CALIBRATION (N_MC = {n_trials}, rng_seed = {cfg.rng_seed})")
    run_regime(
        "Regime (A)", cfg.v_min_A, cfg.v_max_A, cfg.v_cent_A,
        cfg.sigma_stat_A, cfg.sigma_edge_A,
        cfg.sigma_beta_matched_s, [0.0, cfg.sigma_beta_matched_s],
    )
    stat_div = math.sqrt(cfg.regime_B_lum_scale)
    v_min_B = [cfg.b0_v_min] + list(cfg.v_min_A)
    v_max_B = [cfg.b0_v_max] + list(cfg.v_max_A)
    v_cent_B = [cfg.b0_v_cent] + list(cfg.v_cent_A)
    sig_stat_B = [cfg.b0_sigma_stat] + [s / stat_div for s in cfg.sigma_stat_A]
    sig_edge_B = [cfg.b0_sigma_edge] + [s / cfg.regime_B_edge_divisor for s in cfg.sigma_edge_A]
    run_regime(
        "Regime (B)", v_min_B, v_max_B, v_cent_B,
        sig_stat_B, sig_edge_B,
        cfg.sigma_beta_matched_s, [0.0, cfg.sigma_beta_matched_s],
    )
    run_regime(
        "Regime (B)", v_min_B, v_max_B, v_cent_B,
        sig_stat_B, sig_edge_B,
        0.25, [0.25],
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="J-PARC MLF BL05 Velocity-Stratified & Space-Charge Golden Parity Verifier (v3.0.0)"
    )
    parser.add_argument("--config", type=str, default="", help="Path to bl05_audit_config.ini")
    parser.add_argument("--verify-golden", type=str, default="", help="Path to golden_bl05_fixture.json")
    parser.add_argument("--write-golden", type=str, default="", help="Optional output path to write golden JSON")
    parser.add_argument("--run-mc", nargs="?", const=10000, type=int, default=0, help="Run N_MC non-nested calibration")
    args = parser.parse_args()

    cfg_path = args.config
    if not cfg_path:
        if os.path.isfile("bl05_audit_config.ini"):
            cfg_path = "bl05_audit_config.ini"
        elif os.path.isfile("bl05_audit_config.ini.txt"):
            cfg_path = "bl05_audit_config.ini.txt"
    cfg = load_ini_config(cfg_path) if cfg_path else AuditConfig()

    entries = evaluate_golden_27(cfg)

    # Single-event Banach ToF closure self-test
    v_test = 620.0
    g_max = float(entries["04_G_max"])  # type: ignore[arg-type]
    dt_raw = (cfg.L_tof_m / v_test) + cfg.eta_sc_nominal_s * (cfg.v_ref_mps / v_test) * g_max
    v_rec, _, rejected = solve_banach_tof(dt_raw, cfg.y_0_m, cfg.eta_sc_nominal_s, cfg)
    if rejected or abs(v_rec - v_test) > 1.0e-12:
        print("[ERROR] Banach ToF single-event closure self-test failed!", file=sys.stderr)
        return 2

    if args.write_golden:
        out_obj = {
            "schema_version": "3.0.0",
            "entry_count": 27,
            "entries": entries,
        }
        with open(args.write_golden, "w", encoding="utf-8", newline="\n") as jf:
            json.dump(out_obj, jf, indent=2)
            jf.write("\n")
        print(f"[OK] Wrote 27-entry golden fixture to {args.write_golden}")

    verify_target = args.verify_golden
    if not verify_target and not args.write_golden and os.path.isfile("golden_bl05_fixture.json"):
        verify_target = "golden_bl05_fixture.json"

    if verify_target:
        ok = verify_against_golden(entries, verify_target, cfg.parity_rel_tol)
        if not ok:
            return 1
        if args.run_mc and args.run_mc > 0:
            run_non_nested_mc_py(args.run_mc, cfg)
        return 0

    if args.run_mc and args.run_mc > 0:
        run_non_nested_mc_py(args.run_mc, cfg)
        return 0

    print(json.dumps({"schema_version": "3.0.0", "entry_count": 27, "entries": entries}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
