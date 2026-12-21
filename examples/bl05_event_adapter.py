#!/usr/bin/env python3
"""
examples/bl05_event_adapter.py
==============================
Event-level CSV/TSV ingestion adapter for J-PARC MLF BL05 gas-TPC data.
Directly invokes the v3.0.0 Banach fixed-point ToF velocity inverter and
core-regularized odd-symmetric vertex restorer from verify_bl05_v3_golden.py
with zero CERN ROOT dependency and zero duplicated math.

Expected input columns (CSV or TSV with header):
    t_rec_s, t_0_s, x_rec_m, y_rec_m, is_beta

Usage:
    # Run built-in synthetic 5-event smoke test + ion-clearing diagnostic:
    python3 examples/bl05_event_adapter.py --demo

    # Process an external event-level CSV/TSV dump:
    python3 examples/bl05_event_adapter.py \
        --config bl05_audit_config.ini \
        --input bl05_events.csv \
        --output bl05_events_restored.csv
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional

# Resolve repository root so verify_bl05_v3_golden can be imported cleanly
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from verify_bl05_v3_golden import (  # noqa: E402
    AuditConfig,
    geom_kernel_g,
    load_ini_config,
    restore_vertex,
    solve_banach_tof,
)


def compute_ion_clearing_diagnostic(
    drift_gap_m: float,
    e_field_v_per_m: float,
    ion_mobility_m2_vs: float,
    rep_rate_hz: float,
) -> Dict[str, float]:
    """
    Parameterizable multi-bunch positive-ion clearing diagnostic.
    Computes t_clear = H / (mu_+ * |E_0|) vs. pulse period T_rep = 1 / f_rep.
    """
    t_clear_s = drift_gap_m / (ion_mobility_m2_vs * e_field_v_per_m)
    t_rep_s = 1.0 / rep_rate_hz
    return {
        "t_clear_ms": t_clear_s * 1.0e3,
        "t_rep_ms": t_rep_s * 1.0e3,
        "clearing_ratio": t_clear_s / t_rep_s,
    }


def process_event_row(
    t_rec_s: float,
    t_0_s: float,
    x_rec_m: float,
    y_rec_m: float,
    is_beta: int,
    cfg: AuditConfig,
) -> Dict[str, object]:
    """
    Runs coupled Banach ToF velocity inversion and odd-symmetric vertex
    restoration on a single TPC event, tagging floor rejections and fiducial
    boundary clips explicitly.
    """
    dt_raw = t_rec_s - t_0_s

    # Initial ToF pass using reconstructed vertical coordinate
    v_init, n_iter_init, rejected = solve_banach_tof(
        dt_raw, y_rec_m, cfg.eta_sc_nominal_s, cfg
    )
    if rejected:
        return {
            "is_beta": is_beta,
            "dt_raw_s": dt_raw,
            "v_true_mps": 0.0,
            "x_true_m": x_rec_m,
            "y_true_m": y_rec_m,
            "banach_iters": n_iter_init,
            "rejected_floor": 1,
            "boundary_clipped": 0,
        }

    # Core-regularized odd-symmetric vertex restoration
    x_true, y_true, clipped = restore_vertex(x_rec_m, y_rec_m, v_init, cfg)

    # Final ToF pass evaluated at restored y_true
    v_true, n_iter_final, rejected_final = solve_banach_tof(
        dt_raw, y_true, cfg.eta_sc_nominal_s, cfg
    )
    return {
        "is_beta": is_beta,
        "dt_raw_s": dt_raw,
        "v_true_mps": 0.0 if rejected_final else v_true,
        "x_true_m": x_true,
        "y_true_m": y_true,
        "banach_iters": n_iter_final,
        "rejected_floor": 1 if rejected_final else 0,
        "boundary_clipped": 1 if clipped else 0,
    }


def run_demo(cfg: AuditConfig) -> None:
    """Executes a 5-event synthetic self-test covering interior, clipped, and prompt events."""
    g_max = geom_kernel_g(cfg.y_0_m, cfg.y_0_m, cfg.r_0_m)
    synthetic_events = [
        # Interior beam-axis event at 450 m/s
        (cfg.L_tof_m / 450.0 + cfg.eta_sc_nominal_s * (cfg.v_ref_mps / 450.0) * g_max, 0.0, 0.000, cfg.y_0_m, 1),
        # Off-axis interior event at 950 m/s
        (cfg.L_tof_m / 950.0, 0.0, 0.025, 0.060, 1),
        # High-velocity 3He monitor event at 1550 m/s
        (cfg.L_tof_m / 1550.0, 0.0, -0.015, 0.110, 0),
        # Near-boundary event triggering explicit fiducial clip tag
        (cfg.L_tof_m / 620.0, 0.0, 0.155, 0.085, 1),
        # Prompt gamma-flash event triggering positive effective flight-time floor rejection
        (5.0e-7, 0.0, 0.000, cfg.y_0_m, 0),
    ]

    print("==========================================================================")
    print(" BL05 EVENT-LEVEL SPACE-CHARGE ADAPTER (v3.0.0 DEMO SELF-TEST)")
    print("==========================================================================")
    for idx, (t_rec, t_0, x_rec, y_rec, is_beta) in enumerate(synthetic_events, start=1):
        res = process_event_row(t_rec, t_0, x_rec, y_rec, is_beta, cfg)
        print(
            f"  Event {idx}: is_beta={res['is_beta']} | v_true={res['v_true_mps']:8.3f} m/s"
            f" | (x,y)=({res['x_true_m']:+.4f}, {res['y_true_m']:.4f}) m"
            f" | iters={res['banach_iters']} | rej={res['rejected_floor']} | clip={res['boundary_clipped']}"
        )
    print("==========================================================================")


def process_file(input_path: str, output_path: str, cfg: AuditConfig) -> None:
    delimiter = "\t" if input_path.lower().endswith(".tsv") else ","
    rows_out: List[Dict[str, object]] = []
    n_rejected = 0
    n_clipped = 0

    with open(input_path, "r", encoding="utf-8", newline="") as fin:
        reader = csv.DictReader(fin, delimiter=delimiter)
        for row in reader:
            res = process_event_row(
                t_rec_s=float(row["t_rec_s"]),
                t_0_s=float(row["t_0_s"]),
                x_rec_m=float(row["x_rec_m"]),
                y_rec_m=float(row["y_rec_m"]),
                is_beta=int(row["is_beta"]),
                cfg=cfg,
            )
            n_rejected += int(res["rejected_floor"])
            n_clipped += int(res["boundary_clipped"])
            rows_out.append(res)

    fieldnames = [
        "is_beta",
        "dt_raw_s",
        "v_true_mps",
        "x_true_m",
        "y_true_m",
        "banach_iters",
        "rejected_floor",
        "boundary_clipped",
    ]
    with open(output_path, "w", encoding="utf-8", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows_out)

    print(
        f"[OK] Processed {len(rows_out)} events -> {output_path} "
        f"(rejected_floor={n_rejected}, boundary_clipped={n_clipped})"
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Event-level CSV/TSV adapter for J-PARC MLF BL05 space-charge inversion (v3.0.0)"
    )
    parser.add_argument("--config", type=str, default=str(REPO_ROOT / "bl05_audit_config.ini"))
    parser.add_argument("--input", type=str, default="", help="Input CSV/TSV event table")
    parser.add_argument("--output", type=str, default="", help="Output restored CSV event table")
    parser.add_argument("--demo", action="store_true", help="Run 5-event synthetic self-test")
    parser.add_argument("--drift-gap-m", type=float, default=0.300, help="TPC drift gap H [m]")
    parser.add_argument("--e-field-vpm", type=float, default=3.0e4, help="Drift field |E_0| [V/m]")
    parser.add_argument("--ion-mobility", type=float, default=2.4e-4, help="Ion mobility mu_+ [m^2/(V*s)]")
    parser.add_argument("--rep-rate-hz", type=float, default=25.0, help="Beam pulse frequency [Hz]")
    args = parser.parse_args()

    cfg = load_ini_config(args.config) if os.path.isfile(args.config) else AuditConfig()

    diag = compute_ion_clearing_diagnostic(
        drift_gap_m=args.drift_gap_m,
        e_field_v_per_m=args.e_field_vpm,
        ion_mobility_m2_vs=args.ion_mobility,
        rep_rate_hz=args.rep_rate_hz,
    )
    print(
        f"[DIAGNOSTIC] Ion clearing t_clear = {diag['t_clear_ms']:.2f} ms vs. "
        f"T_rep = {diag['t_rep_ms']:.2f} ms (ratio = {diag['clearing_ratio']:.3f})"
    )

    if args.demo or not args.input:
        run_demo(cfg)
        return 0

    out_path = args.output or (os.path.splitext(args.input)[0] + "_restored.csv")
    process_file(args.input, out_path, cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())