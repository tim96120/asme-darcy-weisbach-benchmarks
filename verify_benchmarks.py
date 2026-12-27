#!/usr/bin/env python3
"""Zero-dependency verifier for the ASME & Darcy-Weisbach hydraulic benchmark dataset."""

import csv
import math
from pathlib import Path

GPM_TO_M3S = 6.30901964e-5
MPS_TO_FPS = 3.2808399
FT_100_TO_M = 30.48
PA_TO_PSI = 0.0001450377
KW_TO_BHP = 1.341022
PUMP_EFFICIENCY = 0.75


def verify_dataset(csv_path: Path) -> None:
    with csv_path.open(mode="r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))

    if not rows:
        raise ValueError("benchmarks.csv contains no benchmark rows.")

    for row in rows:
        case_id = row["case_id"]
        gpm = int(row["flow_gpm"])
        id_mm = float(row["id_mm"])
        eps_mm = float(row["roughness_mm"])
        rho = float(row["density_kg_m3"])
        nu_cst = float(row["viscosity_cst"])

        q_m3s = gpm * GPM_TO_M3S
        d_m = id_mm / 1000.0
        area_m2 = math.pi * ((d_m / 2.0) ** 2)
        v_mps = q_m3s / area_m2
        v_fps = v_mps * MPS_TO_FPS
        re = (v_mps * d_m) / (nu_cst * 1.0e-6)

        if re < 2300.0:
            regime = "Laminar"
            darcy_f = 64.0 / re
        else:
            regime = "Transitional" if re < 4000.0 else "Turbulent"
            rel_roughness = eps_mm / id_mm
            darcy_f = 0.25 / (math.log10((rel_roughness / 3.7) + (5.74 / (re ** 0.9))) ** 2)

        dp_100m_pa = darcy_f * (100.0 / d_m) * (0.5 * rho * (v_mps ** 2))
        bar_100m = dp_100m_pa / 100000.0
        dp_100ft_pa = dp_100m_pa * (FT_100_TO_M / 100.0)
        psi_100ft = dp_100ft_pa * PA_TO_PSI
        pump_kw = ((q_m3s * dp_100ft_pa) / PUMP_EFFICIENCY) / 1000.0
        pump_bhp = pump_kw * KW_TO_BHP

        assert regime == row["regime"], f"{case_id}: regime mismatch ({regime} != {row['regime']})"
        assert abs(v_fps - float(row["velocity_fps"])) <= 0.01, f"{case_id}: velocity mismatch"
        assert abs(round(re) - int(row["reynolds"])) <= 1, f"{case_id}: Reynolds mismatch"
        assert abs(darcy_f - float(row["darcy_f"])) <= 0.0001, f"{case_id}: Darcy f mismatch"
        assert abs(psi_100ft - float(row["psi_100ft"])) <= 0.01, f"{case_id}: PSI/100ft mismatch"
        assert abs(bar_100m - float(row["bar_100m"])) <= 0.001, f"{case_id}: bar/100m mismatch"
        assert abs(pump_bhp - float(row["pump_bhp_100ft"])) <= 0.01, f"{case_id}: BHP mismatch"

        label = f"{row['fluid_label']} ({row['pipe_schedule']})"
        print(
            f"[PASS] {case_id} | {label:58s} | {gpm:3d} GPM | "
            f"Re = {re:7.0f} ({regime:9s}) | f = {darcy_f:.4f} | dP = {psi_100ft:4.2f} PSI/100ft"
        )

    print(f"\nVerified all {len(rows)} hydraulic benchmark cases cleanly.")


if __name__ == "__main__":
    verify_dataset(Path(__file__).resolve().parent / "benchmarks.csv")
