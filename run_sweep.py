"""Reproducible local-wall-thermal parameter sweep.

This tool sweeps imposed local heat flux, slab thickness and the effective
backside heat-transfer multiplier. It does not validate the heat-load inputs
or predict real-component lifetime.
"""
from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

from config import default_config, OUTPUT_DIR
from materials import BY_SHORT_NAME
from simulation import run_material


def csv_write(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def parse_float_list(raw: str) -> list[float]:
    try:
        values = [float(part.strip()) for part in raw.split(",") if part.strip()]
    except ValueError as exc:
        raise argparse.ArgumentTypeError("Enter comma-separated numeric values") from exc
    if not values:
        raise argparse.ArgumentTypeError("At least one value is required")
    return values


def main() -> None:
    parser = argparse.ArgumentParser(description="Run a controlled local-wall heat-load/thickness/cooling sweep")
    parser.add_argument("--heat-fluxes", type=parse_float_list, default=[2.0, 4.7],
                        help="comma-separated local panel heat fluxes in MW/m2 (default: 2.0,4.7)")
    parser.add_argument("--thicknesses-mm", type=parse_float_list, default=[3.0, 6.0, 9.0],
                        help="comma-separated homogeneous slab thicknesses in mm")
    parser.add_argument("--cooling-percent", type=parse_float_list, default=[40.0, 60.0, 80.0],
                        help="comma-separated multipliers on nominal backside h, percent")
    parser.add_argument("--materials", default="W",
                        help="comma-separated material IDs: W,W-ZrC,W-Y2O3 (default W)")
    parser.add_argument("--replicates", type=int, default=1,
                        help="independent random seeds per scenario (default 1)")
    parser.add_argument("--seed", type=int, default=None, help="base random seed")
    parser.add_argument("--wall-steps", type=int, default=None,
                        help="thermal time steps in each 400 s phase (default project setting)")
    parser.add_argument("--transient-rate", type=float, default=None,
                        help="optional sourced transient event rate per second")
    parser.add_argument("--notes", default="Controlled local-wall parameter sweep")
    parser.add_argument("--save-histories", action="store_true",
                        help="also save a full thermal history CSV for every run (large output)")
    args = parser.parse_args()

    if args.replicates < 1:
        parser.error("--replicates must be >= 1")
    if any(q < 0 for q in args.heat_fluxes):
        parser.error("heat flux values must be nonnegative")
    if any(t < 0.5 or t > 50 for t in args.thicknesses_mm):
        parser.error("thickness values must be between 0.5 and 50 mm")
    if any(c < 0 or c > 100 for c in args.cooling_percent):
        parser.error("cooling-percent values must be between 0 and 100")
    if args.wall_steps is not None and args.wall_steps < 100:
        parser.error("wall-steps must be >= 100")
    if args.transient_rate is not None and args.transient_rate < 0:
        parser.error("transient-rate must be nonnegative")

    material_ids = [item.strip() for item in args.materials.split(",") if item.strip()]
    unknown = sorted(set(material_ids) - set(BY_SHORT_NAME))
    if unknown:
        parser.error(f"unknown material IDs: {', '.join(unknown)}")
    materials = [BY_SHORT_NAME[item] for item in material_ids]

    base = default_config()
    if args.seed is not None:
        base.random_seed = args.seed
    if args.wall_steps is not None:
        base.wall_time_steps = args.wall_steps
    if args.transient_rate is not None:
        base.transient_rate_per_s = args.transient_rate
    base.experiment_notes = args.notes
    base.validate()

    if args.replicates > 1 and base.transient_rate_per_s == 0 and base.disruption_rate_per_s == 0:
        print("WARNING: event rates are zero. Multiple seeds will repeat the deterministic wall thermal result; "
              "extra replicates do not add information for this scenario.")
    if len(materials) > 1:
        print("NOTE: candidate-specific material property data are incomplete. W, W-ZrC and W-Y2O3 currently "
              "share the same W-like thermal properties, so equal thermal results are expected.")

    timestamp = datetime.now(timezone.utc)
    sweep_id = timestamp.strftime("SWEEP-%Y%m%dT%H%M%SZ")
    out = OUTPUT_DIR / "sweeps" / sweep_id
    out.mkdir(parents=True, exist_ok=False)
    rows = []
    scenario_number = 0

    total = len(args.heat_fluxes)*len(args.thicknesses_mm)*len(args.cooling_percent)*args.replicates*len(materials)
    print(f"Running {total} model evaluations. Output: {out}")

    for q in args.heat_fluxes:
        for thickness in args.thicknesses_mm:
            for cooling in args.cooling_percent:
                scenario_number += 1
                for replicate in range(args.replicates):
                    seed = base.random_seed + replicate
                    for material in materials:
                        cfg = type(base)(**asdict(base))
                        cfg.first_wall_heat_flux_MW_m2 = q
                        cfg.wall_thickness_m = thickness/1000.0
                        cfg.cooling_fraction = cooling/100.0
                        cfg.random_seed = seed
                        cfg.validate()
                        row, _, wall = run_material(cfg, material, seed_offset=0)
                        row.update({
                            "sweep_id": sweep_id,
                            "scenario_number": scenario_number,
                            "replicate": replicate + 1,
                            "heat_flux_MW_m2": q,
                            "thickness_mm": thickness,
                            "cooling_h_multiplier_percent": cooling,
                            "random_seed": seed,
                        })
                        rows.append(row)
                        if args.save_histories:
                            token = f"{material.short_name}_q{q:g}_t{thickness:g}_c{cooling:g}_r{replicate+1}"
                            token = token.replace(".", "p")
                            csv_write(out / "histories" / f"{token}.csv", wall.history)

    csv_write(out / "results.csv", rows)
    meta = {
        "sweep_id": sweep_id,
        "created_utc": timestamp.isoformat(timespec="seconds"),
        "arguments": vars(args),
        "base_config": asdict(base),
        "materials": material_ids,
        "material_data_status": {m.short_name: m.material_data_status for m in materials},
        "record_count": len(rows),
        "warning": "Model outputs are reduced-order calculations, not experimental observations or validated lifetime predictions.",
    }
    (out / "sweep_config.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"Completed {len(rows)} evaluations. Results: {out / 'results.csv'}")
    print("Keep this sweep_id, the code version and all source parameter provenance with any later paper or analysis.")


if __name__ == "__main__":
    main()
