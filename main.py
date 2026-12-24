from __future__ import annotations
import argparse
import csv
import json
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

from config import default_config, OUTPUT_DIR
from materials import MATERIALS
from simulation import run_material


def write_csv(path: Path, rows):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0].keys())
    if path.exists():
        # Do not silently append records under a changed schema.
        with path.open("r", newline="", encoding="utf-8") as f:
            old_fields = next(csv.reader(f), [])
        if old_fields != fields:
            raise RuntimeError(f"Existing CSV schema differs from this run: {path}. Use a new output file.")
        mode = "a"
        write_header = False
    else:
        mode = "w"
        write_header = True
    with path.open(mode, newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="raise")
        if write_header:
            writer.writeheader()
        writer.writerows(rows)


def write_history(path: Path, history):
    if not history:
        return
    write_csv(path, history)


def run_case(cfg):
    run_id = datetime.now(timezone.utc).strftime("RUN-%Y%m%dT%H%M%SZ")
    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    rows, details = [], {"run_id": run_id, "timestamp_utc": timestamp, "config": asdict(cfg), "materials": {}}
    out = OUTPUT_DIR/"manual"/run_id
    out.mkdir(parents=True, exist_ok=True)
    for i, material in enumerate(MATERIALS):
        row, plasma, wall = run_material(cfg, material, seed_offset=0)
        row.update({"run_id": run_id, "timestamp_utc": timestamp, "experiment_type": "manual"})
        rows.append(row)
        write_history(out/f"{material.short_name}_thermal_history.csv", wall.history)
        details["materials"][material.short_name] = {
            "summary": row,
            "material_notes": material.notes,
            "thermal_history_file": f"{material.short_name}_thermal_history.csv",
        }
    write_csv(out/"results.csv", rows)
    write_csv(OUTPUT_DIR/"manual_experiment_log.csv", rows)
    (out/"results.json").write_text(json.dumps(details, indent=2), encoding="utf-8")
    (out/"run_config.json").write_text(json.dumps(asdict(cfg), indent=2), encoding="utf-8")
    print(f"\n{run_id} complete: {out}")
    for row in rows:
        print(f"{row['material']:8} | q={row['mean_applied_wall_heat_flux_MW_m2']:.4f} MW/m2 | "
              f"Tsurf,max={row['peak_surface_temp_C']:.1f} C | "
              f"stress proxy={row['peak_thermal_stress_proxy_MPa']:.1f} MPa | "
              f"fatigue={row['fatigue_status']} | DPA={row['dpa_status']}")
    print("Calendar lifetime is intentionally not reported until the missing failure physics/data are supplied.")
    return rows


def prompt_float(label, default, low=None, high=None):
    while True:
        raw = input(f"{label} [{default}]: ").strip()
        if not raw:
            return float(default)
        try:
            value = float(raw)
            if low is not None and value < low: raise ValueError
            if high is not None and value > high: raise ValueError
            return value
        except ValueError:
            print("Enter a valid number in the allowed range.")


def prompt_int(label, default):
    while True:
        raw = input(f"{label} [{default}]: ").strip()
        if not raw:
            return int(default)
        try:
            return int(raw)
        except ValueError:
            print("Enter a whole number.")


def main():
    parser = argparse.ArgumentParser(description="Reduced-order fusion PFC thermal research model")
    parser.add_argument("--heat-flux", type=float, help="local first-wall patch heat flux in MW/m2")
    parser.add_argument("--thickness-mm", type=float, help="wall patch thickness in mm")
    parser.add_argument("--cooling-percent", type=float, help="effective backside cooling percentage")
    parser.add_argument("--seed", type=int, help="random seed")
    parser.add_argument("--transient-rate", type=float, help="optional sourced event rate per second")
    parser.add_argument("--disruption-rate", type=float, help="optional sourced disruption rate per second")
    parser.add_argument("--transient-heat-flux", type=float, help="optional transient local heat flux in MW/m2")
    parser.add_argument("--transient-duration", type=float, help="optional transient duration in seconds")
    parser.add_argument("--disruption-heat-flux", type=float, help="optional sourced localized disruption heat flux in MW/m2")
    parser.add_argument("--notes", default=None, help="run notes")
    parser.add_argument("--non-interactive", action="store_true", help="use defaults for omitted inputs")
    args = parser.parse_args()

    cfg = default_config()
    if args.non_interactive:
        if args.heat_flux is not None: cfg.first_wall_heat_flux_MW_m2 = args.heat_flux
        if args.thickness_mm is not None: cfg.wall_thickness_m = args.thickness_mm/1000.0
        if args.cooling_percent is not None: cfg.cooling_fraction = args.cooling_percent/100.0
        if args.seed is not None: cfg.random_seed = args.seed
        if args.transient_rate is not None: cfg.transient_rate_per_s = args.transient_rate
        if args.disruption_rate is not None: cfg.disruption_rate_per_s = args.disruption_rate
        if args.transient_heat_flux is not None: cfg.first_wall_transient_heat_flux_MW_m2 = args.transient_heat_flux
        if args.transient_duration is not None: cfg.transient_duration_s = args.transient_duration
        if args.disruption_heat_flux is not None: cfg.disruption_heat_flux_MW_m2 = args.disruption_heat_flux
        if args.notes is not None: cfg.experiment_notes = args.notes
    else:
        print("\nManual run: all selected materials receive the same prescribed local wall-load case.")
        cfg.first_wall_heat_flux_MW_m2 = prompt_float("Local panel heat flux (MW/m2; e.g. 2.0 or 4.7)", cfg.first_wall_heat_flux_MW_m2, 0, 100)
        cfg.wall_thickness_m = prompt_float("Wall thickness (mm)", cfg.wall_thickness_m*1000, 0.5, 50)/1000
        cfg.cooling_fraction = prompt_float("Cooling (%)", cfg.cooling_fraction*100, 0, 100)/100
        cfg.random_seed = prompt_int("Random seed", cfg.random_seed)
        cfg.transient_rate_per_s = prompt_float("Optional transient event rate per second (0 disables)", cfg.transient_rate_per_s, 0)
        cfg.experiment_notes = input(f"Run notes [{cfg.experiment_notes}]: ").strip() or cfg.experiment_notes
    cfg.validate()
    run_case(cfg)

if __name__ == "__main__":
    main()
