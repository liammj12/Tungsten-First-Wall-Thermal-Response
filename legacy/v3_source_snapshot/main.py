from __future__ import annotations

import csv
import json
import sys
from dataclasses import asdict
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import openpyxl
from openpyxl import Workbook, load_workbook

import config as cfgmod
from config import SimConfig, OUTPUT_DIR, LOG_CSV, LOG_XLSX
from materials import MATERIALS
from simulation import run_material


def ensure_dirs():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUTPUT_DIR / "manual").mkdir(parents=True, exist_ok=True)
    (OUTPUT_DIR / "parameter_sweep").mkdir(parents=True, exist_ok=True)


def next_experiment_id():
    if not LOG_CSV.exists():
        return "EXP-001"
    nums = []
    try:
        with LOG_CSV.open("r", newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                rid = row.get("experiment_id", "")
                if rid.startswith("EXP-"):
                    try:
                        nums.append(int(rid.split("-")[1]))
                    except ValueError:
                        pass
    except Exception:
        pass
    return f"EXP-{(max(nums) + 1 if nums else 1):03d}"


def append_csv(rows):
    if not rows:
        return
    ensure_dirs()
    exists = LOG_CSV.exists()
    fields = list(rows[0].keys())
    with LOG_CSV.open("a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        if not exists:
            w.writeheader()
        for row in rows:
            w.writerow(row)


def append_excel(rows):
    ensure_dirs()
    if LOG_XLSX.exists():
        wb = load_workbook(LOG_XLSX)
        ws = wb["Manual Experiments"] if "Manual Experiments" in wb.sheetnames else wb.active
    else:
        wb = Workbook()
        ws = wb.active
        ws.title = "Manual Experiments"
        headers = list(rows[0].keys())
        ws.append(headers)
        for cell in ws[1]:
            cell.font = openpyxl.styles.Font(bold=True)
    headers = [c.value for c in ws[1]]
    for row in rows:
        ws.append([row.get(h, "") for h in headers])
    for col in ws.columns:
        letter = col[0].column_letter
        ws.column_dimensions[letter].width = min(32, max(12, max(len(str(c.value)) if c.value is not None else 0 for c in col) + 2))
    wb.save(LOG_XLSX)


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")


def prompt_float(label, default, min_value=None, max_value=None):
    while True:
        raw = input(f"{label} [{default}]: ").strip()
        if raw == "":
            return float(default)
        try:
            value = float(raw)
            if min_value is not None and value < min_value:
                raise ValueError
            if max_value is not None and value > max_value:
                raise ValueError
            return value
        except ValueError:
            print("Please enter a valid numeric value within the allowed range.")


def prompt_int(label, default):
    while True:
        raw = input(f"{label} [{default}]: ").strip()
        if raw == "":
            return int(default)
        try:
            return int(raw)
        except ValueError:
            print("Please enter a whole number.")


def get_manual_config():
    base = cfgmod.default_config()
    print("\n" + "="*70)
    print("MANUAL TOKAMAK EXPERIMENT INPUT")
    print("These values are used unchanged for ALL THREE wall materials.")
    print("="*70)
    thickness_mm = prompt_float("Wall thickness (mm)", base.wall_thickness_m*1000, 0.5, 50.0)
    cooling_pct = prompt_float("Cooling (%)", base.cooling_fraction*100, 0.0, 100.0)
    seed = prompt_int("Random seed", base.random_seed)
    notes = input(f"Experiment notes [{base.experiment_notes}]: ").strip() or base.experiment_notes
    base.wall_thickness_m = thickness_mm / 1000.0
    base.cooling_fraction = cooling_pct / 100.0
    base.random_seed = seed
    base.experiment_notes = notes
    base.validate()
    print(f"\nCONFIRMED INPUTS: wall = {thickness_mm:.3f} mm | cooling = {cooling_pct:.1f}% | seed = {seed}")
    return base


def make_plots(exp_id, rows):
    out = OUTPUT_DIR / "manual" / exp_id
    out.mkdir(parents=True, exist_ok=True)
    mats = [r["material"] for r in rows]
    life = [float(r["estimated_wall_lifetime_years"]) for r in rows]
    temp = [float(r["peak_surface_temp_C"]) for r in rows]
    stress = [float(r["peak_thermal_stress_MPa"]) for r in rows]
    instab = [float(r["instability_events"]) for r in rows]
    efficiency = [float(r["system_efficiency_percent"]) for r in rows]

    for name, vals, ylabel, title in [
        ("lifetime", life, "Estimated lifetime (equivalent years)", f"{exp_id}: wall lifetime"),
        ("peak_temperature", temp, "Peak surface temperature (°C)", f"{exp_id}: wall temperature"),
        ("thermal_stress", stress, "Peak thermal stress (MPa)", f"{exp_id}: thermal stress"),
        ("instabilities", instab, "Instability events", f"{exp_id}: plasma stability"),
        ("efficiency", efficiency, "System efficiency (%)", f"{exp_id}: energy performance"),
    ]:
        plt.figure(figsize=(8, 5))
        plt.bar(mats, vals)
        plt.ylabel(ylabel)
        plt.title(title)
        plt.tight_layout()
        plt.savefig(out / f"{name}.png", dpi=180)
        plt.close()


def run_manual():
    cfg = get_manual_config()
    exp_id = next_experiment_id()
    timestamp = datetime.now().isoformat(timespec="seconds")
    rows = []
    details = {"experiment_id": exp_id, "timestamp": timestamp, "config": asdict(cfg), "materials": {}}

    for i, material in enumerate(MATERIALS):
        row, plasma, wall = run_material(cfg, material, seed_offset=i*100003)
        row["experiment_id"] = exp_id
        row["timestamp"] = timestamp
        row["experiment_type"] = "manual"
        row["input_wall_thickness_mm"] = cfg.wall_thickness_m * 1000.0
        row["input_cooling_percent"] = cfg.cooling_fraction * 100.0
        rows.append(row)
        details["materials"][material.short_name] = {"result": row, "material_notes": material.notes}

    append_csv(rows)
    append_excel(rows)
    write_json(OUTPUT_DIR / "manual" / f"{exp_id}_results.json", details)
    make_plots(exp_id, rows)

    print("\n" + "="*70)
    print(f"{exp_id} COMPLETE")
    print(f"CSV log:   {LOG_CSV}")
    print(f"Excel log: {LOG_XLSX}")
    print("="*70)
    for r in rows:
        print(f"{r['material']:8s} | {r['wall_thickness_mm']:.3f} mm | {r['cooling_percent']:.1f}% | "
              f"life {r['estimated_wall_lifetime_years']:.2f} y | "
              f"Tmax {r['peak_surface_temp_C']:.1f} °C | "
              f"fatigue D {r['fatigue_damage_per_modeled_pulse']:.3e} | "
              f"cost ${r['estimated_wall_system_cost_USD']/1e6:.1f}M")
    return rows


def run_sweep():
    base = cfgmod.default_config()
    rows = []
    print("\nRunning independent parameter sweep; manual values are NOT changed.")
    for t_mm in base.sweep_thicknesses_mm:
        for cooling_pct in base.sweep_cooling_percent:
            for rep in range(base.sweep_replicates):
                cfg = SimConfig(**asdict(base))
                cfg.n_particles = base.sweep_n_particles
                cfg.n_steps = base.sweep_n_steps
                cfg.wall_thickness_m = t_mm/1000.0
                cfg.cooling_fraction = cooling_pct/100.0
                cfg.random_seed = base.random_seed + int(t_mm*1000) + int(cooling_pct*10) + rep*1000000
                cfg.experiment_notes = "Parameter sweep"
                for material_index, material in enumerate(MATERIALS):
                    row, _, _ = run_material(cfg, material, seed_offset=material_index*100003)
                    row["experiment_type"] = "sweep"
                    row["replicate"] = rep + 1
                    rows.append(row)
    path = OUTPUT_DIR / "parameter_sweep" / "sweep_results.csv"
    fields = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(rows)

    # Group replicates by material/thickness/cooling and report mean/std.
    groups = {}
    for row in rows:
        key = (row["material"], float(row["wall_thickness_mm"]), float(row["cooling_percent"]))
        groups.setdefault(key, []).append(row)
    summary_path = OUTPUT_DIR / "parameter_sweep" / "sweep_summary.csv"
    metric_names = [
        "estimated_wall_lifetime_years", "instability_events", "wall_hits",
        "peak_surface_temp_C", "peak_thermal_stress_MPa",
        "fusion_power_MW", "system_efficiency_percent",
        "estimated_wall_system_cost_USD",
    ]
    summary_rows = []
    import math
    for (material, thickness, cooling), members in groups.items():
        out = {"material": material, "wall_thickness_mm": thickness, "cooling_percent": cooling, "replicates": len(members)}
        for metric in metric_names:
            vals = [float(r[metric]) for r in members]
            mean = sum(vals)/len(vals)
            sd = math.sqrt(sum((x-mean)**2 for x in vals)/(len(vals)-1)) if len(vals) > 1 else 0.0
            out[f"{metric}_mean"] = mean
            out[f"{metric}_std"] = sd
        summary_rows.append(out)
    with summary_path.open("w", newline="", encoding="utf-8") as f:
        sw = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        sw.writeheader(); sw.writerows(summary_rows)
    print(f"Sweep results written to {path}")
    print(f"Sweep summary written to {summary_path}")


def main():
    ensure_dirs()
    if "--sweep-only" in sys.argv:
        run_sweep(); return
    run_manual()
    if "--with-sweep" in sys.argv:
        run_sweep()


if __name__ == "__main__":
    main()
