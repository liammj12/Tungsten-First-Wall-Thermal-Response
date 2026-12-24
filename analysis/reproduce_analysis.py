#!/usr/bin/env python3
"""Reproduce the complete descriptive analysis from the frozen raw sweep CSV.

Run from any working directory:
    python analysis/reproduce_analysis.py

Outputs are written beneath the project data/ and figures/ directories.
This script performs no simulation; it analyses the supplied 18-row dataset.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
RAW_PATH = DATA_DIR / "full_factorial_sweep_raw.csv"
DATA_DIR.mkdir(exist_ok=True)
FIG_DIR.mkdir(exist_ok=True)

df = pd.read_csv(RAW_PATH)

# ---- Validate experimental design and required fields --------------------
FACTORS = ["heat_flux_MW_m2", "thickness_mm", "cooling_h_multiplier_percent"]
RESPONSES = {
    "peak_surface_temp_C": "Peak surface temperature (°C)",
    "mean_surface_temp_C": "Time-mean surface temperature (°C)",
    "peak_back_temp_C": "Peak backside temperature (°C)",
    "peak_thermal_stress_proxy_MPa": "Peak scalar stress proxy (MPa)",
}
FACTOR_LABELS = {
    "heat_flux_MW_m2": "Prescribed local heat flux (MW/m²)",
    "thickness_mm": "Homogeneous slab thickness (mm)",
    "cooling_h_multiplier_percent": "Backside h multiplier (%)",
}
EXPECTED = set(itertools.product([2.0, 4.7], [2.0, 3.0, 4.0], [40.0, 60.0, 80.0]))

missing_columns = [c for c in FACTORS + list(RESPONSES) + ["wall_energy_balance_relative_error"] if c not in df.columns]
if missing_columns:
    raise ValueError(f"Raw CSV is missing required columns: {missing_columns}")
if len(df) != 18:
    raise ValueError(f"Expected 18 factorial cells; found {len(df)} rows")
observed = set(map(tuple, df[FACTORS].astype(float).to_numpy()))
if observed != EXPECTED:
    missing = sorted(EXPECTED - observed)
    extra = sorted(observed - EXPECTED)
    raise ValueError(f"Factorial design mismatch. Missing={missing}; extra={extra}")
if df.duplicated(FACTORS).any():
    raise ValueError("Duplicate factorial combinations found")
if df["material"].nunique() != 1 or set(df["material"].astype(str)) != {"W"}:
    raise ValueError("This report script is defined for the conventional-W dataset only")
if df["replicate"].nunique() != 1:
    raise ValueError("Expected one deterministic calculation per design cell")
if not (df["transient_events"].fillna(0).astype(int) == 0).all():
    raise ValueError("Unexpected stochastic transient events in this deterministic dataset")
if not (df["disruption_events"].fillna(0).astype(int) == 0).all():
    raise ValueError("Unexpected disruption events in this deterministic dataset")

# Stable order, independent of the order rows happened to be recorded.
df = df.sort_values(FACTORS).reset_index(drop=True)

# ---- Consolidated data table --------------------------------------------
summary_columns = {
    "scenario_number": "Scenario",
    "heat_flux_MW_m2": "Heat flux (MW/m²)",
    "thickness_mm": "Thickness (mm)",
    "cooling_h_multiplier_percent": "Cooling h (%)",
    "peak_surface_temp_C": "Peak surface (°C)",
    "mean_surface_temp_C": "Time-mean surface (°C)",
    "peak_back_temp_C": "Peak backside (°C)",
    "peak_thermal_stress_proxy_MPa": "Peak stress proxy (MPa)",
    "wall_energy_balance_relative_error": "Relative energy error",
}
summary = pd.DataFrame({new: df[old] for old, new in summary_columns.items()})
summary.to_csv(DATA_DIR / "all_18_scenarios_summary.csv", index=False, float_format="%.10g")

# ---- Marginal means ------------------------------------------------------
marginal_records = []
for response in RESPONSES:
    for factor in FACTORS:
        means = df.groupby(factor, sort=True)[response].mean()
        for level, value in means.items():
            marginal_records.append({
                "response": response,
                "factor": factor,
                "level": level,
                "marginal_mean": value,
            })
pd.DataFrame(marginal_records).to_csv(DATA_DIR / "factor_marginal_means.csv", index=False, float_format="%.10g")

# ---- Conditional contrasts / descriptive interaction diagnostics --------
contrast_records = []
for thickness in [2.0, 3.0, 4.0]:
    for cooling in [40.0, 60.0, 80.0]:
        lo = df[(df.heat_flux_MW_m2 == 2.0) & (df.thickness_mm == thickness) & (df.cooling_h_multiplier_percent == cooling)].iloc[0]
        hi = df[(df.heat_flux_MW_m2 == 4.7) & (df.thickness_mm == thickness) & (df.cooling_h_multiplier_percent == cooling)].iloc[0]
        contrast_records.append({
            "contrast": "4.7 minus 2.0 MW/m² heat flux",
            "fixed_thickness_mm": thickness,
            "fixed_cooling_percent": cooling,
            "fixed_heat_flux_MW_m2": np.nan,
            "delta_peak_surface_C": hi.peak_surface_temp_C - lo.peak_surface_temp_C,
            "delta_peak_stress_proxy_MPa": hi.peak_thermal_stress_proxy_MPa - lo.peak_thermal_stress_proxy_MPa,
        })
for heat in [2.0, 4.7]:
    for thickness in [2.0, 3.0, 4.0]:
        lo = df[(df.heat_flux_MW_m2 == heat) & (df.thickness_mm == thickness) & (df.cooling_h_multiplier_percent == 40.0)].iloc[0]
        hi = df[(df.heat_flux_MW_m2 == heat) & (df.thickness_mm == thickness) & (df.cooling_h_multiplier_percent == 80.0)].iloc[0]
        contrast_records.append({
            "contrast": "80 minus 40 percent cooling h multiplier",
            "fixed_thickness_mm": thickness,
            "fixed_cooling_percent": np.nan,
            "fixed_heat_flux_MW_m2": heat,
            "delta_peak_surface_C": hi.peak_surface_temp_C - lo.peak_surface_temp_C,
            "delta_peak_stress_proxy_MPa": hi.peak_thermal_stress_proxy_MPa - lo.peak_thermal_stress_proxy_MPa,
        })
for heat in [2.0, 4.7]:
    for cooling in [40.0, 60.0, 80.0]:
        lo = df[(df.heat_flux_MW_m2 == heat) & (df.thickness_mm == 2.0) & (df.cooling_h_multiplier_percent == cooling)].iloc[0]
        hi = df[(df.heat_flux_MW_m2 == heat) & (df.thickness_mm == 4.0) & (df.cooling_h_multiplier_percent == cooling)].iloc[0]
        contrast_records.append({
            "contrast": "4 minus 2 mm thickness",
            "fixed_thickness_mm": np.nan,
            "fixed_cooling_percent": cooling,
            "fixed_heat_flux_MW_m2": heat,
            "delta_peak_surface_C": hi.peak_surface_temp_C - lo.peak_surface_temp_C,
            "delta_peak_stress_proxy_MPa": hi.peak_thermal_stress_proxy_MPa - lo.peak_thermal_stress_proxy_MPa,
        })
pd.DataFrame(contrast_records).to_csv(DATA_DIR / "conditional_factor_contrasts.csv", index=False, float_format="%.10g")

# ---- Compact machine-readable summary ----------------------------------
def marginal_means(response: str) -> dict:
    return {
        factor: {str(level): float(value) for level, value in df.groupby(factor)[response].mean().items()}
        for factor in FACTORS
    }

summary_json = {
    "dataset": "Full factorial tungsten thermal-response sweep",
    "sweep_id": str(df["sweep_id"].iloc[0]),
    "rows": int(len(df)),
    "factorial_design": {
        "heat_flux_MW_m2": [2.0, 4.7],
        "thickness_mm": [2.0, 3.0, 4.0],
        "cooling_h_multiplier_percent": [40.0, 60.0, 80.0],
    },
    "unique_factor_combinations": int(len(observed)),
    "duplicate_factor_combinations": int(df.duplicated(FACTORS).sum()),
    "replicates_per_cell": int(df["replicate"].nunique()),
    "seed": int(df["random_seed"].iloc[0]),
    "stochastic_transient_events": int(df["transient_events"].sum()),
    "disruption_events": int(df["disruption_events"].sum()),
    "heating_duration_s": float(df["pulse_heating_duration_s"].iloc[0]),
    "cooldown_duration_s": float(df["cooldown_duration_s"].iloc[0]),
    "total_thermal_time_s": float(df["wall_model_total_time_s"].iloc[0]),
    "patch_area_m2": float(df["wall_patch_area_m2"].iloc[0]),
    "material": str(df["material"].iloc[0]),
    "responses": {},
    "max_energy_balance_relative_error": float(df["wall_energy_balance_relative_error"].abs().max()),
    "max_abs_energy_residual_J": float(df["wall_energy_balance_residual_J_local_patch"].abs().max()),
    "all_thermal_property_range_ok": bool((df["thermal_property_range_ok"].astype(str).str.lower() == "true").all()),
    "any_temperature_screen_fail": bool((df["temperature_limit_screen_fail"].astype(str).str.lower() == "true").any()),
    "all_fatigue_uncomputed": bool(df["fatigue_status"].astype(str).str.startswith("NOT_COMPUTED").all()),
    "all_erosion_uncomputed": bool(df["erosion_status"].astype(str).str.startswith("NOT_COMPUTED").all()),
    "all_dpa_uncomputed": bool(df["dpa_status"].astype(str).str.startswith("NOT_COMPUTED").all()),
    "all_lifetimes_uncomputed": bool(df["lifetime_status"].astype(str).str.startswith("NOT_COMPUTED").all()),
    "all_recrystallization_below_fit_range": bool(df["recrystallization_status"].astype(str).str.contains("below the lowest published JMAK fit").all()),
    "extrema": {},
}
for response, label in RESPONSES.items():
    row_min = df.loc[df[response].idxmin()]
    row_max = df.loc[df[response].idxmax()]
    summary_json["responses"][response] = {
        "label": label,
        "min": float(df[response].min()),
        "max": float(df[response].max()),
        "mean": float(df[response].mean()),
        "marginal_means": marginal_means(response),
    }
    if response in ["peak_surface_temp_C", "peak_thermal_stress_proxy_MPa"]:
        summary_json["extrema"][response] = {
            "min": {"value": float(row_min[response]), **{f: float(row_min[f]) for f in FACTORS}},
            "max": {"value": float(row_max[response]), **{f: float(row_max[f]) for f in FACTORS}},
        }
base = df[(df.heat_flux_MW_m2 == 2.0) & (df.thickness_mm == 3.0) & (df.cooling_h_multiplier_percent == 60.0)].iloc[0]
summary_json["baseline_row"] = {
    key: float(base[key]) for key in [
        "peak_surface_temp_C", "mean_surface_temp_C", "peak_back_temp_C",
        "peak_thermal_stress_proxy_MPa", "wall_energy_balance_relative_error"
    ]
}
summary_json["plasma_context_constant_across_sweep"] = bool(
    df["fusion_power_MW"].nunique() == 1 and df["alpha_after_radiation_MW"].nunique() == 1
)
(DATA_DIR / "analysis_summary.json").write_text(json.dumps(summary_json, indent=2) + "\n", encoding="utf-8")

# ---- Figures -------------------------------------------------------------
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})

# 1-3: Main effects for three key responses.
main_effect_responses = [
    ("peak_surface_temp_C", "Main effects on peak surface temperature", "Peak surface temperature (°C)", "fig01_main_effects_peak_surface.png"),
    ("peak_back_temp_C", "Main effects on peak backside temperature", "Peak backside temperature (°C)", "fig02_main_effects_peak_backside.png"),
    ("peak_thermal_stress_proxy_MPa", "Main effects on scalar thermoelastic stress proxy", "Peak stress proxy (MPa)", "fig03_main_effects_stress_proxy.png"),
]
for response, title, y_label, filename in main_effect_responses:
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), constrained_layout=True)
    for ax, factor in zip(axes, FACTORS):
        means = df.groupby(factor, sort=True)[response].mean()
        ax.plot(means.index, means.values, marker="o")
        ax.set_xlabel(FACTOR_LABELS[factor])
        ax.set_ylabel(y_label)
        ax.grid(True, alpha=0.3)
    fig.suptitle(title)
    fig.savefig(FIG_DIR / filename, dpi=220, bbox_inches="tight")
    plt.close(fig)

# 4-5: two heat-flux panels; y=thickness, x=cooling.
for response, main_title, filename in [
    ("peak_surface_temp_C", "Peak surface temperature by thickness and cooling", "fig04_peak_surface_heatmaps.png"),
    ("peak_thermal_stress_proxy_MPa", "Peak stress proxy by thickness and cooling", "fig05_stress_heatmaps.png"),
]:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)
    for ax, heat in zip(axes, [2.0, 4.7]):
        sub = df[df.heat_flux_MW_m2 == heat]
        pivot = sub.pivot(index="thickness_mm", columns="cooling_h_multiplier_percent", values=response).sort_index(ascending=False)
        im = ax.imshow(pivot.values, aspect="auto")
        ax.set_xticks(range(len(pivot.columns)), [f"{int(x)}%" for x in pivot.columns])
        ax.set_yticks(range(len(pivot.index)), [f"{int(y)} mm" for y in pivot.index])
        ax.set_xlabel("Cooling h multiplier")
        ax.set_ylabel("Wall thickness")
        ax.set_title(f"Heat flux = {heat:g} MW/m²")
        for i in range(pivot.shape[0]):
            for j in range(pivot.shape[1]):
                ax.text(j, i, f"{pivot.values[i,j]:.1f}", ha="center", va="center", color="black")
        fig.colorbar(im, ax=ax, shrink=0.88)
    fig.suptitle(main_title)
    fig.savefig(FIG_DIR / filename, dpi=220, bbox_inches="tight")
    plt.close(fig)

# 6-7: visualise heat-flux x thickness interaction at each cooling level.
for response, title, ylabel, filename in [
    ("peak_surface_temp_C", "Heat-flux × thickness interaction: peak surface temperature", "Peak surface temperature (°C)", "fig06_interaction_peak_surface.png"),
    ("peak_thermal_stress_proxy_MPa", "Heat-flux × thickness interaction: stress proxy", "Peak stress proxy (MPa)", "fig07_interaction_stress.png"),
]:
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True, constrained_layout=True)
    for ax, cooling in zip(axes, [40.0, 60.0, 80.0]):
        sub = df[df.cooling_h_multiplier_percent == cooling]
        for heat in [2.0, 4.7]:
            s = sub[sub.heat_flux_MW_m2 == heat].sort_values("thickness_mm")
            ax.plot(s.thickness_mm, s[response], marker="o", label=f"{heat:g} MW/m²")
        ax.set_title(f"Cooling h = {int(cooling)}%")
        ax.set_xlabel("Wall thickness (mm)")
        ax.grid(True, alpha=0.3)
    axes[0].set_ylabel(ylabel)
    axes[-1].legend(title="Heat flux")
    fig.suptitle(title)
    fig.savefig(FIG_DIR / filename, dpi=220, bbox_inches="tight")
    plt.close(fig)

print(f"Validated and analysed {len(df)} rows from {RAW_PATH.name}")
print("Rows: 18 | unique cells: 18 | duplicates: 0")
print("Maximum relative energy error:", summary_json["max_energy_balance_relative_error"])
print("Peak surface temperature range:", summary_json["responses"]["peak_surface_temp_C"]["min"], summary_json["responses"]["peak_surface_temp_C"]["max"])
print("Peak stress proxy range:", summary_json["responses"]["peak_thermal_stress_proxy_MPa"]["min"], summary_json["responses"]["peak_thermal_stress_proxy_MPa"]["max"])
