# Start here

This is a draft, reproducibility-oriented research package for a reduced-order tungsten wall thermal-response study. It is not peer reviewed and has not been assigned a DOI.

## Recommended reading order

1. `README.md` — project overview and quick commands.
2. `paper/MANUSCRIPT_v1.0_DRAFT.pdf` — concise research manuscript draft.
3. `report/TECHNICAL_REPORT_v1.0_DRAFT.pdf` — expanded methods, data audit, full scenario table, limitations and next steps.
4. `MODEL_ASSUMPTIONS.md` — assumptions and interpretation guardrails.
5. `data/DATASET_README.md` and `data/RUN_METADATA.md` — meaning and provenance of the raw dataset.
6. `RELEASE_CHECKLIST.md` and `GITHUB_ZENODO_RELEASE_GUIDE.md` — work required before public release.

## Most important result boundary

The included dataset contains 18 deterministic tungsten-only model runs. It investigates the thermal response of a homogeneous one-dimensional slab under prescribed local heat flux. It does not calculate material lifetime, fatigue life, sputtering erosion or neutron displacement damage, and it does not compare strengthened tungsten grades. All reported temperatures and stress values are model outputs, not measurements or validated predictions for an ITER component.

## Reproduce

```bash
conda env create -f environment.yml
conda activate tungsten-wall-study
python -m unittest discover -s tests -v
python analysis/reproduce_analysis.py
```

The commands above reproduce the analysis artifacts. `python main.py` runs the baseline simulation; `run_sweep.py` can be used for new parameter sweeps. The supplied 18-case data are preserved in `data/full_factorial_sweep_raw.csv` and should not be overwritten.
