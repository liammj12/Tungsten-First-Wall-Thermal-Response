# Tungsten First-Wall Thermal-Response Study — Research v1.0 draft

This repository packages the v4 reduced-order model source with a completed 18-case deterministic factorial sensitivity dataset and a draft technical manuscript. It is an **unreviewed computational research release**, not a journal-accepted or peer-reviewed publication.

## Research question

How do prescribed local heat flux, homogeneous wall thickness, and backside cooling conditions influence the transient thermal response and scalar thermoelastic stress proxy of a generic tungsten slab in a reduced-order 1-D model?

## Key findings (within this model only)

- 18/18 combinations of 2 heat fluxes × 3 thicknesses × 3 cooling multipliers are present once each.
- Peak surface temperature spans 194.78–683.60 °C.
- Peak stress proxy spans 31.37–181.65 MPa.
- Increasing heat flux from 2.0 to 4.7 MW/m² increases marginal mean peak surface temperature by 258.0 °C and marginal mean peak stress proxy by 79.6 MPa.
- Increasing the cooling h multiplier from 40% to 80% decreases the marginal mean peak surface temperature by 174.0 °C.

These are deterministic outputs from the stated model and boundary conditions, not measurements or validated ITER panel predictions. The 2.0 and 4.7 MW/m² cases correspond to ITER normal/enhanced first-wall panel loading classes also discussed in 2026 literature on the planned actively cooled tungsten first wall. The new tungsten design remains distinct from the temporary Start of Research Operations wall, which is an inertially cooled 12-20 mm tungsten design. The 2-4 mm homogeneous slab here does not reproduce either ITER assembly.

## Run the simulation

The model source is the frozen v4 baseline in the project root. The recommended reproducible setup uses Conda:

```bash
conda env create -f environment.yml
conda activate tungsten-wall-study
python -m unittest discover -s tests -v
python main.py
```

The simulation itself requires Python 3.10+ and NumPy. The Conda environment also installs pandas and Matplotlib for the analysis workflow. A pip-only simulation setup is available with `python -m pip install -r requirements.txt`.

## Reproduce the sweep analysis and figures

Create the dedicated analysis environment (or install its requirements in an existing environment):

```bash
python -m pip install -r analysis/requirements-analysis.txt
python analysis/reproduce_analysis.py
```

The script validates the 18-cell design and regenerates the summary CSV files, analysis JSON and all seven main figures from the raw CSV. It does not rerun the thermal simulation.

The raw 18-row dataset is `data/full_factorial_sweep_raw.csv`. Read `data/DATASET_README.md` before interpreting the columns. Summary CSVs and `analysis_summary.json` are also in `data/`.

## Main files

- `paper/MANUSCRIPT_v1.0_DRAFT.docx` and `.md`: research paper draft.
- `report/TECHNICAL_REPORT_v1.0_DRAFT.docx` and `.md`: full technical analysis and limitations.
- `figures/`: publication-style plots.
- `data/`: raw dataset, 18-row summary, factor marginal means and conditional contrasts.
- `MODEL_ASSUMPTIONS.md`, `REFERENCES.md`: model scope and source provenance.
- `RELEASE_CHECKLIST.md`, `GITHUB_ZENODO_RELEASE_GUIDE.md`: steps required before public release and archiving.
- `START_HERE.md`, `ENVIRONMENT.md`: package map and environment setup.

## Critical limitations

The wall is a homogeneous 1-D slab, not an actual ITER first-wall finger or multilayer panel. Local heat flux is prescribed, not derived from a self-consistent plasma-edge/SOL model. The scalar stress result is a proxy, not FEA. The sweep contains one deterministic run per design cell, with zero stochastic transient/disruption events; do not report p-values or confidence intervals. Fatigue, erosion, DPA, candidate-specific recrystallization, and total lifetime are not computed. This data set does not compare W-ZrC or W-Y₂O₃.

See `MODEL_ASSUMPTIONS.md`, `data/DATASET_README.md`, and the technical report for complete limitations. Do not claim wall lifetime, fatigue life, material superiority, safety qualification, or ITER component validation from these results.
