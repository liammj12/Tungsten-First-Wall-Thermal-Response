# Reproducible environments

## Run the v4 simulation and tests

```bash
conda env create -f environment.yml
conda activate tungsten-wall-study
python -m unittest discover -s tests -v
python main.py
```

The simulation requires Python and NumPy. The provided environment additionally installs pandas and Matplotlib for the bundled analysis/reproduction workflow.

## Re-run the dataset analysis only

```bash
python -m pip install -r analysis/requirements-analysis.txt
python analysis/reproduce_analysis.py
```

The analysis script reads `data/full_factorial_sweep_raw.csv`; it does not run the thermal simulation.
