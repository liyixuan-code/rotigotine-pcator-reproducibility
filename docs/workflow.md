# Reproducible workflow

## 1. Install the environment

```bash
python -m venv .venv
source .venv/bin/activate        # Linux/macOS
# .venv\Scripts\activate       # Windows
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

## 2. Validate the frozen manuscript set

```bash
bash scripts/run_selection.sh locked
```

Windows:

```bat
scripts\run_selection.bat locked
```

Locked mode validates and exports the frozen 30-conformer set; it does not run K-means.

## 3. Run the optional consensus sensitivity analysis

```bash
bash scripts/run_selection.sh consensus
```

Consensus mode standardizes the complete 21-dimensional PCA-Tor matrix and runs the archived stochastic K-means sensitivity implementation. It is not expected to reproduce the frozen representatives exactly.

## 4. Regenerate PCA figures

```bash
python scripts/plot_pca.py --input-dir data/pca --output-dir figures/pca
```

The plotting script reads archived PCA/TPC scores and the frozen mapping. It does not recompute PCA, K-means, or conformer selection.

## 5. Inspect Gaussian results

- Acetonitrile: `data/gaussian/acetonitrile/`
- Methanol: `data/gaussian/methanol/`

Each solvent folder contains 30 standardized GJF inputs, 30 LOG outputs, available per-conformer heat/Gibbs files, QC tables, and the consolidated Gibbs/population table. ACN `conf_17` and MeOH `conf_30` are retained for traceability but excluded from populations because their geometry optimizations did not converge. No rescue calculation or population-threshold convergence test was performed.
