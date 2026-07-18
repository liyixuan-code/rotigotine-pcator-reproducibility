# Rotigotine 6+24 PCA-Tor reproducibility package

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21427666.svg)](https://doi.org/10.5281/zenodo.21427666)

## Citation

Please cite the archived release:

Li, Y.-X. et al. *Rotigotine 6+24 PCA-Tor conformer-selection reproducibility package*, version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.21427666

This repository contains the frozen 6+24 conformer-selection mapping, the archived consensus sensitivity implementation, PCA-Tor descriptors and figures, and solvent-specific Gaussian inputs/outputs for acetonitrile and methanol.

## Analysis scope

- Initial MOE conformers: 1758
- Prefilter: initial dE <= 5.0 kcal mol-1 and Clash_count = 0
- Prefiltered pool: 947
- Descriptor space: PCA1-PCA9 plus sine/cosine encodings of T1-T6 (21 standardized dimensions)
- Frozen set: 6 paired anchors plus 24 representatives
- ACN ensemble: 29 QC-passed conformers; conf_17 / MOE ID 30 excluded after optimization failure
- MeOH ensemble: 29 QC-passed conformers; conf_30 / MOE ID 625 excluded after optimization failure
- No rescue calculations, population-threshold convergence tests, or ORD calculations are included

## Quick start

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash scripts/run_selection.sh locked
python scripts/plot_pca.py --input-dir data/pca --output-dir figures/pca
```

See `docs/workflow.md` for the complete execution sequence and `docs/github_publication.md` for public-release instructions.

## Directory guide

- `config/`: frozen method parameters
- `data/pca/`: PCA-Tor descriptors
- `data/gaussian/`: standardized ACN and MeOH calculations
- `scripts/`: selection, validation, plotting, and Gaussian-file preparation
- `results/`: locked/consensus outputs, QC decisions, and populations
- `figures/`: publication figures
- `docs/`: Supplementary Information and workflow documentation
- `metadata/`: environment, audit, manifest, and checksums
- `archive/`: original received archives and legacy files
