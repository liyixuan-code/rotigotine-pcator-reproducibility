# Audit of the supplied LTGT 6+24 pair-aware PCA-Tor runner

## Files reviewed

- `scripts/run_pair6_24_selection.py`
- `scripts/check_pair6_24_output.py`
- `config_pair6_24.json`
- `README_CN.md`
- example locked and consensus outputs
- the accompanying 22-page Supplementary Information PDF

## Verified implementation parameters

- Prefilter: initial `dE <= 5.0 kcal mol-1`; `Clash_count = 0`
- Candidate count: 947 of 1758 conformers
- Selection features: PCA1-PCA9 and sine/cosine encodings of T1-T6
- Joint dimension: 21
- Scaling: scikit-learn `StandardScaler` fitted to the non-anchor candidate pool in each consensus run
- Fixed anchors: 1, 2, 9, 10, 14, 16
- Representatives: 24
- Consensus K-means: `KMeans(n_clusters=16, random_state=seed, n_init=5)`
- Seeds: 2026-2075 (50 seeds)
- Regional weight: `occupancy**0.5 * exp(-median_initial_dE / 2.0)`
- Within-region score: `0.55*energy_norm + 0.45*center_norm - 0.70*diversity_norm + 0.08*random_jitter`
- Consensus ranking: selection frequency, then initial dE and max-min diversity tie-breaking

## Independent execution

Environment:

- Python 3.13.5
- Linux x86_64
- NumPy 2.3.5
- pandas 2.2.3
- scikit-learn 1.8.0
- joblib 1.5.3

Locked mode passed validation and reproduced the frozen manuscript ID sequence exactly.

Consensus mode with K_macro=16, seeds 2026-2075, and n_init=5 produced 8/24 overlap with the frozen representatives (Jaccard similarity 0.200).

## Critical interpretation

The package is an exact validator/exporter of the frozen set in `locked` mode. It is not currently an exact algorithmic regeneration of the frozen 24 representatives. The `consensus` mode is explicitly a stochastic sensitivity analysis. For strict algorithmic reproducibility, recover and archive the exact historical implementation used to freeze the 24 representatives; otherwise describe this package as a frozen-set validation and consensus sensitivity runner.

## Supplementary Information updates recommended

1. Add a section distinguishing locked and consensus modes.
2. Add a parameter table with all K-means, scaling, energy, diversity, and randomization settings.
3. Add a reproducibility-boundary statement.
4. Correct the data-availability paragraph unless a separate figure/table-generation archive is also deposited; the supplied runner archive alone does not contain all figure-generation and document-building scripts claimed on page S1.
5. Add checksums and a software-environment file to the final Zenodo/Figshare archive.
