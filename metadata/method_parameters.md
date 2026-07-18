# Verified 6+24 PCA-Tor parameter summary

## Frozen manuscript set

- Initial MOE conformers: 1758
- Prefilter: initial dE <= 5.0 kcal mol-1 and Clash_count = 0
- Prefiltered pool: 947
- Coordinate descriptors: PCA1-PCA9
- Torsion descriptors: sine/cosine encodings of T1-T6
- Joint dimension: 21
- Paired anchors: 1/2, 9/10, 14/16
- Frozen representatives: 4, 6, 12, 13, 15, 17, 21, 24, 25, 28, 30, 31, 34, 58, 84, 108, 127, 139, 156, 158, 200, 339, 360, 625

## Supplied runner

### Locked mode

Validates and exports the explicit frozen identifiers. It does not run K-means or reselect representatives.

### Consensus sensitivity mode

- Standardization: scikit-learn StandardScaler
- K_macro: 16
- Seeds: 2026-2075 (50 seeds)
- K-means n_init: 5 per seed
- Regional weight: occupancy^0.5 * exp[-median(initial dE)/2.0]
- Within-region score: 0.55*energy_norm + 0.45*center_norm - 0.70*diversity_norm + 0.08*random_jitter
- Final consensus ranking: selection frequency, followed by initial energy and max-min structural-diversity tie-breakers

## Parameter reconciliation

Earlier working notes describing 30 trials, seeds 2026-2055, an unresolved n_init, or an energy scale of 1.5 kcal mol-1 are not the defaults of the supplied archived runner. For reproducibility of the supplied implementation, use the values above. Historical values may only be reported as development-stage notes when supported by archived original outputs.
