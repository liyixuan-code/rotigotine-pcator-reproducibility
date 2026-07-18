# Acetonitrile Gaussian calculations

This directory contains the standardized `conf_1`-`conf_30` Gaussian inputs and outputs.
The conformer numbering is identical in acetonitrile and methanol and is linked to the original MOE identifiers in `metadata/conformer_mapping.csv`.

- Inputs: `inputs/conf_1.gjf` through `inputs/conf_30.gjf`
- Outputs: `outputs/conf_1.log` through `outputs/conf_30.log`
- Per-conformer heat files: `thermochemistry/heat/`
- Per-conformer Gibbs files: `thermochemistry/gibbs/`
- Consolidated Gibbs/population table: `thermochemistry/gibbs_free_energies_298K.csv`

`conf_17` (MOE Conformer_ID 30) did not converge in acetonitrile. No rescue calculation was performed. It has no valid Gibbs free energy and was excluded from the solvent-specific 29-conformer Boltzmann ensemble. The exclusion was based only on the predefined quantum-chemical quality-control rule and not on ECD agreement.
