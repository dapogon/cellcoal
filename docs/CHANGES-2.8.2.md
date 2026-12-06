# CellCoal 2.8.2 — what changed

- **`--amp-signature pta`**: the PTA artifact signature of SCAN2 (Luquette et al. 2022, `data/signatures/PTA_artifact_SCAN2.txt`, 68% C>T) is built into the program, so no file is needed; the data are identical to those of `--amp-signature data/signatures/PTA_artifact_SCAN2.txt` (test 2g73).
- **`--wga pta` includes `--amp-signature pta`.** The amplification errors of the PTA preset now come with the PTA signature instead of the error matrix `-X`, and the simulated data of `--wga pta` change (same seed, other errors). An `--amp-signature FILE` given after `--wga pta` replaces it; the other options of the preset are unchanged. `--wga mda` is unchanged. `examples/config.pta.yaml` has `amp_signature: pta`.
