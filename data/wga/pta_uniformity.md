# Uniformity of the depth of PTA: the values of `--wga pta` (`--gain-sd`, `--gain-len`)

**What was fitted.** Only the variation of the depth along the genome (the amplification gain: `--gain-sd` and `--gain-len`). The rest of the `--wga pta` values (`-J5`, `--ado-block`, `-D`, `-A`) are still theoretical, and `--wga mda` is not calibrated.

**Real data.** NA12878, PTA, 10 cells, and the bulk of the same sample, from Gonzalez-Pena et al. 2021 (SRP178894), aligned to GRCh38 (no alt), 1/4 of the reads, windows of 100 kb on chr1-22 (about 28,000 windows per cell), measured with `tools/seq_summary.py` (CESGA jobs `20261204-0830-cram-pta10` and `20261204-2100-cram-bulk`).

| Metric of the depth of the windows | Bulk (1 sample) | PTA (10 cells; mean, min-max) | Amplification only (PTA and bulk added in quadrature) |
|---|---|---|---|
| Gini | 0.095 | 0.226 (0.206-0.253) | 0.205 |
| MAPD (median of |log2 ratio| of adjacent windows) | 0.028 | 0.208 (0.188-0.228) | 0.206 |

The variation of the bulk (mappability, repeats, GC, gaps) is not made by CellCoal, so the target of the simulation is the amplification column. The CV is not used: the bulk has a few windows with extreme depth and its CV (0.84) is larger than that of PTA (0.447).

**Simulation.** Counts mode (`--depth window=100000`), 10 Mb, 4 cells, `-C30`, `-J5`, `-D0.05`, `-A0.01 0.002 0`, `--ado-block 5000`, mean of the cells; Gini and MAPD with the same formulas as `seq_summary.py`.

| `--gain-sd` | `--gain-len` | Gini | MAPD |
|---|---|---|---|
| 0.20 (old value) | 20,000 | 0.053 | 0.126 |
| 0.40 | 20,000 | 0.101 | 0.240 |
| 0.40 | 100,000 | 0.149 | 0.225 |
| 0.40 | 300,000 | 0.147 | 0.104 |
| 0.55 | 160,000 | 0.205 / 0.192 (2 seeds) | 0.232 / 0.193 |
| 0.55 | 200,000 | 0.200 / 0.200 | 0.180 / 0.158 |

The Gini grows with `--gain-sd` and hardly depends on `--gain-len`; the MAPD (the variation between neighbor windows) falls when the segments are longer than the window. Both are matched with a larger spread and long segments: `--gain-sd 0.55 --gain-len 180000` (Gini 0.19-0.21, MAPD 0.16-0.23, targets 0.205 and 0.206). With the old values the simulation had 4 times less Gini and 1.6 times less MAPD than the real PTA.

**Limits.** One real dataset (one sample, one lab, depth 30x). Every value has a spread of about 0.01-0.02 between seeds with 4 cells and 10 Mb. The depth of the real cells is similar among them (33-39x), which `-J5` does not imitate: `-J` describes the variation among cells of a design, not of this dataset.
