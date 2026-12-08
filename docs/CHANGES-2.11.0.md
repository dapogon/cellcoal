# CellCoal 2.11.0 — what changed

- **`--healthy`: healthy cells in the tree.** `--healthy cells=N,early=F` (or `--healthy-cells N --healthy-early F`): N of the `-s` cells are healthy cells (the last ones), each a long lineage that leaves the lineage from the germline root to the tumor founder at a random time in the oldest fraction F of it (default 0.1), as normal cells that diverged early in development. They are in the true tree, the VCF and the rest of the outputs, and `samples.tsv` types them `healthy`. Not with a user tree, demes or clones.
