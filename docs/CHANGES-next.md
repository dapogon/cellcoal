# CellCoal (next version) — what changed

- **Less memory per site.** The per-site structure is smaller (the four alternate alleles inside the structure instead of a separate allocation, the flags as bytes, and the truth counts of `--summary` in their own array that is only allocated with reads): with 100 cells and 10 Mb the default output uses 1447 MB instead of 2362 MB, and the read-count mode 2042 MB instead of 2462 MB. The results do not change (6 reference simulations identical, suite with 340 checks on the normal and the sanitizer builds).
