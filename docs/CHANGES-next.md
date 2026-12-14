# CellCoal (next version) — what changed

- **Code cleanup:** the unused parameter `hap` of `ArtifactAt` is removed (no change in the results). A static review (gcc -Wall -Wextra, clang-tidy) found nothing else that needs a change.
