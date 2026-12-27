# History

This file records additions, revisions, and any retractions in `nfz/math`. For any updated paper, earlier snapshots remain accessible through Git tags and Zenodo release archives.

## December 27, 2026

### Added

- **[The asymptotic seed entropy of exact causal channel realizations](papers/exact-causal-channels/)** (version 2, Kevin Cui)
  - Proves $nh \le C_n(W) \le nh + 2\sqrt{nv} + \log_2 e$ and $\lim_{n\to\infty} C_n(W)/n = h = \max_x H(W_x)$ for every finite memoryless channel $W$, resolving the asymptotic rate open problem in Maniches (`arXiv:2612.27484v1`, Section 10).
  - Proves $n \le C_n(W_0) \le n + \log_2 e$ and $1.0666928 < c_* < 1.3656151$ for the binary channel $W_0 = ((1/4,3/4),(1/2,1/2))$.
  - Includes finite-state extension (Section 7), revision notes (`REVISION.md`), and five standalone exact-arithmetic & mutation-testing scripts (`checks/run.py`).
  - Release `v2026.12.27` archived on Zenodo: DOI [`10.5281/zenodo.25680006`](https://doi.org/10.5281/zenodo.25680006) (Concept DOI: [`10.5281/zenodo.25680005`](https://doi.org/10.5281/zenodo.25680005)).
