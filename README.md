# math

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25680005.svg)](https://doi.org/10.5281/zenodo.25680005)

Independent mathematical working papers and reproducible verification suites by **Kevin Cui**.

Each paper directory is self-contained: standalone LaTeX source (`main.tex`), compiled PDF, exact/reproducible verification scripts (standard-library Python or Lean 4), revision notes, and SHA-256 manifests.

---

## Papers

| Date | Paper | Summary | Artifacts | Verification |
| --- | --- | --- | --- | --- |
| 2026-12-27 | **[The asymptotic seed entropy of exact causal channel realizations](papers/exact-causal-channels/)** | Proves $\lim_{n\to\infty} C_n(W)/n = \max_x H(W_x)$ for every finite memoryless channel $W$, resolving the asymptotic rate open problem in [Maniches (arXiv:2612.27484v1)](https://arxiv.org/abs/2612.27484v1). For $W_0 = ((1/4,3/4),(1/2,1/2))$, proves $n \le C_n(W_0) \le n + \log_2 e$ and bounds the limiting total excess strictly in $(1.0666928,\ 1.3656151)$ bits. | [PDF (v2, 10 pp.)](papers/exact-causal-channels/output/pdf/Exact-Causal-Channels-v2.pdf) · [LaTeX](papers/exact-causal-channels/main.tex) · [Revision notes](papers/exact-causal-channels/REVISION.md) · [DOI `10.5281/zenodo.25680006`](https://doi.org/10.5281/zenodo.25680006) | `cd papers/exact-causal-channels && python3 -I -B checks/run.py` (5/5 scripts, 1,364 equations, 16 manuscript mutation tests) |

---

## Reproduce all checks

Requires Python 3.9+ (standard library only, offline, zero external dependencies):

```sh
cd papers/exact-causal-channels
python3 -I -B checks/run.py
shasum -a 256 -c SHA256SUMS
```

---

## Versioning, review, and retraction policy

- All manuscripts in this repository are **working papers** that have not undergone traditional journal peer review unless explicitly noted.
- Every paper directory records its verification scope, limitations, and any AI-assisted sanity/red-team checks in its `REVISION.md` or `README.md`.
- Updates and any future retractions are logged chronologically in [HISTORY.md](HISTORY.md). Previously released versions remain archived via Git tags and Zenodo DOIs.

---

## License and citation

This repository uses a standard dual-license split:

- **Code and verification scripts** (`**/checks/`): [Apache License 2.0](LICENSE).
- **Manuscripts, PDFs, and written documentation** (`**/main.tex`, `**/output/pdf/*.pdf`, `*.md`): [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE-PAPER).

See [NOTICE](NOTICE) for attribution details, [CITATION.cff](CITATION.cff) for BibTeX/CFF citation metadata, and [.zenodo.json](.zenodo.json) for Zenodo DOI archiving metadata.
