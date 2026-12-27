# Subrank growth under direct sums of tensors

**Kevin Cui** · Working paper P52c · Version 1.0 · December 27, 2026 · 36 pages

[Read the paper](output/pdf/P52c.pdf) · [LaTeX source](main.tex) · [Scope](SCOPE.md) · [Revision notes](REVISION.md) · [Verification](verification.txt)

How much more diagonal subrank can we extract by processing several copies of the same tensor together? Write $Q$ for subrank and measure the extra diagonal entries by

$$g_Y(n)=Q(Y^{\oplus n})-nQ(Y).$$

**Every finite superadditive list of nonnegative integers starting at zero can occur.** For each order at least three, one concise zero-one tensor realizes the entire prescribed prefix simultaneously over all fields.

For example, the list **0, 0, 2, 3, 3, 4, 5, 6** comes from two repeatable choices. Three copies earn two extra entries, and four earn three. Seven copies can earn five by combining the choices. Eight copies can earn six by using the second choice twice. Sections 9 and 10 construct a tensor for which these gains are optimal.

## Reading guide

| Question | Where to look |
| --- | --- |
| Which profiles can one array realize over every field? | Main Theorem on page 1, Sections 9–10 |
| How can the prescribed gains depend on the field? | Theorem 9.12, for every prescribed order at least four |
| What is the largest difference after adding a common summand? | Theorem A and Sections 2–4 |
| Can polynomial feasibility affect the average at every copy count? | Theorems D and E, Sections 11–13 |
| Where do finite enumerations enter the proofs? | Proposition 14.3 and [its verifier](checks/small_partner.py) |

Download the entire directory and open [profile.html](profile.html) locally to explore the construction in Chinese. Use the presets, switch between orders three and four, or enter a list that violates superadditivity. The page reports construction parameters without allocating the dense tensors.

## Reproduce the checks

From this directory, use Python 3.9 or later. The default suite uses only the standard library. The extended suite also needs Node.js on PATH. Neither run needs a network connection.

~~~sh
python3 -I -B checks/verify.py
python3 -I -B checks/verify.py --all
~~~

The first command runs 10 finite checks. The second runs all 12, adding the earlier Hermite example and the interactive calculator. See [verification.txt](verification.txt) for the cases and environments. To check the files in the distribution, run `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux.

## Build a fresh PDF

Keep the eleven TeX files together. With Tectonic installed, choose a new output file outside this directory.

~~~sh
python3 -I -B build.py ../P52c-rebuilt.pdf
~~~

Add `--offline` to use an existing TeX cache. The supplied PDF was built with Tectonic 0.17.0. The wrapper fixes the build date. Different TeX resources may change the output bytes.

## Citation and status

Kevin Cui. *Subrank growth under direct sums of tensors*. Working paper P52c, version 1.0, December 27, 2026. [Citation metadata](CITATION.cff)

This paper develops a question motivated by the [earlier small Coppersmith–Winograd paper, P52b](https://github.com/nfz/math/tree/8c40b091cf853d7ae65755a4ca25528462774ee7/papers/atg-small-cw-direct-sums). It can be read independently. The manuscript has not undergone external peer review. AI assistance and verification limits are described in [SCOPE.md](SCOPE.md).

The manuscript, PDF and documentation use [CC BY 4.0](LICENSE-PAPER). Code and reference data use [Apache 2.0](LICENSE).
