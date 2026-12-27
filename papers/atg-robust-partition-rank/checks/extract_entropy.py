"""Build or check the standalone TeX reading copy of Section 8.

Use --check for read-only verification. No network or third-party module.
"""
from pathlib import Path
import re
import sys

base = Path(__file__).resolve().parents[1]
paper = (base / "main.tex").read_text(encoding="utf-8")
output = base / "entropy.tex"


def between(first, end):
    if paper.count(first) != 1 or paper.count(end) != 1:
        raise ValueError(f"Section anchor must be unique: {first!r} or {end!r}")
    return paper[paper.index(first):paper.index(end, paper.index(first))]


title = "The entropy threshold and Gaussian fluctuations of approximate partition rank"
preamble = paper[:paper.index(r"\title[")].replace('Robust partition rank of the diagonal tensor and the cost of a common label', title)
preamble += r"""\title[Entropy and approximate partition rank]{""" + title.replace(" of approximate", r"\\of approximate") + "}\n"
preamble += between(r"\author{Kevin Cui}", r"\thanks{Working paper P03")
preamble += r"""\thanks{Section 8 of working paper P03, version 2.0,
\emph{Robust partition rank of the diagonal tensor and the cost of a common label}.
The argument has not been externally reviewed.}
"""
preamble += between("% Use sentence case", r"\hypersetup{pdfsubject=")

opening = r"""\hypersetup{pdfsubject={P03, version 2.0. Reading copy of Section 8}}
\begin{document}
\begin{abstract}
For independent copies of a finite complex tensor grouped by site,
we determine the first two orders of the logarithm of the partition
rank required at fixed positive Frobenius error. The leading rate
is the least entropy of the squared Schmidt coefficients over all
cuts. A Gaussian minimum describes the correction and the error
curve at continuity points. A unique minimizing cut controls the
whole profile with exponentially small error. When exactly one
minimizing spectrum is flat, the remaining jump scale is governed
by conditional Gaussian probabilities. Three tensors with identical
minimum entropy and covariance have limiting squared errors
$1/4,1/6,0$ at the same budget. A uniform product formula at a
shared site leads to a classification of limiting cut counts and
approximants, including their distances. A five-site example has
three allocation regimes at fixed entropy and covariance. At the
merger of the optimal tensors we obtain a sharp eighth-root law
for distance in the excess squared error, in an iterated limit.
All approximation statements apply to Euclidean border partition rank.
\end{abstract}
\maketitle
\markboth{Kevin Cui}{Entropy and approximate partition rank}

\section*{Problem and notation}
The sites of a tensor are the factors of a finite tensor product
of complex Hilbert spaces. A cut is a division of the sites into
two nonempty groups. Reading the tensor as a matrix on such a cut
uses product orthonormal bases. The partition rank $\pr(Z)$ is the
minimum number of terms adding to $Z$ when each term factors as a
tensor product across some cut. Different terms can choose different
cuts. The Euclidean border rank $\bpr(Z)$ uses the closure of the
rank-at-most-$r$ set at each budget $r$. Write
\begin{equation}\tag{A}\label{eq:profile}
 e_r(T)=\inf_{\pr(Z)\le r}\|T-Z\|_F^2
       =\min_{\bpr(Z)\le r}\|T-Z\|_F^2,\qquad r=0,1,\ldots .
\end{equation}
The equality follows by continuity and compactness of bounded
closed sets. The Frobenius norm is the Hilbert space norm and
the inner product is linear in its second argument. Write
$[x]_+=\max(x,0)$ and $\log=\log_2$. A reduction to a set of
sites is the partial trace of $TT^*$ over the remaining sites,
or the row Gram matrix of that cut reading. The operation
$T^{\boxtimes N}$ takes independent tensor copies and groups the
$N$ registers belonging to each site. The number of sites is fixed.

\medskip
\noindent\textit{Reading guide.} The numbering and text of
Section 8 agree with the full paper. Citation numbers are local to this copy. The earlier
special cases mentioned there include diagonal tensors and trees
of shared labels. The two auxiliary formulas used in the examples
are proved at the end of this reading copy. All errors here are
ordinary Frobenius errors with unrestricted complex coefficients.
\setcounter{section}{7}
"""
section = between(r"\section{An entropy law for arbitrary tensors}", r"\section{Powers of the slice ideal}")

ending = r"""
\section*{Two auxiliary formulas for the examples}

\emph{Uniform diagonal.} For a diagonal with $D$ equal coefficients
$1/\sqrt D$ in fixed orthonormal bases at two or more sites,
\renewcommand{\theequation}{B}
\begin{equation}\label{eq:tail}
                           e_r=[1-r/D]_+ .
\end{equation}
Truncation gives the upper bound. For the lower bound start with
a decomposition and project only the approximation off the span
of the $\ell$ terms isolating the first site. The increase of
squared error is at most $\ell/D$ by the scalar reduction of the
target there. Contract both tensors at that site with independent
uniform signs on the coordinates. Expected squared error is
preserved. The contracted target is a signed diagonal, equivalent
by a unitary on one site, while every remaining term still factors
on a nontrivial cut. Induct down to the matrix singular values
and pass to limits.

\medskip
\noindent\emph{Two labels on a path.} Put
$T=\sum_{i,j}a_{ij}e_i\otimes e_{ij}\otimes e_j$ in orthonormal
records. Then
\renewcommand{\theequation}{C}
\begin{equation}\label{eq:deletion}
 e_r(T)=\min_{|I|+|J|\le r}
              \sum_{i\notin I,\ j\notin J}|a_{ij}|^2 .
\end{equation}
For the upper bound assign each retained coordinate to its first
selected endpoint. We give the finite random-vector fact needed
for the converse. If $P$ is an orthogonal projection of rank $k$
on $\mathbb C^n$, there is a finite law for $x$ with
\[
 \mathbb E xx^*=P,\quad x\in\operatorname{ran}P,\quad
       \|x\|_2^2=k,\quad |x_i|\le1 .
\]
To see this, let $K$ be any Hermitian matrix with eigenvalues
$\gamma_1\ge\cdots\ge\gamma_n$. Starting at zero, construct a
vector in the first $j$ eigendirections with squared norm $j$
for $j=1,\ldots,k$, keeping all coordinates in the unit disk.
At stage $j$ move within that span along a nonzero direction
vanishing on the saturated coordinates. There are fewer than $j$
of them until the desired norm is attained. Choose the sign so the
directional derivative of $x^*(K-\gamma_j I)x$ is nonnegative.
The form is positive semidefinite on the span, hence is nondecreasing
on the ray. Stop when a new coordinate saturates or the desired
norm is reached, then repeat if necessary. The change in $x^*Kx$
at this stage is at least $\gamma_j$. Thus some final vector
satisfies $x^*Kx\ge\sum_{j\le k}\gamma_j\ge\Tr(KP)$. Separation
puts $P$ in the convex hull of the outer products of such
norm- and coordinate-bounded vectors. The finite mixture has
$\mathbb E\|(I-P)x\|^2=0$, proving the support assertion.

Given a decomposition with $\ell$ terms isolating the first site,
let $P$ project off their span. Contract at that site with the
$x^*$ just constructed. In expectation the squared residual
cannot increase. The contracted approximation has matrix rank at
most $r-\ell$. The contracted target has orthogonal columns of
squared lengths $\sum_i|x_i|^2|a_{ij}|^2$. Discarding the
$r-\ell$ largest such columns leaves a sum of the form
$\sum_i|x_i|^2 c_i$ with $c_i\ge0$. Since the deficits
$1-|x_i|^2$ lie in $[0,1]$ and sum to at most $\ell$, this is at
least the mass left after also removing the $\ell$ largest
$c_i$. This proves (C), including the closure by continuity.

\end{document}
"""
# Carry only references cited by Section 8, verbatim from the parent source.
bib = between(r"\begin{thebibliography}", r"\end{thebibliography}")
blocks = bib.split(r"\bibitem{")[1:]
keys = {key.strip() for group in re.findall(r"\\cite(?:\[[^]]*\])?\{([^}]+)\}", section)
        for key in group.split(",")}
chosen = [block for block in blocks if block.split("}", 1)[0] in keys]
if not keys or len(chosen) != len(keys):
    raise ValueError("Incomplete or duplicate bibliography entries for Section 8")
refs = "\\begin{thebibliography}{99}\n\\normalsize\\raggedright\n"
refs += "\n\n".join(r"\bibitem{" + block.strip() for block in chosen)
refs += "\n\\end{thebibliography}\n\n"
result = preamble + opening + section + ending.replace(r"\end{document}", refs + r"\end{document}")
if sys.argv[1:] == ["--check"]:
    if output.read_text(encoding="utf-8") != result:
        raise SystemExit("The standalone TeX is out of sync with main.tex")
    print("PASS standalone extract | Section 8 is identical, definitions and two proofs supplied")
elif not sys.argv[1:]:
    output.write_text(result, encoding="utf-8")
else:
    raise SystemExit("Run without arguments to rebuild or with --check to verify")
