"""Extract the matching and delay reading copy from Timing-Laws v1.0.

Run without arguments to check distance.tex against main.tex. Regenerate
with python3 checks/extract_distance.py --print > distance.tex.
"""
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
source = (ROOT / "main.tex").read_text(encoding="utf-8")


def segment(start, end):
    i = source.index(start)
    return source[i:source.index(end, i)]


header = r"""% Timing-Laws v1.0, Section 6 reading copy.
"""
metadata = r"""\hypersetup{pdftitle={A matching formula for delayed Gaussian decisions},
 pdfsubject={Timing-Laws v1.0, Section 6 reading copy},
 pdfauthor={Kevin Cui},pdflang={en-US},pdfdisplaydoctitle=true}
"""
credits = r"""\title[A matching formula for delayed decisions]{A matching formula for delayed Gaussian decisions}
\author{Kevin Cui}
\date{December 28, 2026}
\thanks{Timing-Laws v1.0, \S 6 reading copy. This selection covers the
matching formula and sliding delays, with the Gaussian setup recalled
from \S\S 1--2. Sections and theorems are renumbered here.}
"""
preamble = (
    header + segment(r"\documentclass", r"\hypersetup")
    + metadata + segment(r"\setlength{\emergencystretch}", r"\title")
    + credits + segment(r"\makeatletter", r"\begin{abstract}")
).replace("% The local offline bundle supplies the scalable cmex10 outlines.\n", "")
intro = r"""
\begin{abstract}
At each time a decision maker chooses covariance matrices for
specified future Gaussian increments. Compare two schedules by
the worst quadratic Wasserstein distance from a terminal law of
the first experiment to the attainable laws of the second.
We take a supremum over all finite dimensions and covariance
menus of trace at most one. We prove an exact formula by matching
the decision and output times, preserving observations and
maximizing the sum of geometric means of matched masses.
Orthogonal projections onto disjoint coordinate blocks suffice.
For a sliding delay, the distance from immediate feedback equals
\(\sqrt2\) for every positive delay. Yet this distance tends to zero
when either the dimension or the menu size stays bounded.
We evaluate the formula for two sliding schedules. With dimension
and menu budgets \(d,r\), \(r\ge2\), and \(k=\min(d,r)\), the worst
distance from immediate feedback to delay \(\delta\) is of order
\(\min\{1,\sqrt{k\delta}\}\). It tends to \(\sqrt2\) exactly
when \(k\delta\) tends to infinity.
\end{abstract}
\maketitle
\markboth{Kevin Cui}{A matching formula for delayed decisions}

\section{Experiments and the question of uniformity}\label{sec:setup}

How much can a small delay change a terminal distribution?
For fixed actions and a fixed dimension, reducing a sliding delay
to zero recovers the immediate-feedback experiment. The answer
changes when one asks for a bound uniform over all finite menus
and dimensions. Each output can carry information needed by later
choices. Our lower bound records that information in the selected
coordinate blocks. It has to work even against a coupling that
can see both completed experiments. Section~\ref{sec:resources}
uses shorter records to prove matching bounds on the number of
coordinates and actions needed to detect a delay.

Write \(\T=\{(s,t):0\le s\le t\le1\}\).
A \emph{timing law} \(\mu\) is a probability on this triangle with
uniform second marginal. Its coordinates represent decision time
and output time. Thus the output rate is one, while decisions can
arrive simultaneously and in a different order from the outputs.
Choose a nonempty finite list of positive semidefinite \(d\)-by-\(d\)
matrices of trace at most one and let \(\K\) be its convex hull.
All randomizations and policies below are measurable. Private
randomness is independent of the innovations and may be drawn
at the start. Write \(W_2(P,Q)\) for the infimum of
\((\E|X-Y|^2)^{1/2}\) over couplings of \(P,Q\).
Hausdorff distance in this metric is denoted by \(d_H\).

"""
grid = segment(r"\subsection{The limiting Gaussian experiments}",r"\begin{theorem}[Convergence")
grid = grid.replace("The limiting Gaussian experiments","Gaussian experiments on grids")
prelim = segment(r"\subsection{Preliminary facts}", "The laws in \\eqref{eq:grid} have a common")
prelim = prelim.replace(r"\(B^2\)","one")
facts = r"""The closed attainable set is compact for each fixed list.
Indeed each coordinate has exponential moment at parameter \(v\)
bounded by \(\exp(v^2/2)\), by successive conditioning and
\(\tr V_j\le\ell_j\). The resulting uniform fourth moments
give total boundedness in \(W_2\) by truncating and rounding
inside a ball. Completeness follows by gluing couplings of a
Cauchy subsequence with summable successive root mean square
errors and taking the \(L^2\) limit.

We also use the squared maximum estimate for a finite
square-integrable martingale, with \(M\) its maximum Euclidean
norm and \(Z\) its terminal value. Stopping at the first crossing
gives \(u\Pr(M\ge u)\le\E[|Z|\1_{\{M\ge u\}}]\) for \(u>0\).
Integrating in \(u\) and applying Cauchy--Schwarz yields
\(\E M^2\le4\E|Z|^2\).

"""
core = segment(r"\section{The exact worst terminal distance}",
               r"\subsection{Exact calculation for finitely many decision dates}")
core = core.replace("""The preceding classification concerns equality. We next ask how
closely one schedule can simulate another when a test can use
arbitrarily many coordinates, subject to a unit bound on the total
variance. A weighted matching of positions gives the exact answer.

""","")
core = core.replace(r"in Corollary~\ref{cor:path}",r"in Section~\ref{sec:setup}")
core = core.replace(r"\subsection{What happens under a small delay?}",
                    r"\section{What happens under a small delay?}")
core = core.replace(r"""Fixed-list convergence follows from
Theorem~\ref{thm:main}.""",r"""For the other directed distance at a fixed
list, take a finite \(W_2\) net of immediate-feedback laws, using
compactness and approximating by finite grid policies. For each
such fixed grid the rectangle masses converge as the delay tends
to zero, since the limiting decision marginal has no atoms.
Use the continuity in the masses from Section~\ref{sec:setup},
then take finer nets. This proves fixed-list convergence.""")
core = core.replace(r"""This is a distance between attainable
families. The seed cost for a single fixed table will require
a different optimization in Section~\ref{sec:sliding}.""",
                    r"The score is directed throughout.")
core = core.replace(r"\subsection{The dimension and the number of actions}",
                    r"\section{The dimension and the number of actions}")
core = core.replace(r"\subsubsection{",r"\subsection{")
end = r"""
The supremum in Theorem~\ref{thm:terminalorder} allows a different
finite list for each accuracy and comparison. The block
construction can require a very large dimension. The theorem
does not assert that any prescribed fixed experiment distinguishes
every positive delay by a fixed amount. Theorem~\ref{thm:size} gives an order bound.
The optimal constants for given budgets and the loss for a
prescribed small list remain open here.

"""


def bibliography(body):
    """Retain only cited items, in their order in the main paper."""
    keys = set()
    for group in re.findall(r"\\cite\w*\*?(?:\s*\[[^\]]*\])*\s*\{([^{}]*)\}", body):
        keys.update(key.strip() for key in group.split(","))
    if not keys:
        return ""
    bib = segment(r"\begin{thebibliography}", r"\end{thebibliography}")
    items = re.split(r"(?=\\bibitem\b)", bib)[1:]
    chosen = []
    for item in items:
        key = re.match(r"\\bibitem(?:\[[^\]]*\])?\s*\{([^{}]*)\}", item).group(1)
        if key in keys:
            chosen.append(item.rstrip())
            keys.remove(key)
    if keys:
        raise SystemExit("Missing bibliography entries: " + ", ".join(sorted(keys)))
    return "\n".join([r"\begin{thebibliography}{" + str(len(chosen)) + "}",
                      *chosen, r"\end{thebibliography}", ""])


body = preamble + intro + grid + prelim + facts + core + end
labels = set(re.findall(r"\\label\{([^{}]+)\}", body))
refs = set(re.findall(r"\\(?:eq|page|auto|name)?ref\*?\{([^{}]+)\}", body))
if refs - labels:
    raise SystemExit("Unresolved references: " + ", ".join(sorted(refs - labels)))
required = {"eq:grid", "thm:terminalorder", "cor:jump", "thm:queues",
            "eq:matchslide", "thm:size", "eq:saturation"}
if required - labels:
    raise SystemExit("Missing material: " + ", ".join(sorted(required - labels)))
paper = body + bibliography(body) + "\\end{document}\n"
if sys.argv[1:] == ["--print"]:
    sys.stdout.buffer.write(paper.encode("utf-8"))
elif sys.argv[1:]:
    raise SystemExit("Use --print for the TeX source, or no arguments to verify.")
else:
    if paper.encode("utf-8") != (ROOT / "distance.tex").read_bytes():
        raise SystemExit("distance.tex differs from the extracted source")
    print("PASS distance.tex matches the Timing-Laws v1.0 Section 6 reading copy")
