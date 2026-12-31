#!/usr/bin/env python3
"""Zero-dependency static academic site & discovery-metadata builder for nfz/math.

Reads manifest.json (23 GitHub working papers), hexagon_papers.json (49
HexagonMath preprints; P52c <-> hexagon:2612.10002v2 cross-linked -> 71 unique
papers), and the separately archived 337-page Collected Monograph under
monographs/matroid-representability/ (not double-counted in the 71 papers) and
generates docs/:
  - docs/index.html                                         (searchable 71-paper + monograph portal + JSON-LD)
  - docs/papers/<slug>/index.html                           (per-paper landing pages for the 23 GitHub papers)
  - docs/papers/<slug>/<pdf>                                (same-origin PDF copies for the 23 GitHub papers)
  - docs/monographs/matroid-representability/index.html     (Collected Monograph landing page)
  - docs/monographs/matroid-representability/*.pdf          (same-origin Monograph PDF copy)
  - docs/papers.json                                        (machine-readable catalog for crawlers & AI agents)
  - docs/feed.atom                                          (Atom 1.0 feed for all 71 unique papers + monograph)
  - docs/references.bib                                     (complete BibTeX bibliography for 71 papers + monograph)
  - docs/sitemap.xml                                        (XML sitemap)
  - docs/robots.txt                                         (crawler rules + sitemap pointer)
  - docs/.nojekyll                                          (disable Jekyll processing on GitHub Pages)
"""

from __future__ import annotations

import datetime as dt
import hashlib
import html
import json
import re
import shutil
from pathlib import Path
from xml.sax.saxutils import escape as xml_escape

ROOT = Path(__file__).resolve().parent
DOCS = ROOT / "docs"
SITE_URL = "https://nfz.github.io/math"
REPO_URL = "https://github.com/nfz/math"
ZENODO_URL = "https://doi.org/10.5281/zenodo.25680005"
AUTHOR = "Kevin Cui"
AUTHOR_CITE = "Cui, Kevin"

GITHUB_FEATURED_IDS = {"P52c", "P03", "P01", "P40", "P38b", "P38c"}

EXTRA_META: dict[str, dict[str, object]] = {
    "P52c": {
        "subject": "Algebraic Complexity & Tensor Theory (cs.CC / math.AC / math.CO / math.RA)",
        "keywords": [
            "tensor subrank",
            "order-3 field-dependent packing",
            "direct sum of tensors",
            "parallel-NP completeness",
            "half-density obstruction",
            "slice-rank duality",
            "uniform restriction tests",
            "Lean 4 formalization",
            "asymptotic spectrum of tensors",
            "0-1 tensors",
        ],
        "anchors": [
            ("Derksen-Makam-Zuiddam (arXiv:2205.15168)", "https://arxiv.org/abs/2205.15168"),
            ("Chen-Ye (arXiv:2506.16132)", "https://arxiv.org/abs/2506.16132"),
            ("Gowers (arXiv:2105.08394)", "https://arxiv.org/abs/2105.08394"),
            ("Buss-Hay (1991, parallel NP queries)", "https://doi.org/10.1007/BF01275856"),
            ("Ganz (Hexagon 2612.02495v1)", "https://hexagonmath.org/abs/2612.02495"),
            ("HexagonMath record (hexagon:2612.10002v2)", "https://hexagonmath.org/abs/2612.10002"),
        ],
        "hexagon_id": "2612.10002v2",
        "hexagon_url": "https://hexagonmath.org/abs/2612.10002",
        "lean_zip": "output/lean-verification.zip",
        "lean_scope": "LEAN-SCOPE.md",
        "lean_note": "409 Lean 4 modules / 1,901 named theorems & lemmas (output/lean-verification.zip)",
    },
    "P40": {
        "subject": "Arithmetic Tensor Geometry & Asymptotic Spectrum (math.CO / cs.IT)",
        "keywords": [
            "arithmetic tensor geometry",
            "metric trees",
            "shared-label pricing",
            "upper quantum functionals",
            "direct-sum capacity",
        ],
        "anchors": [
            ("Zhou (arXiv:2611.38525)", "https://arxiv.org/abs/2611.38525"),
            ("Vrana-Zuiddam (arXiv:2611.34664)", "https://arxiv.org/abs/2611.34664"),
            ("OpenAI ATG (Dec 2026)", "https://github.com/openai/math"),
        ],
    },
    "P03": {
        "subject": "Tensor Partition Rank & Quantum Information (math.CO / quant-ph)",
        "keywords": [
            "partition rank",
            "border partition rank",
            "robust partition rank",
            "diagonal tensor",
            "cut entropy",
            "Gaussian fluctuations",
            "arithmetic tensor geometry",
        ],
        "anchors": [
            ("Berczi et al. (arXiv:2307.08555)", "https://arxiv.org/abs/2307.08555"),
            ("Yan-Gan (arXiv:2612.27001)", "https://arxiv.org/abs/2612.27001"),
            ("Datta-Leditzky (arXiv:1403.2543)", "https://arxiv.org/abs/1403.2543"),
            ("Feng (arXiv:2612.21913)", "https://arxiv.org/abs/2612.21913"),
        ],
        "extra_pdfs": ["output/pdf/P03-entropy.pdf"],
    },
    "P02": {
        "subject": "Arithmetic Tensor Geometry (math.NT / cs.CC)",
        "keywords": [
            "arithmetic tensor geometry",
            "Eto square test",
            "Problem 7.13",
            "binary axis",
            "preflats",
            "concave sequences",
        ],
        "anchors": [
            ("Eto (Hexagon 2612.04265v1, Problem 7.13)", "https://hexagonmath.org/pdf/2612.04265v1"),
            ("Eto (arXiv:2612.39031)", "https://arxiv.org/abs/2612.39031"),
        ],
    },
    "X01": {
        "subject": "Information Theory & Tensor Geometry (cs.IT / math.CO)",
        "keywords": [
            "common storage",
            "nonlinear block codes",
            "linear requests",
            "Gray-Wyner",
            "Euclidean tensor geometry",
        ],
        "anchors": [
            ("OpenAI ETG (Nov 2026)", "https://github.com/openai/math"),
        ],
    },
    "P08": {
        "subject": "Information Theory & Estimation (cs.IT / math.ST)",
        "keywords": [
            "unbiased joint estimation",
            "entropy budget",
            "Gray-Wyner",
            "variance exponent",
            "arithmetic tensor geometry",
        ],
        "anchors": [
            ("OpenAI ATG (Dec 2026)", "https://github.com/openai/math"),
        ],
    },
    "P52b": {
        "subject": "Algebraic Complexity & Tensor Subrank (math.AC / cs.CC)",
        "keywords": [
            "Coppersmith-Winograd tensor",
            "diagonal restriction",
            "tensor subrank",
            "direct sum",
            "slice rank",
        ],
        "anchors": [
            ("Derksen-Makam-Zuiddam (arXiv:2205.15168)", "https://arxiv.org/abs/2205.15168"),
        ],
    },
    "P09": {
        "subject": "Arithmetic Tensor Geometry & Convex Geometry (math.MG / math.NT)",
        "keywords": [
            "integral tensor lifts",
            "arithmetic height",
            "three-site prices",
            "Blaschke-Santalo inequality",
            "arithmetic tensor geometry",
        ],
        "anchors": [
            ("Alman-Li-Pratt (arXiv:2604.01386)", "https://arxiv.org/abs/2604.01386"),
        ],
    },
    "P41": {
        "subject": "Arithmetic Tensor Geometry (cs.CC / math.CO)",
        "keywords": [
            "local filters",
            "four-site square",
            "precision phase thresholds",
            "arithmetic tensor geometry",
        ],
        "anchors": [
            ("Eto (Hexagon 2612.04265v1)", "https://hexagonmath.org/pdf/2612.04265v1"),
        ],
    },
    "P43": {
        "subject": "Arithmetic Tensor Geometry & Combinatorics (math.CO / cs.IT)",
        "keywords": [
            "rank-constrained forests",
            "communication cost reversal",
            "shared binary index",
            "arithmetic tensor geometry",
        ],
        "anchors": [
            ("OpenAI ATG (Dec 2026)", "https://github.com/openai/math"),
        ],
    },
    "P42": {
        "subject": "Arithmetic Tensor Geometry & Cuts (math.CO / cs.IT)",
        "keywords": [
            "precision gap",
            "cut costs",
            "shared bit",
            "dyadic precision",
            "arithmetic tensor geometry",
        ],
        "anchors": [
            ("OpenAI ATG (Dec 2026)", "https://github.com/openai/math"),
        ],
    },
    "P36": {
        "subject": "Probability & Boolean Analysis (math.PR / math.CO)",
        "keywords": [
            "heat equation reflection",
            "odd sign sums",
            "Khintchine inequality",
            "first Fourier level",
            "majority function",
            "Boolean analysis",
        ],
        "anchors": [
            ("Yu (arXiv:2608.29703)", "https://arxiv.org/abs/2608.29703"),
        ],
    },
    "P05": {
        "subject": "Harmonic Analysis & Lattice Quantization (math.CA / math.MG / cs.IT)",
        "keywords": [
            "lattice quantizer",
            "arithmetic rigidity",
            "Voronoi cell",
            "Diophantine approximation",
            "badly approximable numbers",
            "Fourier analysis on tori",
        ],
        "anchors": [],
    },
    "P04": {
        "subject": "Lattice Quantization & Information Theory (cs.IT / math.MG)",
        "keywords": [
            "lattice quantizer",
            "minimax prediction",
            "revealed dither",
            "cubic lattice optimality",
            "square vs triangular lattice",
        ],
        "anchors": [],
    },
    "P35": {
        "subject": "Matrix Analysis & Quantum Information (math.FA / quant-ph)",
        "keywords": [
            "overlapping marginals",
            "non-commutative trace inequalities",
            "Schatten norm",
            "partial eigenvalue sums",
            "quantum information",
        ],
        "anchors": [],
    },
    "P38": {
        "subject": "Information Theory & Exact Sampling (cs.IT / math.PR)",
        "keywords": [
            "exact sampling",
            "causal simulation",
            "input preview",
            "second-order asymptotics",
            "seed entropy",
        ],
        "anchors": [
            ("Peng-Zhou (arXiv:1909.03530)", "https://arxiv.org/abs/1909.03530"),
            ("Maniches (arXiv:2612.27484v1)", "https://arxiv.org/abs/2612.27484v1"),
        ],
    },
    "P38b": {
        "subject": "Probability, Optimal Control & Information Theory (math.PR / math.OC / cs.IT)",
        "keywords": [
            "decision times",
            "controlled martingales",
            "attainable martingale laws",
            "Wasserstein distance",
            "exact sampling",
        ],
        "anchors": [
            ("Peng-Zhou (arXiv:1909.03530)", "https://arxiv.org/abs/1909.03530"),
        ],
    },
    "P38c": {
        "subject": "Probability & Parabolic Regularity (math.PR / math.AP)",
        "keywords": [
            "Gaussian decisions",
            "regularity thresholds",
            "controlled martingales",
            "absolute continuity",
            "normal numbers",
            "singular measures",
        ],
        "anchors": [],
    },
    "P01": {
        "subject": "Information Theory & Exact Causal Simulation (cs.IT / math.PR)",
        "keywords": [
            "exact causal channel realization",
            "seed entropy",
            "channel simulation",
            "Maniches open problem",
            "phase transition",
            "minimum entropy coupling",
        ],
        "anchors": [
            ("Maniches (arXiv:2612.27484v1, Section 10)", "https://arxiv.org/abs/2612.27484v1"),
            ("P01 v2.0 Zenodo archive (DOI:10.5281/zenodo.25680006)", "https://doi.org/10.5281/zenodo.25680006"),
        ],
    },
    "P32": {
        "subject": "Bilinear Complexity & Numerical Linear Algebra (cs.CC / math.NA)",
        "keywords": [
            "matrix multiplication complexity",
            "bilinear algorithms",
            "coefficient mass",
            "compression lower bound",
            "numerical stability",
        ],
        "anchors": [
            ("Dai-Lim (arXiv:2207.08769)", "https://arxiv.org/abs/2207.08769"),
        ],
    },
    "P33": {
        "subject": "Bilinear Complexity & Numerical Linear Algebra (cs.CC / math.NA)",
        "keywords": [
            "matrix multiplication stability",
            "Frobenius growth",
            "coefficient mass tradeoff",
            "bilinear complexity",
        ],
        "anchors": [
            ("Dai-Lim (arXiv:2207.08769)", "https://arxiv.org/abs/2207.08769"),
        ],
    },
    "P31": {
        "subject": "Boolean Analysis & Extremal Combinatorics (math.CO / cs.CC)",
        "keywords": [
            "three-vote majority",
            "quartic penalty",
            "first Fourier level",
            "Boolean functions",
            "rational polynomial certificates",
        ],
        "anchors": [],
    },
    "P28": {
        "subject": "Mathematical Physics & Quantum Many-Body Certificates (math-ph / quant-ph)",
        "keywords": [
            "square-lattice Heisenberg antiferromagnet",
            "exact local certificates",
            "sum-of-squares",
            "exact rational SDP lower bound",
            "thermodynamic limit",
        ],
        "anchors": [],
    },
}


MONOGRAPH_SPECS: list[dict[str, object]] = [
    {
        "id": "M01",
        "slug": "matroid-representability",
        "dir_rel": "monographs/matroid-representability",
        "pdf_filename": "Matroid-Representability-Monograph.pdf",
        "source_zip_filename": "Matroid-Representability-source.zip",
        "title": "Matroid Representability through Products and Powers",
        "subtitle": "Geometric tests, graded obstructions, and the problem of polarization",
        "pages": 337,
        "parts": 9,
        "chapters": 63,
        "finite_checks": 23,
        "date": "2026-12-31",
        "scholar_date": "2026/12/31",
        "subject": "Combinatorics / Matroid Theory (math.CO)",
        "primary_class": "math.CO",
        "msc_codes": ["05B35", "05C83", "05B15", "16K40", "51A20"],
        "keywords": [
            "matroid representability",
            "tensor products",
            "symmetric powers",
            "division rings",
            "excluded minors",
            "treewidth",
            "Latin squares",
            "projective geometry",
        ],
        "abstract": (
            "We study the extent to which tensor products and ordinary symmetric powers determine "
            "whether a finite matroid is representable over a field or a division ring. We construct "
            "simple rank-three matroids with symmetric squares and no tensor squares. We show that "
            "prescribed squares of the components of the hypergraph of collinear triples have a greatest "
            "simultaneous extension. For connected inputs the least uniform treewidth of graphic tests "
            "for division-ring representability is three. Requiring each test product to admit a symmetric "
            "square gives a width-two criterion for representability over a field, also for disconnected "
            "inputs. We classify complete Latin square configurations admitting powers in all degrees. "
            "For the unmarked configurations arising from noncyclic elementary abelian groups, every "
            "infinite chain of ordinary symmetric powers is realized by one list of linear forms and the "
            "labelled chains are parametrized by prime ideals. We also establish rigidity for prime "
            "projective geometries, construct excluded minors at every admissible size in rank three and "
            "give obstructions to recovering iterated squares from ordinary powers. Whether the existence "
            "of all ordinary symmetric powers alone implies field representability remains open."
        ),
        "scope_note": (
            "Collected monograph (337 pp., 9 Parts, 63 Chapters) unifying five standalone HexagonMath "
            "preprints (S05 2612.10510v1 and the 4-paper Matroid Representability Quartet: 2612.12958v1, "
            "2612.12959v1, 2612.12964v1, 2612.12967v1) together with three monograph-exclusive parts "
            "(Parts IV, VII, and IX). Archived separately under monographs/matroid-representability/ "
            "and intentionally NOT double-counted in the 71 standalone papers or manifest.json."
        ),
        "provenance": (
            "OpenAI Codex (GPT-6.3) contributed substantially to developing the mathematical arguments, "
            "drafting and editing the text and proofs, conducting literature searches, and writing and "
            "running the 23 finite checks. The finite calculations do not mechanically validate every "
            "general proof; no external journal peer review or new formal proof is claimed."
        ),
        "companion_preprints": [
            {
                "short_id": "2612.10510",
                "version_id": "2612.10510v1",
                "code": "S05",
                "title": "Tensor products, symmetric squares, and matroid representability",
                "pages": 32,
                "monograph_parts": "Part I (Ch. 1–10)",
                "record_url": "https://hexagonmath.org/abs/2612.10510",
                "pdf_url": "https://hexagonmath.org/pdf/2612.10510v1",
                "source_url": "https://hexagonmath.org/src/2612.10510v1",
            },
            {
                "short_id": "2612.12958",
                "version_id": "2612.12958v1",
                "code": "01-Symmetric-Squares",
                "title": "Symmetric squares without tensor squares and amalgamation in rank three",
                "pages": 34,
                "monograph_parts": "Part II (Ch. 11–17)",
                "record_url": "https://hexagonmath.org/abs/2612.12958",
                "pdf_url": "https://hexagonmath.org/pdf/2612.12958v1",
                "source_url": "https://hexagonmath.org/src/2612.12958v1",
            },
            {
                "short_id": "2612.12964",
                "version_id": "2612.12964v1",
                "code": "02-Treewidth-Thresholds",
                "title": "Treewidth thresholds for graphic tests of matroid representability",
                "pages": 54,
                "monograph_parts": "Parts III (Ch. 18–23) & VIII (Ch. 51–53)",
                "record_url": "https://hexagonmath.org/abs/2612.12964",
                "pdf_url": "https://hexagonmath.org/pdf/2612.12964v1",
                "source_url": "https://hexagonmath.org/src/2612.12964v1",
            },
            {
                "short_id": "2612.12959",
                "version_id": "2612.12959v1",
                "code": "03-Latin-Square-Chains",
                "title": "Symmetric powers of Latin square matroids and the classification of infinite chains",
                "pages": 40,
                "monograph_parts": "Parts V (Ch. 31–32) & VI (Ch. 38–40)",
                "record_url": "https://hexagonmath.org/abs/2612.12959",
                "pdf_url": "https://hexagonmath.org/pdf/2612.12959v1",
                "source_url": "https://hexagonmath.org/src/2612.12959v1",
            },
            {
                "short_id": "2612.12967",
                "version_id": "2612.12967v1",
                "code": "05-Rank-Three-Excluded-Minors",
                "title": "Rank-three excluded minors for symmetric powers at every admissible size",
                "pages": 30,
                "monograph_parts": "Part V (Ch. 33–37)",
                "record_url": "https://hexagonmath.org/abs/2612.12967",
                "pdf_url": "https://hexagonmath.org/pdf/2612.12967v1",
                "source_url": "https://hexagonmath.org/src/2612.12967v1",
            },
        ],
        "part_structure": [
            {
                "part": "Part I",
                "chapters": "Ch. 1–10",
                "title": "Representation by product tests",
                "exclusive": False,
                "companions": [("S05 · 2612.10510v1", "https://hexagonmath.org/abs/2612.10510")],
                "summary": "Adapts Hexagon 2612.10510v1 (complete-graph products, square grids, non-Pappus separation, diamond factor).",
            },
            {
                "part": "Part II",
                "chapters": "Ch. 11–17",
                "title": "Symmetric and ordered products",
                "exclusive": False,
                "companions": [("2612.12958v1", "https://hexagonmath.org/abs/2612.12958")],
                "summary": "13- and 14-point symmetric squares without tensor squares; rank-six amalgamation and greatest simultaneous extensions.",
            },
            {
                "part": "Part III",
                "chapters": "Ch. 18–23",
                "title": "Graphic tests and their complexity",
                "exclusive": False,
                "companions": [("2612.12964v1", "https://hexagonmath.org/abs/2612.12964")],
                "summary": "Treewidth-3 skew and treewidth-2 symmetric-square field graphic tests, relative target-rank width, and sharp grid bounds.",
            },
            {
                "part": "Part IV",
                "chapters": "Ch. 24–30",
                "title": "From ordinary powers to iterated squares",
                "exclusive": True,
                "companions": [],
                "summary": "Monograph-exclusive: extracting products from one ordinary power, field recovery, arbitrary-contraction obstructions, and positive-characteristic weak order.",
            },
            {
                "part": "Part V",
                "chapters": "Ch. 31–37",
                "title": "Coordinates and finite obstructions",
                "exclusive": False,
                "companions": [
                    ("2612.12967v1", "https://hexagonmath.org/abs/2612.12967"),
                    ("2612.12959v1", "https://hexagonmath.org/abs/2612.12959"),
                ],
                "summary": "Grid interpolation, marked-vertex Latin square cyclicity (Ch. 31–32), Desargues involution, and rank-three excluded minors at every size n ≥ 9 (Ch. 33–37).",
            },
            {
                "part": "Part VI",
                "chapters": "Ch. 38–40",
                "title": "Complete nets without a vertex",
                "exclusive": False,
                "companions": [("2612.12959v1", "https://hexagonmath.org/abs/2612.12959")],
                "summary": "Unmarked complete Latin square classification (cyclic and elementary abelian), prime-ideal parametrization, and constructible topology homeomorphism.",
            },
            {
                "part": "Part VII",
                "chapters": "Ch. 41–50",
                "title": "Tropical realization and graded systems",
                "exclusive": True,
                "companions": [],
                "summary": "Monograph-exclusive: graded elimination, scalar commutation lifts, prime projective geometry rigidity & uniqueness, and single-rank-query standard-lift detection.",
            },
            {
                "part": "Part VIII",
                "chapters": "Ch. 51–53",
                "title": "Independent directions in a single degree",
                "exclusive": False,
                "companions": [("2612.12964v1", "https://hexagonmath.org/abs/2612.12964")],
                "summary": "Flag-of-flats splitting, two-triangle single-extension field criterion, and characteristic-locking restrictions.",
            },
            {
                "part": "Part IX",
                "chapters": "Ch. 54–63",
                "title": "Recovering coordinates from a product",
                "exclusive": True,
                "companions": [],
                "summary": "Monograph-exclusive: normalized coordinates, single-copy polynomial tests, uniform finite-field order bounds, disconnected configurations, normalized realization ring, and Ch. 63 Index & verification notes.",
            },
        ],
    }
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def tex_to_plain(raw: str) -> str:
    """Convert clean amsart/LaTeX abstract text into readable plain Unicode."""
    s = raw
    s = s.replace("~", " ")
    s = s.replace(r"\`e", "è").replace(r"\'e", "é").replace(r"\"o", "ö").replace(r"\"u", "ü")
    s = re.sub(r"\\(?:normalsize|small|large|emph)\b", "", s)
    bb_map = {"F": "𝔽", "R": "ℝ", "C": "ℂ", "Q": "ℚ", "Z": "ℤ", "N": "ℕ", "P": "ℙ", "E": "𝔼"}
    s = re.sub(r"\\mathbb\{([A-Z])\}", lambda m: bb_map.get(m.group(1), m.group(1)), s)
    s = re.sub(r"\\mathbb\s+([A-Z])(?![A-Za-z])", lambda m: bb_map.get(m.group(1), m.group(1)), s)
    # Protect escaped braces \{ and \} before stripping TeX group braces
    s = s.replace(r"\{", "\uE000").replace(r"\}", "\uE001")
    op_repl = [
        (r"\deg", " deg "),
        (r"\exp", " exp"),
        (r"\cos", " cos "),
        (r"\sin", " sin "),
        (r"\csc", " csc "),
        (r"\max", " max"),
        (r"\min", " min"),
        (r"\sup", " sup"),
        (r"\inf", " inf"),
        (r"\log", " log "),
        (r"\ln", " ln "),
    ]
    for k, v in op_repl:
        s = re.sub(re.escape(k) + r"(?![A-Za-z])", v, s)
    for _ in range(3):
        s = re.sub(r"\\(?:mathrm|operatorname|text|mathbf|mathcal|mathfrak)\{([^{}]*)\}", r"\1", s)
    repl = [
        (r"\varepsilon", "ε"),
        (r"\epsilon", "ε"),
        (r"\parallel", "∥"),
        (r"\subseteq", "⊆"),
        (r"\subset", "⊂"),
        (r"\lambda", "λ"),
        (r"\lfloor", "⌊"),
        (r"\rfloor", "⌋"),
        (r"\approx", "≈"),
        (r"\ldots", "…"),
        (r"\cdots", "⋯"),
        (r"\infty", "∞"),
        (r"\Gamma", "Γ"),
        (r"\Delta", "Δ"),
        (r"\Sigma", "Σ"),
        (r"\Theta", "Θ"),
        (r"\alpha", "α"),
        (r"\gamma", "γ"),
        (r"\delta", "δ"),
        (r"\kappa", "κ"),
        (r"\sigma", "σ"),
        (r"\oplus", "⊕"),
        (r"\times", "×"),
        (r"\prod", "∏"),
        (r"\circ", "∘"),
        (r"\ell", "ℓ"),
        (r"\eta", "η"),
        (r"\rho", "ρ"),
        (r"\neq", "≠"),
        (r"\ne", "≠"),
        (r"\mid", "|"),
        (r"\sim", " ∼ "),
        (r"\sum", "∑"),
        (r"\mu", "μ"),
        (r"\pi", "π"),
        (r"\pm", "±"),
        (r"\ge", "≥"),
        (r"\le", "≤"),
        (r"\in", "∈"),
        (r"\to", "→"),
        (r"\sr", "sr"),
        (r"\Q", "Q"),
        (r"\F", "𝔽"),
        (r"\|", "‖"),
        (r"\%", "%"),
        (r"\,", " "),
        (r"\;", " "),
        (r"\:", " "),
        (r"\!", ""),
        (r"\(", ""),
        (r"\)", ""),
    ]
    for k, v in repl:
        if k.startswith("\\") and len(k) > 1 and k[1].isalpha():
            s = re.sub(re.escape(k) + r"(?![A-Za-z])", v, s)
        else:
            s = s.replace(k, v)
    for _ in range(3):
        s = re.sub(r"\\(?:t|d)?frac\{([^{}]*)\}\{([^{}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\(?:t|d)?frac([0-9A-Za-z])([0-9A-Za-z])", r"\1/\2", s)
    s = re.sub(r"\\sqrt\{([^{}]*)\}", r"√(\1)", s)
    s = re.sub(r"\\sqrt\s*([0-9A-Za-zπ]+)", r"√\1", s)
    s = s.replace("---", "—").replace("--", "–").replace("``", '"').replace("''", '"').replace("$", "")
    s = re.sub(r"\^\{([^{}]*[/⊕\s][^{}]*)\}", lambda m: "^(" + m.group(1).strip() + ")", s)
    for _ in range(4):
        s = re.sub(r"\{([^{}]*)\}", r"\1", s)
    s = s.replace("\uE000", "{").replace("\uE001", "}")
    s = re.sub(r"\(([0-9A-Za-z]+)\)/\(([0-9A-Za-z]+)\)", r"\1/\2", s)
    s = re.sub(r"\(\s*([0-9A-Za-z]+)\s*\)", r"(\1)", s)
    s = re.sub(r"\b(log|ln|cos|sin|csc|deg)\s+_", r"\1_", s)
    s = re.sub(r"\b(log|ln|cos|sin|csc|exp|max|min)\s+\(", r"\1(", s)
    s = re.sub(r"\(\s+", "(", s)
    s = re.sub(r"\s+\)", ")", s)
    s = re.sub(r"⌊\s+", "⌊", s)
    s = re.sub(r"\s+⌋", "⌋", s)
    s = re.sub(r"\s+([,.;:!?])", r"\1", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def parse_date(tex_text: str) -> tuple[str, str]:
    """Return (ISO YYYY-MM-DD, Scholar YYYY/MM/DD) from \\date{...}."""
    m = re.search(r"\\date\{([^}]*)\}", tex_text)
    raw = m.group(1) if m else "December 27, 2026"
    m_date = re.search(
        r"(January|February|March|April|May|June|July|August|September|October|November|December)\s+(\d{1,2}),\s+(\d{4})",
        raw,
    )
    if m_date:
        parsed = dt.datetime.strptime(f"{m_date.group(1)} {m_date.group(2)} {m_date.group(3)}", "%B %d %Y")
        return parsed.strftime("%Y-%m-%d"), parsed.strftime("%Y/%m/%d")
    return "2026-12-27", "2026/12/27"


def extract_abstract(tex_text: str) -> str:
    m = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex_text, re.S)
    if not m:
        return ""
    return tex_to_plain(m.group(1))


def extract_scope_summary(scope_path: Path) -> str:
    if not scope_path.is_file():
        return ""
    lines = scope_path.read_text(encoding="utf-8", errors="replace").splitlines()
    paras: list[str] = []
    cur: list[str] = []
    for ln in lines:
        s = ln.strip()
        if not s or s.startswith("#") or s.startswith("|") or s.startswith("```"):
            if cur:
                paras.append(" ".join(cur))
                cur = []
            continue
        if s.startswith("- "):
            if cur:
                paras.append(" ".join(cur))
                cur = []
            paras.append(s[2:].strip())
            continue
        cur.append(s)
    if cur:
        paras.append(" ".join(cur))
    cleaned = [re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", p).replace("`", "") for p in paras if len(p) > 40]
    return " ".join(cleaned[:2])[:550]


def make_bibtex(item: dict[str, object]) -> str:
    key = f"Cui2026{item['id']}"
    year = str(item["date"])[:4]
    month = "dec"
    return (
        f"@misc{{{key},\n"
        f"  author = {{{AUTHOR}}},\n"
        f"  title  = {{{{{item['title']}}}}},\n"
        f"  year   = {{{year}}},\n"
        f"  month  = {{{month}}},\n"
        f"  note   = {{Working paper, {item['id']} v{item['version']} ({item['pages']} pp.), nfz/math}},\n"
        f"  url    = {{{item['page_url']}}}\n"
        f"}}"
    )


def make_hexagon_bibtex(hx: dict[str, object]) -> str:
    digits = re.sub(r"[^0-9]", "", str(hx["short_id"]))
    key = f"Cui2026Hex{digits}"
    year = str(hx["date"])[:4]
    return (
        f"@misc{{{key},\n"
        f"  author        = {{{AUTHOR}}},\n"
        f"  title         = {{{{{hx['title']}}}}},\n"
        f"  year          = {{{year}}},\n"
        f"  month         = {{dec}},\n"
        f"  eprint        = {{{hx['identifier']}}},\n"
        f"  archivePrefix = {{HexagonMath}},\n"
        f"  primaryClass  = {{{hx['subject']}}},\n"
        f"  note          = {{HexagonMath preprint {hx['version_id']} ({hx['pages']} pp.)}},\n"
        f"  url           = {{{hx['record_url']}}}\n"
        f"}}"
    )


def make_monograph_bibtex(mono: dict[str, object]) -> str:
    year = str(mono["date"])[:4]
    return (
        f"@book{{Cui2026MatroidMonograph,\n"
        f"  author    = {{{AUTHOR}}},\n"
        f"  title     = {{{{{mono['title']}}}}},\n"
        f"  year      = {{{year}}},\n"
        f"  month     = {{dec}},\n"
        f"  publisher = {{Independent collected preprint (nfz/math)}},\n"
        f"  note      = {{Collected monograph ({mono['pages']} pp., {mono['parts']} parts, {mono['chapters']} chapters; not double-counted in the standalone papers)}},\n"
        f"  url       = {{{mono['page_url']}}}\n"
        f"}}"
    )


COMMON_CSS = """
:root {
  --bg: #ffffff;
  --fg: #14181f;
  --muted: #525d6d;
  --border: #dfe4ec;
  --card: #f8fafc;
  --accent: #1449a8;
  --accent-soft: #eef4ff;
  --lean-bg: #ecfdf3;
  --lean-fg: #067647;
  --feat-bg: #fff7ed;
  --feat-fg: #b45309;
  --matroid-bg: #eefbf8;
  --matroid-fg: #0f766e;
  --code-bg: #f1f5f9;
}
* { box-sizing: border-box; }
body {
  margin: 0;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
  color: var(--fg);
  background: var(--bg);
  line-height: 1.6;
}
.wrap { max-width: 1020px; margin: 0 auto; padding: 32px 20px 64px; }
a { color: var(--accent); text-decoration: none; }
a:hover { text-decoration: underline; }
header { border-bottom: 1px solid var(--border); padding-bottom: 20px; margin-bottom: 28px; }
h1 { margin: 0 0 8px; font-size: 1.9rem; line-height: 1.25; letter-spacing: -0.015em; }
h2 { margin: 32px 0 12px; font-size: 1.25rem; border-bottom: 1px solid var(--border); padding-bottom: 6px; }
h3.subhead { margin: 22px 0 10px; font-size: 1.02rem; color: var(--muted); font-weight: 600; }
.sub { color: var(--muted); margin: 0 0 14px; font-size: 0.98rem; }
.nav-links { display: flex; flex-wrap: wrap; gap: 10px 16px; font-size: 0.92rem; }
.badge {
  display: inline-block;
  font-size: 0.78rem;
  font-weight: 600;
  padding: 2px 8px;
  border-radius: 999px;
  background: var(--accent-soft);
  color: var(--accent);
  margin: 0 5px 4px 0;
}
.badge-muted { background: var(--code-bg); color: var(--muted); }
.badge-lean { background: var(--lean-bg); color: var(--lean-fg); }
.badge-feat { background: var(--feat-bg); color: var(--feat-fg); }
.badge-matroid { background: var(--matroid-bg); color: var(--matroid-fg); }
.monograph-showcase {
  background: linear-gradient(180deg, #f5fcfa 0%, #ffffff 100%);
  border: 1px solid #bfe3dc;
  border-left: 4px solid var(--matroid-fg);
  border-radius: 8px;
  padding: 18px 20px;
  margin: 18px 0 22px;
}
.monograph-showcase h2 {
  margin: 6px 0 6px;
  font-size: 1.18rem;
  border-bottom: none;
  padding-bottom: 0;
}
.part-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 0.89rem;
  margin: 12px 0 20px;
}
.part-table th, .part-table td {
  border: 1px solid var(--border);
  padding: 8px 10px;
  text-align: left;
  vertical-align: top;
}
.part-table th {
  background: var(--card);
  font-weight: 600;
}
.controls { display: flex; flex-wrap: wrap; gap: 8px 10px; margin: 20px 0 12px; }
.controls input {
  flex: 1 1 300px;
  padding: 9px 12px;
  border: 1px solid var(--border);
  border-radius: 6px;
  font-size: 0.95rem;
}
.controls button {
  padding: 8px 13px;
  border: 1px solid var(--border);
  border-radius: 6px;
  background: var(--bg);
  color: var(--fg);
  cursor: pointer;
  font-size: 0.88rem;
}
.controls button.active { background: var(--accent); color: #fff; border-color: var(--accent); }
.filter-status { font-size: 0.86rem; color: var(--muted); margin: 0 0 18px; }
.paper-card {
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 16px 18px;
  margin-bottom: 14px;
  background: var(--bg);
}
.paper-card h3 { margin: 6px 0 8px; font-size: 1.07rem; line-height: 1.35; }
.paper-meta { font-size: 0.85rem; color: var(--muted); margin-bottom: 6px; }
.paper-abs { font-size: 0.93rem; color: #242b35; margin: 0 0 10px; }
.paper-links { font-size: 0.87rem; display: flex; flex-wrap: wrap; gap: 8px 14px; }
.tag-row { margin: 0 0 8px; }
.btn-row { display: flex; flex-wrap: wrap; gap: 10px; margin: 18px 0 24px; }
.btn {
  display: inline-block;
  padding: 8px 14px;
  border-radius: 6px;
  border: 1px solid var(--border);
  font-size: 0.9rem;
  font-weight: 500;
  background: var(--card);
}
.btn-primary { background: var(--accent); color: #fff; border-color: var(--accent); }
.btn-primary:hover { text-decoration: none; opacity: 0.92; }
.box {
  background: var(--card);
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 16px 18px;
  margin: 16px 0;
}
.kw {
  display: inline-block;
  font-size: 0.8rem;
  background: var(--code-bg);
  color: var(--muted);
  padding: 2px 7px;
  border-radius: 4px;
  margin: 0 5px 5px 0;
}
pre {
  background: var(--code-bg);
  padding: 12px 14px;
  border-radius: 6px;
  overflow-x: auto;
  font-size: 0.85rem;
  line-height: 1.45;
}
footer {
  margin-top: 48px;
  padding-top: 16px;
  border-top: 1px solid var(--border);
  font-size: 0.85rem;
  color: var(--muted);
}
"""


def build() -> None:
    entries = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    hexagon_entries = json.loads((ROOT / "hexagon_papers.json").read_text(encoding="utf-8"))
    hexagon_only = [h for h in hexagon_entries if not h.get("github_counterpart")]

    unique_paper_count = len(entries) + len(hexagon_only)
    github_total_pages = sum(int(e["pages"]) for e in entries)
    hexagon_total_pages = sum(int(h["pages"]) for h in hexagon_entries)
    unique_total_pages = github_total_pages + sum(int(h["pages"]) for h in hexagon_only)

    if DOCS.exists():
        shutil.rmtree(DOCS)
    DOCS.mkdir(parents=True)
    (DOCS / ".nojekyll").write_text("", encoding="utf-8")

    records: list[dict[str, object]] = []
    for e in entries:
        pid = e["id"]
        slug = e["slug"]
        pdir = ROOT / e["path"]
        tex_path = ROOT / e["tex"]
        pdf_src = ROOT / e["pdf"]
        tex_text = tex_path.read_text(encoding="utf-8", errors="replace")

        iso_date, scholar_date = parse_date(tex_text)
        abstract = extract_abstract(tex_text)
        scope_summary = extract_scope_summary(pdir / "SCOPE.md")
        extra = EXTRA_META.get(pid, {})
        keywords = list(extra.get("keywords", []))
        anchors = list(extra.get("anchors", []))
        subject = str(extra.get("subject", "Mathematics"))
        hexagon_id = extra.get("hexagon_id")
        hexagon_url = extra.get("hexagon_url")
        lean_zip_rel = extra.get("lean_zip")
        lean_scope_rel = extra.get("lean_scope")
        lean_note = extra.get("lean_note")
        has_lean = bool(lean_zip_rel and (pdir / str(lean_zip_rel)).is_file())

        out_dir = DOCS / "papers" / slug
        out_dir.mkdir(parents=True, exist_ok=True)
        pdf_name = pdf_src.name
        shutil.copyfile(pdf_src, out_dir / pdf_name)

        extra_pdf_links: list[tuple[str, str]] = []
        for rel_extra in extra.get("extra_pdfs", []):
            src_extra = pdir / rel_extra
            if src_extra.is_file():
                shutil.copyfile(src_extra, out_dir / src_extra.name)
                extra_pdf_links.append((src_extra.name, f"{SITE_URL}/papers/{slug}/{src_extra.name}"))

        page_url = f"{SITE_URL}/papers/{slug}/"
        pdf_url = f"{SITE_URL}/papers/{slug}/{pdf_name}"
        github_dir = f"{REPO_URL}/tree/main/{e['path']}"
        github_tex = f"{REPO_URL}/blob/main/{e['tex']}"
        github_scope = f"{REPO_URL}/blob/main/{e['path']}/SCOPE.md"
        github_rev = f"{REPO_URL}/blob/main/{e['path']}/REVISION.md" if (pdir / "REVISION.md").is_file() else None
        github_check = f"{REPO_URL}/blob/main/{e['path']}/{e['verifier']}"
        github_lean_zip = f"{REPO_URL}/blob/main/{e['path']}/{lean_zip_rel}" if has_lean else None
        github_lean_scope = (
            f"{REPO_URL}/blob/main/{e['path']}/{lean_scope_rel}"
            if (lean_scope_rel and (pdir / str(lean_scope_rel)).is_file())
            else None
        )

        rec: dict[str, object] = {
            "id": pid,
            "track": e["track"],
            "slug": slug,
            "title": e["title"],
            "author": AUTHOR,
            "version": e["version"],
            "pages": e["pages"],
            "date": iso_date,
            "scholar_date": scholar_date,
            "subject": subject,
            "keywords": keywords,
            "anchors": [{"label": lbl, "url": u} for lbl, u in anchors],
            "abstract": abstract,
            "scope_summary": scope_summary,
            "page_url": page_url,
            "pdf_url": pdf_url,
            "pdf_filename": pdf_name,
            "extra_pdfs": [{"filename": fn, "url": u} for fn, u in extra_pdf_links],
            "github_dir": github_dir,
            "github_tex": github_tex,
            "github_scope": github_scope,
            "github_revision": github_rev,
            "github_verifier": github_check,
            "hexagon_id": hexagon_id,
            "hexagon_url": hexagon_url,
            "has_lean": has_lean,
            "lean_note": lean_note if has_lean else None,
            "github_lean_zip": github_lean_zip,
            "github_lean_scope": github_lean_scope,
            "featured": pid in GITHUB_FEATURED_IDS,
            "pdf_sha256": e["pdf_sha256"],
            "tex_sha256": e["tex_sha256"],
            "verify_command": f"python3 -I -B verify_all.py --paper {pid}",
            "peer_reviewed": False,
        }
        rec["bibtex"] = make_bibtex(rec)
        records.append(rec)

        # Render per-paper landing page
        desc_meta = (abstract[:290].rsplit(" ", 1)[0] + "...") if len(abstract) > 295 else abstract
        json_ld: dict[str, object] = {
            "@context": "https://schema.org",
            "@type": "ScholarlyArticle",
            "headline": rec["title"],
            "name": rec["title"],
            "author": {"@type": "Person", "name": AUTHOR},
            "datePublished": iso_date,
            "dateModified": iso_date,
            "inLanguage": "en",
            "description": abstract,
            "keywords": ", ".join(keywords),
            "url": page_url,
            "encoding": {
                "@type": "MediaObject",
                "encodingFormat": "application/pdf",
                "contentUrl": pdf_url,
            },
            "isPartOf": {
                "@type": "Collection",
                "name": "nfz/math: Unified Mathematical Research Portal",
                "url": f"{SITE_URL}/",
            },
            "license": "https://creativecommons.org/licenses/by/4.0/",
        }
        if anchors:
            json_ld["citation"] = [u for _, u in anchors]
        if hexagon_url:
            json_ld["sameAs"] = str(hexagon_url)

        kw_html = "".join(f'<span class="kw">{html.escape(k)}</span>' for k in keywords)
        anchor_html = ""
        if anchors:
            items = "".join(
                f'<li><a href="{html.escape(u)}" rel="noopener">{html.escape(lbl)}</a></li>'
                for lbl, u in anchors
            )
            anchor_html = f"<h2>Related Work &amp; Open Problem Anchors</h2><ul>{items}</ul>"

        extra_btns = "".join(
            f'<a class="btn" href="{html.escape(fn)}">Reading Copy PDF ({html.escape(fn)})</a>'
            for fn, _ in extra_pdf_links
        )
        rev_btn = f'<a class="btn" href="{html.escape(github_rev)}">Revision Notes</a>' if github_rev else ""
        hex_btn = (
            f'<a class="btn" href="{html.escape(str(hexagon_url))}" rel="noopener">HexagonMath ({html.escape(str(hexagon_id))})</a>'
            if hexagon_url
            else ""
        )
        lean_btn = (
            f'<a class="btn" href="{html.escape(str(github_lean_zip))}">Lean 4 Archive (lean-verification.zip)</a>'
            if github_lean_zip
            else ""
        )
        lean_scope_btn = (
            f'<a class="btn" href="{html.escape(str(github_lean_scope))}">Lean Scope</a>'
            if github_lean_scope
            else ""
        )
        lean_badge = '<span class="badge badge-lean">Lean 4 Verified</span>' if has_lean else ""
        lean_box_line = (
            f"<p><strong>Lean 4 formalization:</strong> {html.escape(str(lean_note))}</p>"
            if (has_lean and lean_note)
            else ""
        )

        track_label = "Track I · Tensor Subrank & ATG" if e["track"] == "atg" else "Track II · Core Mathematics & Certificates"
        paper_html = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{html.escape(e['title'])} — {AUTHOR} (nfz/math)</title>
  <meta name="description" content="{html.escape(desc_meta)}">
  <meta name="keywords" content="{html.escape(', '.join(keywords))}">
  <meta name="author" content="{AUTHOR}">
  <link rel="canonical" href="{html.escape(page_url)}">
  <meta name="citation_title" content="{html.escape(e['title'])}">
  <meta name="citation_author" content="{AUTHOR_CITE}">
  <meta name="citation_publication_date" content="{scholar_date}">
  <meta name="citation_online_date" content="{scholar_date}">
  <meta name="citation_pdf_url" content="{html.escape(pdf_url)}">
  <meta name="citation_abstract_html_url" content="{html.escape(page_url)}">
  <meta name="citation_language" content="en">
  <meta name="citation_technical_report_institution" content="Independent working paper (nfz/math)">
  <meta name="citation_technical_report_number" content="{html.escape(pid)} v{html.escape(str(e['version']))}">
  <meta name="citation_keywords" content="{html.escape('; '.join(keywords))}">
  <meta property="og:type" content="article">
  <meta property="og:title" content="{html.escape(e['title'])}">
  <meta property="og:description" content="{html.escape(desc_meta)}">
  <meta property="og:url" content="{html.escape(page_url)}">
  <meta name="twitter:card" content="summary">
  <meta name="twitter:title" content="{html.escape(e['title'])}">
  <meta name="twitter:description" content="{html.escape(desc_meta)}">
  <script type="application/ld+json">{json.dumps(json_ld, ensure_ascii=False)}</script>
  <style>{COMMON_CSS}</style>
</head>
<body>
  <div class="wrap">
    <header>
      <div class="nav-links" style="margin-bottom:12px;">
        <a href="../../">&larr; All {unique_paper_count} Papers (nfz/math)</a>
        <a href="{html.escape(github_dir)}">GitHub Directory</a>
        <a href="../../papers.json">papers.json</a>
      </div>
      <div>
        <span class="badge">{html.escape(pid)} · v{html.escape(str(e['version']))}</span>
        <span class="badge badge-muted">{e['pages']} pages</span>
        <span class="badge badge-muted">{html.escape(iso_date)}</span>
        <span class="badge badge-muted">{html.escape(track_label)}</span>
        {lean_badge}
      </div>
      <h1 style="margin-top:10px;">{html.escape(e['title'])}</h1>
      <p class="sub"><strong>{AUTHOR}</strong> &middot; {html.escape(subject)}</p>
      <div class="btn-row">
        <a class="btn btn-primary" href="{html.escape(pdf_name)}">Download PDF ({html.escape(pdf_name)})</a>
        {extra_btns}
        {hex_btn}
        {lean_btn}
        {lean_scope_btn}
        <a class="btn" href="{html.escape(github_tex)}">LaTeX Source</a>
        <a class="btn" href="{html.escape(github_scope)}">Scope &amp; Limits</a>
        {rev_btn}
        <a class="btn" href="{html.escape(github_check)}">Verification Suite</a>
      </div>
    </header>

    <main>
      <h2>Abstract</h2>
      <p>{html.escape(abstract)}</p>

      <div style="margin: 14px 0 20px;">{kw_html}</div>

      {anchor_html}

      <h2>Scope &amp; Verification Status</h2>
      <div class="box">
        <p style="margin-top:0;"><strong>Working paper notice:</strong> This manuscript has not undergone external journal peer review, and no exhaustive global priority claim is made. Exploration, drafting, and verification scripts were produced with AI assistance under author supervision.</p>
        {lean_box_line}
        <p>{html.escape(scope_summary)}</p>
        <p style="margin-bottom:0;"><strong>Reproduce finite checks (Python 3.9+, stdlib only):</strong></p>
        <pre><code>git clone {REPO_URL}.git
cd math
python3 -I -B verify_all.py --paper {html.escape(pid)}</code></pre>
        <p style="font-size:0.84rem;color:var(--muted);margin-bottom:0;">
          PDF SHA-256: <code>{html.escape(e['pdf_sha256'])}</code><br>
          TeX SHA-256: <code>{html.escape(e['tex_sha256'])}</code>
        </p>
      </div>

      <h2>BibTeX</h2>
      <pre><code>{html.escape(str(rec['bibtex']))}</code></pre>
    </main>

    <footer>
      <p>Paper text &amp; PDF: <a href="{REPO_URL}/blob/main/LICENSE-PAPER">CC BY 4.0</a> &middot; Verification code: <a href="{REPO_URL}/blob/main/LICENSE">Apache 2.0</a> &middot; Archive DOI: <a href="{ZENODO_URL}">10.5281/zenodo.25680005</a></p>
    </footer>
  </div>
</body>
</html>
"""
        (out_dir / "index.html").write_text(paper_html, encoding="utf-8")

    # Build Collected Monograph archive pages & records (not double-counted in the 71 papers)
    monograph_records: list[dict[str, object]] = []
    for spec in MONOGRAPH_SPECS:
        slug = str(spec["slug"])
        mdir_src = ROOT / str(spec["dir_rel"])
        pdf_src = mdir_src / str(spec["pdf_filename"])
        src_zip_path = mdir_src / str(spec["source_zip_filename"])
        assert pdf_src.is_file(), f"Missing monograph PDF: {pdf_src}"
        assert src_zip_path.is_file(), f"Missing monograph source ZIP: {src_zip_path}"

        out_mdir = DOCS / "monographs" / slug
        out_mdir.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(pdf_src, out_mdir / str(spec["pdf_filename"]))

        pdf_sha = sha256_file(pdf_src)
        src_zip_sha = sha256_file(src_zip_path)
        page_url = f"{SITE_URL}/monographs/{slug}/"
        pdf_url = f"{SITE_URL}/monographs/{slug}/{spec['pdf_filename']}"
        github_dir = f"{REPO_URL}/tree/main/{spec['dir_rel']}"
        github_source_zip = f"{REPO_URL}/blob/main/{spec['dir_rel']}/{spec['source_zip_filename']}"
        github_readme = f"{REPO_URL}/blob/main/{spec['dir_rel']}/README.md"
        github_sha = f"{REPO_URL}/blob/main/{spec['dir_rel']}/SHA256SUMS"

        mrec: dict[str, object] = {
            "id": spec["id"],
            "slug": slug,
            "title": spec["title"],
            "subtitle": spec["subtitle"],
            "author": AUTHOR,
            "pages": spec["pages"],
            "parts": spec["parts"],
            "chapters": spec["chapters"],
            "finite_checks": spec["finite_checks"],
            "date": spec["date"],
            "scholar_date": spec["scholar_date"],
            "subject": spec["subject"],
            "primary_class": spec["primary_class"],
            "msc_codes": list(spec["msc_codes"]),
            "keywords": list(spec["keywords"]),
            "abstract": spec["abstract"],
            "scope_note": spec["scope_note"],
            "provenance": spec["provenance"],
            "page_url": page_url,
            "pdf_url": pdf_url,
            "pdf_filename": spec["pdf_filename"],
            "source_zip_filename": spec["source_zip_filename"],
            "github_dir": github_dir,
            "github_source_zip": github_source_zip,
            "github_readme": github_readme,
            "github_sha256sums": github_sha,
            "pdf_sha256": pdf_sha,
            "source_zip_sha256": src_zip_sha,
            "companion_preprints": list(spec["companion_preprints"]),
            "companion_hexagon_ids": [c["short_id"] for c in spec["companion_preprints"]],
            "double_counted_in_papers": False,
            "peer_reviewed": False,
        }
        mrec["bibtex"] = make_monograph_bibtex(mrec)
        monograph_records.append(mrec)

        desc_meta = (
            f"337-page collected monograph by {AUTHOR} ({spec['parts']} parts, {spec['chapters']} chapters) "
            f"on matroid representability through tensor products and ordinary symmetric powers, uniting five "
            f"HexagonMath preprints with three monograph-exclusive parts and 23 finite verification tasks."
        )
        mono_ld: dict[str, object] = {
            "@context": "https://schema.org",
            "@type": "Book",
            "name": mrec["title"],
            "alternateName": mrec["subtitle"],
            "author": {"@type": "Person", "name": AUTHOR},
            "datePublished": mrec["date"],
            "inLanguage": "en",
            "numberOfPages": mrec["pages"],
            "description": mrec["abstract"],
            "keywords": ", ".join(mrec["keywords"]),
            "url": page_url,
            "encoding": {
                "@type": "MediaObject",
                "encodingFormat": "application/pdf",
                "contentUrl": pdf_url,
            },
            "isPartOf": {
                "@type": "Collection",
                "name": "nfz/math: Unified Mathematical Research Portal",
                "url": f"{SITE_URL}/",
            },
            "license": "https://creativecommons.org/licenses/by/4.0/",
        }

        part_rows = []
        for pinfo in spec["part_structure"]:
            if pinfo["exclusive"]:
                comp_cell = '<span class="badge badge-matroid">Monograph-exclusive</span>'
            else:
                comp_cell = " · ".join(
                    f'<a href="{html.escape(u)}" rel="noopener">{html.escape(lbl)}</a>'
                    for lbl, u in pinfo["companions"]
                )
            part_rows.append(
                f"<tr>"
                f"<td><strong>{html.escape(pinfo['part'])}</strong><br><span style=\"color:var(--muted);font-size:0.82rem;\">{html.escape(pinfo['chapters'])}</span></td>"
                f"<td><strong>{html.escape(pinfo['title'])}</strong><br><span style=\"color:var(--muted);\">{html.escape(pinfo['summary'])}</span></td>"
                f"<td>{comp_cell}</td>"
                f"</tr>"
            )

        companion_items = []
        for cp in spec["companion_preprints"]:
            companion_items.append(
                f'<li><strong><a href="{html.escape(cp["record_url"])}" rel="noopener">hexagon:{html.escape(cp["version_id"])}</a></strong> '
                f'({cp["pages"]} pp. · {html.escape(cp["monograph_parts"])}): {html.escape(cp["title"])} '
                f'[ <a href="{html.escape(cp["pdf_url"])}" rel="noopener">PDF</a> · '
                f'<a href="{html.escape(cp["source_url"])}" rel="noopener">Source</a> ]</li>'
            )

        kw_html = "".join(f'<span class="kw">{html.escape(k)}</span>' for k in mrec["keywords"])
        msc_html = ", ".join(mrec["msc_codes"])
        mono_html = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{html.escape(str(mrec['title']))} — Collected Monograph by {AUTHOR} (nfz/math)</title>
  <meta name="description" content="{html.escape(desc_meta)}">
  <meta name="keywords" content="{html.escape(', '.join(mrec['keywords']))}">
  <meta name="author" content="{AUTHOR}">
  <link rel="canonical" href="{html.escape(page_url)}">
  <meta name="citation_title" content="{html.escape(str(mrec['title']))}">
  <meta name="citation_author" content="{AUTHOR_CITE}">
  <meta name="citation_publication_date" content="{mrec['scholar_date']}">
  <meta name="citation_online_date" content="{mrec['scholar_date']}">
  <meta name="citation_pdf_url" content="{html.escape(pdf_url)}">
  <meta name="citation_abstract_html_url" content="{html.escape(page_url)}">
  <meta name="citation_language" content="en">
  <meta name="citation_keywords" content="{html.escape('; '.join(mrec['keywords']))}">
  <meta property="og:type" content="book">
  <meta property="og:title" content="{html.escape(str(mrec['title']))} ({mrec['pages']} pp. Collected Monograph)">
  <meta property="og:description" content="{html.escape(desc_meta)}">
  <meta property="og:url" content="{html.escape(page_url)}">
  <meta name="twitter:card" content="summary">
  <meta name="twitter:title" content="{html.escape(str(mrec['title']))}">
  <meta name="twitter:description" content="{html.escape(desc_meta)}">
  <script type="application/ld+json">{json.dumps(mono_ld, ensure_ascii=False)}</script>
  <style>{COMMON_CSS}</style>
</head>
<body>
  <div class="wrap">
    <header>
      <div class="nav-links" style="margin-bottom:12px;">
        <a href="../../">&larr; All {unique_paper_count} Papers (nfz/math)</a>
        <a href="{html.escape(github_dir)}">GitHub Monograph Archive</a>
        <a href="../../papers.json">papers.json</a>
      </div>
      <div>
        <span class="badge badge-matroid">Collected Monograph</span>
        <span class="badge badge-muted">{mrec['pages']} pages</span>
        <span class="badge badge-muted">{mrec['parts']} Parts &middot; {mrec['chapters']} Chapters</span>
        <span class="badge badge-muted">{html.escape(str(mrec['date']))}</span>
        <span class="badge badge-muted">{html.escape(str(mrec['primary_class']))}</span>
      </div>
      <h1 style="margin-top:10px;">{html.escape(str(mrec['title']))}</h1>
      <p class="sub"><em>{html.escape(str(mrec['subtitle']))}</em> &middot; <strong>{AUTHOR}</strong> &middot; MSC2020: {html.escape(msc_html)}</p>
      <div class="btn-row">
        <a class="btn btn-primary" href="{html.escape(str(mrec['pdf_filename']))}">Download Collected PDF ({mrec['pages']} pp.)</a>
        <a class="btn" href="{html.escape(github_source_zip)}">Download Source ZIP + anc/ (GitHub)</a>
        <a class="btn" href="{html.escape(github_readme)}">Full 63-Chapter README</a>
        <a class="btn" href="{html.escape(github_sha)}">SHA256SUMS</a>
      </div>
    </header>

    <main>
      <div class="box" style="margin-top:0;border-left:4px solid var(--matroid-fg);">
        <p style="margin:0;font-size:0.92rem;"><strong>Collected-edition scope &amp; non-double-counting notice:</strong> {html.escape(str(mrec['scope_note']))}</p>
      </div>

      <h2>Abstract</h2>
      <p>{html.escape(str(mrec['abstract']))}</p>
      <div style="margin: 14px 0 20px;">{kw_html}</div>

      <h2>9-Part / 63-Chapter Structure</h2>
      <table class="part-table">
        <thead>
          <tr><th style="width:15%;">Part</th><th>Topics &amp; Scope</th><th style="width:26%;">Companion Preprint</th></tr>
        </thead>
        <tbody>
          {''.join(part_rows)}
        </tbody>
      </table>

      <h2>Companion HexagonMath Preprints (5 Papers)</h2>
      <ul>
        {''.join(companion_items)}
      </ul>

      <h2>Finite Verification &amp; AI Provenance</h2>
      <div class="box">
        <p style="margin-top:0;"><strong>Provenance &amp; review notice:</strong> {html.escape(str(mrec['provenance']))}</p>
        <p style="margin-bottom:6px;"><strong>Reproduce all {mrec['finite_checks']} finite verification tasks (Python 3.11+, stdlib only, assertions enabled):</strong></p>
        <pre><code>git clone {REPO_URL}.git
cd math/{html.escape(str(spec['dir_rel']))}
shasum -a 256 -c SHA256SUMS
unzip {html.escape(str(mrec['source_zip_filename']))} -d matroid-monograph-src
cd matroid-monograph-src
python3 anc/run.py</code></pre>
        <p style="font-size:0.84rem;color:var(--muted);margin-bottom:0;">
          PDF SHA-256: <code>{html.escape(pdf_sha)}</code><br>
          Source ZIP SHA-256: <code>{html.escape(src_zip_sha)}</code>
        </p>
      </div>

      <h2>BibTeX</h2>
      <pre><code>{html.escape(str(mrec['bibtex']))}</code></pre>
    </main>

    <footer>
      <p>Monograph text &amp; PDF: <a href="{REPO_URL}/blob/main/LICENSE-PAPER">CC BY 4.0</a> &middot; Verification scripts (<code>anc/</code>): <a href="{REPO_URL}/blob/main/LICENSE">Apache 2.0</a> &middot; Archive DOI: <a href="{ZENODO_URL}">10.5281/zenodo.25680005</a></p>
    </footer>
  </div>
</body>
</html>
"""
        (out_mdir / "index.html").write_text(mono_html, encoding="utf-8")

    # Compute unified stats
    gh_lean_count = sum(1 for r in records if r["has_lean"])
    hx_only_lean_count = sum(1 for h in hexagon_only if h["has_lean"])
    unique_lean_count = gh_lean_count + hx_only_lean_count
    gh_featured_count = sum(1 for r in records if r["featured"])
    hx_only_featured_count = sum(1 for h in hexagon_only if h["featured"])
    unique_featured_count = gh_featured_count + hx_only_featured_count
    monograph_total_pages = sum(int(m["pages"]) for m in monograph_records)

    # Write papers.json (backward compatible: `papers` = 23 GitHub works + `hexagon_papers` = all 49 Hexagon works + `monographs` = 1)
    catalog_json = {
        "repository": REPO_URL,
        "site": f"{SITE_URL}/",
        "author": AUTHOR,
        "zenodo_concept_doi": "10.5281/zenodo.25680005",
        "generated_at": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "paper_count": len(records),
        "total_pages": github_total_pages,
        "unique_paper_count": unique_paper_count,
        "github_paper_count": len(records),
        "hexagon_paper_count": len(hexagon_entries),
        "monograph_count": len(monograph_records),
        "monograph_total_pages": monograph_total_pages,
        "unique_total_pages": unique_total_pages,
        "github_total_pages": github_total_pages,
        "hexagon_total_pages": hexagon_total_pages,
        "lean_paper_count": unique_lean_count,
        "featured_paper_count": unique_featured_count,
        "papers": records,
        "hexagon_papers": hexagon_entries,
        "monographs": monograph_records,
    }
    (DOCS / "papers.json").write_text(json.dumps(catalog_json, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Write references.bib (all 71 unique papers + 1 collected monograph = 72 entries)
    bib_entries = (
        [str(r["bibtex"]) for r in records]
        + [make_hexagon_bibtex(h) for h in hexagon_only]
        + [str(m["bibtex"]) for m in monograph_records]
    )
    (DOCS / "references.bib").write_text("\n\n".join(bib_entries) + "\n", encoding="utf-8")

    # Write feed.atom (all 71 unique papers + 1 collected monograph)
    all_dates = (
        [str(r["date"]) for r in records]
        + [str(h["date"]) for h in hexagon_only]
        + [str(m["date"]) for m in monograph_records]
    )
    latest_date = max(all_dates)
    updated_iso = latest_date + "T00:00:00Z"
    atom_entries = []
    for r in records:
        atom_entries.append(
            f"""  <entry>
    <id>{xml_escape(str(r['page_url']))}</id>
    <title>{xml_escape(f"[{r['id']} v{r['version']}] {r['title']}")}</title>
    <link href="{xml_escape(str(r['page_url']))}" rel="alternate" type="text/html"/>
    <link href="{xml_escape(str(r['pdf_url']))}" rel="related" type="application/pdf"/>
    <updated>{r['date']}T00:00:00Z</updated>
    <author><name>{AUTHOR}</name></author>
    <summary type="text">{xml_escape(str(r['abstract']))}</summary>
  </entry>"""
        )
    for h in hexagon_only:
        atom_entries.append(
            f"""  <entry>
    <id>{xml_escape(str(h['record_url']))}</id>
    <title>{xml_escape(f"[{h['identifier']}] {h['title']}")}</title>
    <link href="{xml_escape(str(h['record_url']))}" rel="alternate" type="text/html"/>
    <link href="{xml_escape(str(h['pdf_url']))}" rel="related" type="application/pdf"/>
    <updated>{h['date']}T00:00:00Z</updated>
    <author><name>{AUTHOR}</name></author>
    <summary type="text">{xml_escape(str(h['abstract']))}</summary>
  </entry>"""
        )
    for m in monograph_records:
        atom_entries.append(
            f"""  <entry>
    <id>{xml_escape(str(m['page_url']))}</id>
    <title>{xml_escape(f"[Monograph · {m['pages']} pp.] {m['title']}")}</title>
    <link href="{xml_escape(str(m['page_url']))}" rel="alternate" type="text/html"/>
    <link href="{xml_escape(str(m['pdf_url']))}" rel="related" type="application/pdf"/>
    <updated>{m['date']}T00:00:00Z</updated>
    <author><name>{AUTHOR}</name></author>
    <summary type="text">{xml_escape(str(m['abstract']))}</summary>
  </entry>"""
        )
    atom_xml = f"""<?xml version="1.0" encoding="utf-8"?>
<feed xmlns="http://www.w3.org/2005/Atom">
  <id>{SITE_URL}/feed.atom</id>
  <title>nfz/math — Unified Mathematical Research Portal by {AUTHOR}</title>
  <subtitle>{unique_paper_count} unique papers ({unique_total_pages} pages) plus {len(monograph_records)} collected monograph ({monograph_total_pages} pages): {len(records)} GitHub working papers and {len(hexagon_entries)} HexagonMath published preprints with Lean 4 formalizations and reproducible verification suites.</subtitle>
  <link href="{SITE_URL}/feed.atom" rel="self" type="application/atom+xml"/>
  <link href="{SITE_URL}/" rel="alternate" type="text/html"/>
  <updated>{updated_iso}</updated>
  <author><name>{AUTHOR}</name></author>
{chr(10).join(atom_entries)}
</feed>
"""
    (DOCS / "feed.atom").write_text(atom_xml, encoding="utf-8")

    # Write sitemap.xml (same-origin GitHub Pages URLs only)
    sitemap_urls = [
        (f"{SITE_URL}/", latest_date, "1.0"),
        (f"{SITE_URL}/papers.json", latest_date, "0.8"),
        (f"{SITE_URL}/references.bib", latest_date, "0.7"),
        (f"{SITE_URL}/feed.atom", latest_date, "0.6"),
    ]
    for m in monograph_records:
        sitemap_urls.append((str(m["page_url"]), str(m["date"]), "0.9"))
        sitemap_urls.append((str(m["pdf_url"]), str(m["date"]), "0.8"))
    for r in records:
        sitemap_urls.append((str(r["page_url"]), str(r["date"]), "0.9"))
        sitemap_urls.append((str(r["pdf_url"]), str(r["date"]), "0.8"))
    url_xml = "\n".join(
        f"  <url><loc>{xml_escape(u)}</loc><lastmod>{d}</lastmod><priority>{p}</priority></url>"
        for u, d, p in sitemap_urls
    )
    sitemap_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">
{url_xml}
</urlset>
"""
    (DOCS / "sitemap.xml").write_text(sitemap_xml, encoding="utf-8")

    # Write robots.txt
    robots_txt = f"User-agent: *\nAllow: /\n\nSitemap: {SITE_URL}/sitemap.xml\n"
    (DOCS / "robots.txt").write_text(robots_txt, encoding="utf-8")

    # Render index.html
    track1 = [r for r in records if r["track"] == "atg"]
    track2 = [r for r in records if r["track"] != "atg"]
    hx_matroids = [h for h in hexagon_entries if h["batch"] == "matroids"]
    hx_batch2 = [h for h in hexagon_entries if h["batch"] == "batch2"]
    hx_batch0 = [h for h in hexagon_entries if h["batch"] == "batch0"]
    hx_batch1 = [h for h in hexagon_entries if h["batch"] == "batch1"]

    def render_gh_cards(items: list[dict[str, object]]) -> str:
        out = []
        for r in items:
            search_blob = " ".join(
                [
                    str(r["id"]),
                    str(r["title"]),
                    str(r["subject"]),
                    " ".join(r["keywords"]),
                    " ".join(a["label"] for a in r["anchors"]),
                    str(r.get("hexagon_id") or ""),
                    str(r.get("lean_note") or ""),
                    str(r["abstract"]),
                ]
            ).lower()
            short_abs = str(r["abstract"])
            if len(short_abs) > 360:
                short_abs = short_abs[:357].rsplit(" ", 1)[0] + "..."
            anchor_str = " · ".join(a["label"] for a in r["anchors"][:3])
            anchor_line = f'<div class="paper-meta">Anchors: {html.escape(anchor_str)}</div>' if anchor_str else ""
            feat_badge = '<span class="badge badge-feat">Featured</span>' if r["featured"] else ""
            lean_badge = '<span class="badge badge-lean">Lean 4</span>' if r["has_lean"] else ""
            hex_link = (
                f'<a href="{html.escape(str(r["hexagon_url"]))}" rel="noopener">Hexagon ({html.escape(str(r["hexagon_id"]))})</a>'
                if r.get("hexagon_url")
                else ""
            )
            lean_link = (
                f'<a href="{html.escape(str(r["github_lean_zip"]))}">Lean 4 Archive</a>'
                if r.get("github_lean_zip")
                else ""
            )
            lean_line = (
                f'<div class="paper-meta">Lean 4: {html.escape(str(r["lean_note"]))}</div>'
                if r.get("lean_note")
                else ""
            )
            out.append(
                f"""<article class="paper-card" data-track="{html.escape(str(r['track']))}" data-featured="{'1' if r['featured'] else '0'}" data-lean="{'1' if r['has_lean'] else '0'}" data-uid="gh:{html.escape(str(r['id']))}" data-search="{html.escape(search_blob)}">
  <div class="paper-meta">
    <span class="badge">{html.escape(str(r['id']))} · v{html.escape(str(r['version']))}</span>
    <span class="badge badge-muted">{r['pages']} pp.</span>
    <span class="badge badge-muted">{html.escape(str(r['date']))}</span>
    {feat_badge}{lean_badge}
    <span>{html.escape(str(r['subject']))}</span>
  </div>
  <h3><a href="papers/{html.escape(str(r['slug']))}/">{html.escape(str(r['title']))}</a></h3>
  {anchor_line}
  {lean_line}
  <p class="paper-abs">{html.escape(short_abs)}</p>
  <div class="paper-links">
    <a href="papers/{html.escape(str(r['slug']))}/">Landing Page &amp; BibTeX</a>
    <a href="papers/{html.escape(str(r['slug']))}/{html.escape(str(r['pdf_filename']))}">PDF</a>
    {hex_link}
    {lean_link}
    <a href="{html.escape(str(r['github_tex']))}">LaTeX</a>
    <a href="{html.escape(str(r['github_scope']))}">Scope</a>
    <a href="{html.escape(str(r['github_verifier']))}">Verifier</a>
  </div>
</article>"""
            )
        return "\n".join(out)

    def render_hex_cards(items: list[dict[str, object]]) -> str:
        out = []
        for h in items:
            uid = f"gh:{h['github_counterpart']}" if h.get("github_counterpart") else f"hx:{h['short_id']}"
            cross = list(h.get("cross_list_subjects") or [])
            subj_text = h["subject"] + (f" ({', '.join(cross)})" if cross else "")
            msc = list(h.get("msc_codes") or [])
            tags = list(h.get("tags") or [])
            search_blob = " ".join(
                [
                    str(h["identifier"]),
                    str(h["short_id"]),
                    str(h["code"]),
                    str(h["title"]),
                    str(h["subject"]),
                    " ".join(cross),
                    " ".join(msc),
                    " ".join(tags),
                    str(h.get("lean_note") or ""),
                    str(h["abstract"]),
                ]
            ).lower()
            short_abs = str(h["abstract"])
            if len(short_abs) > 360:
                short_abs = short_abs[:357].rsplit(" ", 1)[0] + "..."
            feat_badge = '<span class="badge badge-feat">Featured</span>' if h["featured"] else ""
            matroid_badge = '<span class="badge badge-matroid">Matroid Quartet</span>' if h["batch"] == "matroids" else ""
            lean_badge = '<span class="badge badge-lean">Lean 4</span>' if h["has_lean"] else ""
            dup_badge = (
                '<span class="badge badge-muted">Also Track I: P52c v3.0</span>'
                if h.get("github_counterpart") == "P52c"
                else ""
            )
            msc_str = f"MSC2020: {', '.join(msc)}" if msc else ""
            lean_str = f"Lean 4: {h['lean_note']}" if h.get("lean_note") else ""
            meta_extras = " · ".join(x for x in [msc_str, lean_str] if x)
            extra_line = f'<div class="paper-meta">{html.escape(meta_extras)}</div>' if meta_extras else ""
            tags_html = (
                '<div class="tag-row">' + "".join(f'<span class="kw">{html.escape(t)}</span>' for t in tags) + "</div>"
                if tags
                else ""
            )
            gh_link = (
                '<a href="papers/subrank-growth-under-direct-sums/">GitHub v3.0 Flagship (33 pp. + Lean 4)</a>'
                if h.get("github_counterpart") == "P52c"
                else ""
            )
            out.append(
                f"""<article class="paper-card" data-track="hexagon" data-batch="{html.escape(str(h['batch']))}" data-featured="{'1' if h['featured'] else '0'}" data-lean="{'1' if h['has_lean'] else '0'}" data-uid="{html.escape(uid)}" data-search="{html.escape(search_blob)}">
  <div class="paper-meta">
    <span class="badge">{html.escape(str(h['identifier']))}</span>
    <span class="badge badge-muted">{h['pages']} pp.</span>
    <span class="badge badge-muted">{html.escape(str(h['date']))}</span>
    {matroid_badge}{feat_badge}{lean_badge}{dup_badge}
    <span>{html.escape(subj_text)}</span>
  </div>
  <h3><a href="{html.escape(str(h['record_url']))}" rel="noopener">{html.escape(str(h['title']))}</a></h3>
  {extra_line}
  <p class="paper-abs">{html.escape(short_abs)}</p>
  {tags_html}
  <div class="paper-links">
    <a href="{html.escape(str(h['record_url']))}" rel="noopener">Hexagon Record</a>
    <a href="{html.escape(str(h['pdf_url']))}" rel="noopener">PDF ({html.escape(str(h['version_id']))})</a>
    <a href="{html.escape(str(h['source_url']))}" rel="noopener">Source</a>
    {gh_link}
  </div>
</article>"""
            )
        return "\n".join(out)

    primary_mono = monograph_records[0]
    bib_total_count = unique_paper_count + len(monograph_records)

    index_ld = {
        "@context": "https://schema.org",
        "@type": "CollectionPage",
        "name": f"nfz/math — Unified Mathematical Research Portal by {AUTHOR}",
        "url": f"{SITE_URL}/",
        "author": {"@type": "Person", "name": AUTHOR},
        "description": (
            f"Unified mathematical research portal of {unique_paper_count} unique papers ({unique_total_pages} pages) "
            f"plus {len(monograph_records)} collected monograph ({monograph_total_pages} pages, not double-counted) "
            f"by {AUTHOR}: {len(records)} GitHub working papers ({github_total_pages} pages) with reproducible Python "
            f"verification suites and {len(hexagon_entries)} HexagonMath published preprints ({hexagon_total_pages} pages; "
            f"P52c / 2612.10002v2 cross-linked), including {unique_lean_count} papers with Lean 4 formalizations."
        ),
        "hasPart": (
            [{"@type": "ScholarlyArticle", "name": r["title"], "url": r["page_url"]} for r in records]
            + [{"@type": "ScholarlyArticle", "name": h["title"], "url": h["record_url"]} for h in hexagon_only]
            + [{"@type": "Book", "name": m["title"], "url": m["page_url"]} for m in monograph_records]
        ),
    }

    index_html = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>nfz/math — {unique_paper_count} Mathematical Papers &amp; Collected Monograph by {AUTHOR}</title>
  <meta name="description" content="{unique_paper_count} unique mathematical papers ({unique_total_pages} pages) plus 1 collected monograph ({monograph_total_pages} pages, not double-counted) by Kevin Cui: 23 GitHub working papers with reproducible verification suites and 49 HexagonMath published preprints (19 with Lean 4 formalizations), spanning tensor subrank, matroid representability, arithmetic tensor geometry, Fourier concentration, Fermat curves, Chebyshev zeros, chromatic denominators, information theory, and exact certificates.">
  <meta name="keywords" content="tensor subrank, direct sums of tensors, slice rank, matroid representability, symmetric powers, excluded minors, treewidth, Latin squares, arithmetic tensor geometry, partition rank, HexagonMath, Lean 4 formalization, Fourier concentration, Fermat curves, weighted Chebyshev polynomials, fractional chromatic number, exact causal channel simulation, lattice quantization, controlled martingales, Heisenberg antiferromagnet">
  <meta name="author" content="{AUTHOR}">
  <link rel="canonical" href="{SITE_URL}/">
  <link rel="alternate" type="application/atom+xml" title="nfz/math Atom Feed" href="{SITE_URL}/feed.atom">
  <meta property="og:type" content="website">
  <meta property="og:title" content="nfz/math — {unique_paper_count} Mathematical Papers + Collected Monograph by {AUTHOR}">
  <meta property="og:description" content="{unique_paper_count} unique mathematical papers ({unique_total_pages} pages) + 1 collected monograph ({monograph_total_pages} pp.): 23 GitHub working papers + 49 HexagonMath preprints (P52c / 2612.10002v2 cross-linked), 19 with Lean 4 formalizations.">
  <meta property="og:url" content="{SITE_URL}/">
  <script type="application/ld+json">{json.dumps(index_ld, ensure_ascii=False)}</script>
  <style>{COMMON_CSS}</style>
</head>
<body>
  <div class="wrap">
    <header>
      <h1>nfz/math</h1>
      <p class="sub">Unified mathematical research portal by <strong>{AUTHOR}</strong> &middot; <strong>{unique_paper_count} unique papers</strong> ({unique_total_pages:,} pages) + <strong>1 collected monograph</strong> ({monograph_total_pages} pp.) &middot; {len(records)} GitHub working papers ({github_total_pages} pp.) + {len(hexagon_entries)} HexagonMath preprints ({hexagon_total_pages:,} pp.; P52c / 2612.10002v2 cross-linked) &middot; {unique_lean_count} Lean 4 verified</p>
      <div class="nav-links">
        <a href="{REPO_URL}">GitHub Repository</a>
        <a href="https://hexagonmath.org/" rel="noopener">HexagonMath</a>
        <a href="monographs/{html.escape(str(primary_mono['slug']))}/">Collected Monograph ({primary_mono['pages']} pp.)</a>
        <a href="{ZENODO_URL}">Zenodo Archive (DOI)</a>
        <a href="papers.json">JSON Index ({unique_paper_count} + 1)</a>
        <a href="feed.atom">Atom Feed ({bib_total_count})</a>
        <a href="references.bib">BibTeX (All {bib_total_count})</a>
        <a href="sitemap.xml">Sitemap</a>
      </div>
    </header>

    <div class="box" style="margin-top:0;">
      <p style="margin:0;font-size:0.92rem;">
        <strong>Research tracks &amp; highlights:</strong>
        <strong>Track I</strong> (11 GitHub papers, led by <code>P52c v3.0</code> / <code>2612.10002v2</code> flagship with 409-module / 1,901-theorem Lean 4 archive) covers order-3 field-dependent tensor subrank packing, parallel-NP completeness, slice-rank duality, and arithmetic tensor geometry;
        <strong>Track II</strong> (12 GitHub papers) covers exact causal channel seed entropy (Maniches), controlled Gaussian martingales, lattice quantizer rigidity, bilinear matrix multiplication, and exact Heisenberg certificates;
        <strong>Track III</strong> (49 HexagonMath published preprints, 19 with Lean 4) opens with the 4-paper <strong>Matroid Representability Quartet</strong> (treewidth thresholds, Latin square infinite chains, symmetric squares without tensor squares, rank-three excluded minors) alongside Oganesyan's Fourier concentration conjectures, Fermat torsion packets, Bergman–Rubin weighted Chebyshev conjectures, fractional chromatic denominators, Hopf actions, partition rank of 4-APs, online spectral discrepancy, and finite-cover inverse problems.
      </p>
    </div>

    <section id="sec-monograph" class="monograph-showcase">
      <div class="paper-meta">
        <span class="badge badge-matroid">Collected Monograph</span>
        <span class="badge badge-muted">{primary_mono['pages']} pp.</span>
        <span class="badge badge-muted">{primary_mono['parts']} Parts &middot; {primary_mono['chapters']} Chapters</span>
        <span class="badge badge-muted">{primary_mono['finite_checks']} Finite Checks</span>
        <span class="badge badge-muted">Archived Separately &middot; Not Double-Counted</span>
      </div>
      <h2><a href="monographs/{html.escape(str(primary_mono['slug']))}/">{html.escape(str(primary_mono['title']))}</a></h2>
      <p class="paper-abs" style="margin-bottom:8px;">Unifying volume combining <code>S05</code> (<a href="https://hexagonmath.org/abs/2612.10510" rel="noopener">2612.10510v1</a>, Part I) and the 4-paper Matroid Representability Quartet (<a href="https://hexagonmath.org/abs/2612.12958" rel="noopener">2612.12958</a>, <a href="https://hexagonmath.org/abs/2612.12959" rel="noopener">2612.12959</a>, <a href="https://hexagonmath.org/abs/2612.12964" rel="noopener">2612.12964</a>, <a href="https://hexagonmath.org/abs/2612.12967" rel="noopener">2612.12967</a>, Parts II, III, V, VI, VIII) with three monograph-exclusive parts (Part IV: ordinary powers to iterated squares; Part VII: tropical realization and graded systems; Part IX: recovering coordinates from a product &amp; full index). Tracked separately from the {unique_paper_count} standalone papers below.</p>
      <div class="paper-links">
        <a href="monographs/{html.escape(str(primary_mono['slug']))}/"><strong>Monograph Landing Page &amp; 9-Part Map</strong></a>
        <a href="monographs/{html.escape(str(primary_mono['slug']))}/{html.escape(str(primary_mono['pdf_filename']))}">PDF ({primary_mono['pages']} pp.)</a>
        <a href="{html.escape(str(primary_mono['github_source_zip']))}">Source ZIP + anc/ (GitHub)</a>
        <a href="{html.escape(str(primary_mono['github_readme']))}">README &amp; 63 Chapters</a>
      </div>
    </section>

    <div class="controls">
      <input id="q" type="search" placeholder="Search all {unique_paper_count} papers by keyword, theorem, Hexagon ID, MSC2020, tag (e.g. P52c, 2612.12964, Matroid, Fermat, Lean)..." aria-label="Search papers">
      <button type="button" class="active" data-filter="all">All ({unique_paper_count})</button>
      <button type="button" data-filter="featured">Featured ({unique_featured_count})</button>
      <button type="button" data-filter="atg">Track I: Subrank &amp; ATG ({len(track1)})</button>
      <button type="button" data-filter="core">Track II: Core &amp; Certificates ({len(track2)})</button>
      <button type="button" data-filter="hexagon">Track III: HexagonMath Preprints ({len(hexagon_entries)})</button>
      <button type="button" data-filter="lean">Lean 4 Verified ({unique_lean_count})</button>
    </div>
    <p id="filter-status" class="filter-status">Showing {unique_paper_count} unique papers (Track I &amp; II: {len(records)} GitHub working papers; Track III: {len(hexagon_entries)} HexagonMath preprints, with P52c / hexagon:2612.10002v2 cross-linked; 337-page Collected Monograph archived separately above).</p>

    <section id="sec-atg" class="track-sec">
      <h2>Track I — Tensor Subrank, Arithmetic Tensor Geometry &amp; Asymptotic Spectrum ({len(track1)} GitHub Papers)</h2>
      {render_gh_cards(track1)}
    </section>

    <section id="sec-core" class="track-sec">
      <h2>Track II — Core Self-Contained Mathematics &amp; Exact Certificates ({len(track2)} GitHub Papers)</h2>
      {render_gh_cards(track2)}
    </section>

    <section id="sec-hexagon" class="track-sec">
      <h2>Track III — HexagonMath Published Preprints ({len(hexagon_entries)} Papers)</h2>
      <div class="batch-group" id="grp-matroids">
        <h3 class="subhead">Matroid Representability Quartet — December 2026 ({len(hx_matroids)} Papers)</h3>
        {render_hex_cards(hx_matroids)}
      </div>
      <div class="batch-group" id="grp-batch2">
        <h3 class="subhead">Flagship Tier-A Release — Batch 2 ({len(hx_batch2)} Papers)</h3>
        {render_hex_cards(hx_batch2)}
      </div>
      <div class="batch-group" id="grp-batch0">
        <h3 class="subhead">Foundational HexagonMath Releases — Batch 0 ({len(hx_batch0)} Papers)</h3>
        {render_hex_cards(hx_batch0)}
      </div>
      <div class="batch-group" id="grp-batch1">
        <h3 class="subhead">Core &amp; Series Preprints — Batch 1 ({len(hx_batch1)} Papers)</h3>
        {render_hex_cards(hx_batch1)}
      </div>
    </section>

    <footer>
      <p><strong>Transparency notice:</strong> All manuscripts and the collected monograph are independent preprints / working papers that have not undergone external journal peer review, with AI-assisted exploration, drafting, and formal/computational verification under author supervision. GitHub working papers include explicit scope boundaries (<code>SCOPE.md</code>) and zero-dependency verification suites (<code>python3 -I -B verify_all.py</code>); HexagonMath preprints link directly to their canonical permanent records and PDFs.</p>
    </footer>
  </div>
  <script>
    (function() {{
      const q = document.getElementById('q');
      const statusEl = document.getElementById('filter-status');
      const btns = Array.from(document.querySelectorAll('.controls button'));
      const cards = Array.from(document.querySelectorAll('.paper-card'));
      const secs = Array.from(document.querySelectorAll('.track-sec'));
      const grps = Array.from(document.querySelectorAll('.batch-group'));
      let mode = 'all';
      function apply() {{
        const needle = q.value.trim().toLowerCase();
        const visibleUids = new Set();
        let visibleCards = 0;
        cards.forEach(c => {{
          let okMode = true;
          if (mode === 'featured') okMode = c.dataset.featured === '1';
          else if (mode === 'lean') okMode = c.dataset.lean === '1';
          else if (mode !== 'all') okMode = c.dataset.track === mode;
          const okText = !needle || c.dataset.search.includes(needle);
          const show = okMode && okText;
          c.style.display = show ? '' : 'none';
          if (show) {{
            visibleCards += 1;
            visibleUids.add(c.dataset.uid);
          }}
        }});
        grps.forEach(g => {{
          const any = Array.from(g.querySelectorAll('.paper-card')).some(c => c.style.display !== 'none');
          g.style.display = any ? '' : 'none';
        }});
        secs.forEach(sec => {{
          const any = Array.from(sec.querySelectorAll('.paper-card')).some(c => c.style.display !== 'none');
          sec.style.display = any ? '' : 'none';
        }});
        const dupNote = visibleCards > visibleUids.size ? ' (P52c / hexagon:2612.10002v2 cross-listed in Track I & III)' : '';
        statusEl.textContent = 'Showing ' + visibleUids.size + ' unique paper' + (visibleUids.size === 1 ? '' : 's') + dupNote + '.';
      }}
      q.addEventListener('input', apply);
      btns.forEach(b => b.addEventListener('click', () => {{
        mode = b.dataset.filter;
        btns.forEach(x => x.classList.toggle('active', x === b));
        apply();
      }}));
    }})();
  </script>
</body>
</html>
"""
    (DOCS / "index.html").write_text(index_html, encoding="utf-8")
    print(
        f"Built docs/ for {unique_paper_count} unique papers + {len(monograph_records)} collected monograph ({monograph_total_pages} pp.) "
        f"({len(records)} GitHub [{github_total_pages} pp.] + {len(hexagon_entries)} HexagonMath [{hexagon_total_pages} pp.], "
        f"{unique_total_pages} unique paper pages, {unique_lean_count} Lean 4 verified)."
    )


if __name__ == "__main__":
    build()
