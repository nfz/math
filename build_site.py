#!/usr/bin/env python3
"""Zero-dependency static academic site & discovery-metadata builder for nfz/math.

Reads manifest.json and each paper's main.tex / SCOPE.md, and generates docs/:
  - docs/index.html                  (searchable catalog with Open Graph + JSON-LD)
  - docs/papers/<slug>/index.html    (per-paper landing pages with Google Scholar citation_* tags)
  - docs/papers/<slug>/<pdf>         (same-origin PDF copies; deduplicated by Git blob SHA)
  - docs/papers.json                 (machine-readable catalog for crawlers & AI agents)
  - docs/feed.atom                   (Atom 1.0 feed)
  - docs/references.bib              (complete BibTeX bibliography)
  - docs/sitemap.xml                 (XML sitemap)
  - docs/robots.txt                  (crawler rules + sitemap pointer)
  - docs/.nojekyll                   (disable Jekyll processing on GitHub Pages)
"""

from __future__ import annotations

import datetime as dt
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

EXTRA_META: dict[str, dict[str, object]] = {
    "P52c": {
        "subject": "Algebraic Complexity & Tensor Theory (math.AC / cs.CC)",
        "keywords": [
            "tensor subrank",
            "direct sum of tensors",
            "slice rank",
            "superadditive growth",
            "asymptotic spectrum of tensors",
            "polynomial solvability",
            "0-1 tensors",
        ],
        "anchors": [
            ("Derksen-Makam-Zuiddam (arXiv:2205.15168)", "https://arxiv.org/abs/2205.15168"),
            ("Chen-Ye (arXiv:2506.16132)", "https://arxiv.org/abs/2506.16132"),
            ("Gowers (arXiv:2105.08394)", "https://arxiv.org/abs/2105.08394"),
            ("Ganz (Hexagon 2612.02495v1)", "https://hexagonmath.org/pdf/2612.02495v1"),
        ],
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


def tex_to_plain(raw: str) -> str:
    """Convert clean amsart abstract LaTeX into readable plain Unicode text."""
    s = raw
    s = re.sub(r"\\(?:normalsize|small|large|emph)\b", "", s)
    s = re.sub(r"\\(?:mathrm|operatorname|text)\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\tfrac\{([^}]*)\}\{([^}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\frac\{([^}]*)\}\{([^}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\tfrac([0-9A-Za-z])([0-9A-Za-z])", r"\1/\2 ", s)
    s = re.sub(r"\\frac([0-9A-Za-z])([0-9A-Za-z])", r"\1/\2 ", s)
    s = re.sub(r"\\sqrt\{([^}]*)\}", r"sqrt(\1)", s)
    s = re.sub(r"\\sqrt([0-9A-Za-z])", r"sqrt(\1)", s)
    # Protect escaped braces \{ and \} as temporary placeholders before stripping TeX group braces
    s = s.replace(r"\{", "\uE000").replace(r"\}", "\uE001")
    repl = {
        r"\%": "%",
        r"\,": " ",
        r"\;": " ",
        r"\:": " ",
        r"\!": "",
        r"\Gamma": "Γ",
        r"\Theta": "Θ",
        r"\alpha": "α",
        r"\delta": "δ",
        r"\kappa": "κ",
        r"\mu": "μ",
        r"\pi": "π",
        r"\ge": "≥",
        r"\le": "≤",
        r"\infty": "∞",
        r"\to": "→",
        r"\sum": "∑",
        r"\ln": "ln ",
        r"\log": "log ",
        r"\min": "min",
        r"\csc": "csc ",
        r"\(": "",
        r"\)": "",
        "---": "—",
        "--": "–",
        "``": '"',
        "''": '"',
        "~": " ",
        "$": "",
    }
    for k, v in repl.items():
        s = s.replace(k, v)
    s = re.sub(r"\{([^{}]*)\}", r"\1", s)
    s = re.sub(r"\{([^{}]*)\}", r"\1", s)
    s = s.replace("\uE000", "{").replace("\uE001", "}")
    s = re.sub(r"log\s+_", "log_", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def parse_date(tex_text: str) -> tuple[str, str]:
    """Return (ISO YYYY-MM-DD, Scholar YYYY/MM/DD) from \\date{...}."""
    m = re.search(r"\\date\{([^}]*)\}", tex_text)
    raw = m.group(1) if m else "December 27, 2026"
    m_date = re.search(r"(January|February|March|April|May|June|July|August|September|October|November|December)\s+(\d{1,2}),\s+(\d{4})", raw)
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


COMMON_CSS = """
:root {
  --bg: #ffffff;
  --fg: #14181f;
  --muted: #525d6d;
  --border: #dfe4ec;
  --card: #f8fafc;
  --accent: #1449a8;
  --accent-soft: #eef4ff;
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
.wrap { max-width: 980px; margin: 0 auto; padding: 32px 20px 64px; }
a { color: var(--accent); text-decoration: none; }
a:hover { text-decoration: underline; }
header { border-bottom: 1px solid var(--border); padding-bottom: 20px; margin-bottom: 28px; }
h1 { margin: 0 0 8px; font-size: 1.9rem; line-height: 1.25; letter-spacing: -0.015em; }
h2 { margin: 32px 0 12px; font-size: 1.25rem; border-bottom: 1px solid var(--border); padding-bottom: 6px; }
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
  margin-right: 6px;
}
.badge-muted { background: var(--code-bg); color: var(--muted); }
.controls { display: flex; flex-wrap: wrap; gap: 10px; margin: 20px 0 24px; }
.controls input {
  flex: 1 1 280px;
  padding: 9px 12px;
  border: 1px solid var(--border);
  border-radius: 6px;
  font-size: 0.95rem;
}
.controls button {
  padding: 8px 14px;
  border: 1px solid var(--border);
  border-radius: 6px;
  background: var(--bg);
  color: var(--fg);
  cursor: pointer;
  font-size: 0.9rem;
}
.controls button.active { background: var(--accent); color: #fff; border-color: var(--accent); }
.paper-card {
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 16px 18px;
  margin-bottom: 14px;
  background: var(--bg);
}
.paper-card h3 { margin: 6px 0 8px; font-size: 1.08rem; line-height: 1.35; }
.paper-meta { font-size: 0.85rem; color: var(--muted); margin-bottom: 6px; }
.paper-abs { font-size: 0.93rem; color: #242b35; margin: 0 0 10px; }
.paper-links { font-size: 0.87rem; display: flex; flex-wrap: wrap; gap: 8px 14px; }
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
  font-size: 0.82rem;
  background: var(--code-bg);
  color: var(--muted);
  padding: 2px 8px;
  border-radius: 4px;
  margin: 0 6px 6px 0;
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
            "pdf_sha256": e["pdf_sha256"],
            "tex_sha256": e["tex_sha256"],
            "verify_command": f"python3 -I -B verify_all.py --paper {pid}",
            "peer_reviewed": False,
        }
        rec["bibtex"] = make_bibtex(rec)
        records.append(rec)

        # Render per-paper landing page
        desc_meta = (abstract[:290].rsplit(" ", 1)[0] + "...") if len(abstract) > 295 else abstract
        json_ld = {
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
                "name": "nfz/math: Independent Mathematical Working Papers",
                "url": f"{SITE_URL}/",
            },
            "license": "https://creativecommons.org/licenses/by/4.0/",
        }
        if anchors:
            json_ld["citation"] = [u for _, u in anchors]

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
        rev_btn = (
            f'<a class="btn" href="{html.escape(github_rev)}">Revision Notes</a>'
            if github_rev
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
        <a href="../../">&larr; All 23 Papers (nfz/math)</a>
        <a href="{html.escape(github_dir)}">GitHub Directory</a>
        <a href="../../papers.json">papers.json</a>
      </div>
      <div>
        <span class="badge">{html.escape(pid)} · v{html.escape(str(e['version']))}</span>
        <span class="badge badge-muted">{e['pages']} pages</span>
        <span class="badge badge-muted">{html.escape(iso_date)}</span>
        <span class="badge badge-muted">{html.escape(track_label)}</span>
      </div>
      <h1 style="margin-top:10px;">{html.escape(e['title'])}</h1>
      <p class="sub"><strong>{AUTHOR}</strong> &middot; {html.escape(subject)}</p>
      <div class="btn-row">
        <a class="btn btn-primary" href="{html.escape(pdf_name)}">Download PDF ({html.escape(pdf_name)})</a>
        {extra_btns}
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
        <p style="margin-top:0;"><strong>Working paper notice:</strong> This manuscript has not undergone external journal peer review, and no exhaustive global priority claim is made. Exploration, drafting, and finite verification scripts were produced with AI assistance under author supervision.</p>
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

    # Write papers.json
    catalog_json = {
        "repository": REPO_URL,
        "site": f"{SITE_URL}/",
        "author": AUTHOR,
        "zenodo_concept_doi": "10.5281/zenodo.25680005",
        "generated_at": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "paper_count": len(records),
        "total_pages": sum(int(r["pages"]) for r in records),
        "papers": records,
    }
    (DOCS / "papers.json").write_text(json.dumps(catalog_json, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Write references.bib
    bib_text = "\n\n".join(str(r["bibtex"]) for r in records) + "\n"
    (DOCS / "references.bib").write_text(bib_text, encoding="utf-8")

    # Write feed.atom
    updated_iso = max(str(r["date"]) for r in records) + "T00:00:00Z"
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
    atom_xml = f"""<?xml version="1.0" encoding="utf-8"?>
<feed xmlns="http://www.w3.org/2005/Atom">
  <id>{SITE_URL}/feed.atom</id>
  <title>nfz/math — Mathematical Working Papers by {AUTHOR}</title>
  <subtitle>Tensor subrank under direct sums, arithmetic tensor geometry, exact causal channel simulation, controlled martingales, lattice quantization, and exact mathematical certificates.</subtitle>
  <link href="{SITE_URL}/feed.atom" rel="self" type="application/atom+xml"/>
  <link href="{SITE_URL}/" rel="alternate" type="text/html"/>
  <updated>{updated_iso}</updated>
  <author><name>{AUTHOR}</name></author>
{chr(10).join(atom_entries)}
</feed>
"""
    (DOCS / "feed.atom").write_text(atom_xml, encoding="utf-8")

    # Write sitemap.xml
    sitemap_urls = [
        (f"{SITE_URL}/", max(str(r["date"]) for r in records), "1.0"),
        (f"{SITE_URL}/papers.json", max(str(r["date"]) for r in records), "0.7"),
        (f"{SITE_URL}/feed.atom", max(str(r["date"]) for r in records), "0.6"),
    ]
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

    # Write index.html
    total_pages = sum(int(r["pages"]) for r in records)
    track1 = [r for r in records if r["track"] == "atg"]
    track2 = [r for r in records if r["track"] != "atg"]

    def render_cards(items: list[dict[str, object]]) -> str:
        out = []
        for r in items:
            search_blob = " ".join(
                [
                    str(r["id"]),
                    str(r["title"]),
                    str(r["subject"]),
                    " ".join(r["keywords"]),
                    " ".join(a["label"] for a in r["anchors"]),
                    str(r["abstract"]),
                ]
            ).lower()
            short_abs = str(r["abstract"])
            if len(short_abs) > 360:
                short_abs = short_abs[:357].rsplit(" ", 1)[0] + "..."
            anchor_str = " · ".join(a["label"] for a in r["anchors"][:3])
            anchor_line = f'<div class="paper-meta">Anchors: {html.escape(anchor_str)}</div>' if anchor_str else ""
            out.append(
                f"""<article class="paper-card" data-track="{html.escape(str(r['track']))}" data-search="{html.escape(search_blob)}">
  <div class="paper-meta">
    <span class="badge">{html.escape(str(r['id']))} · v{html.escape(str(r['version']))}</span>
    <span class="badge badge-muted">{r['pages']} pp.</span>
    <span class="badge badge-muted">{html.escape(str(r['date']))}</span>
    <span>{html.escape(str(r['subject']))}</span>
  </div>
  <h3><a href="papers/{html.escape(str(r['slug']))}/">{html.escape(str(r['title']))}</a></h3>
  {anchor_line}
  <p class="paper-abs">{html.escape(short_abs)}</p>
  <div class="paper-links">
    <a href="papers/{html.escape(str(r['slug']))}/">Landing Page &amp; BibTeX</a>
    <a href="papers/{html.escape(str(r['slug']))}/{html.escape(str(r['pdf_filename']))}">PDF</a>
    <a href="{html.escape(str(r['github_tex']))}">LaTeX</a>
    <a href="{html.escape(str(r['github_scope']))}">Scope</a>
    <a href="{html.escape(str(r['github_verifier']))}">Verifier</a>
  </div>
</article>"""
            )
        return "\n".join(out)

    index_ld = {
        "@context": "https://schema.org",
        "@type": "CollectionPage",
        "name": f"nfz/math — Independent Mathematical Working Papers by {AUTHOR}",
        "url": f"{SITE_URL}/",
        "author": {"@type": "Person", "name": AUTHOR},
        "description": (
            f"Curated collection of {len(records)} mathematical working papers ({total_pages} pages) "
            "with standalone LaTeX sources and zero-dependency reproducible Python verifiers covering "
            "tensor subrank under direct sums, slice rank, arithmetic tensor geometry, exact causal channel "
            "simulation, controlled martingales, lattice quantization, bilinear matrix multiplication, "
            "Boolean analysis, and exact Heisenberg local certificates."
        ),
        "hasPart": [
            {"@type": "ScholarlyArticle", "name": r["title"], "url": r["page_url"]}
            for r in records
        ],
    }

    index_html = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>nfz/math — Mathematical Working Papers by {AUTHOR}</title>
  <meta name="description" content="23 mathematical working papers (475 pages) and reproducible verification suites by Kevin Cui: tensor subrank under direct sums, slice rank, arithmetic tensor geometry, exact causal channel seed entropy, controlled martingales, lattice quantizer rigidity, matrix multiplication complexity, odd sign sums, and Heisenberg certificates.">
  <meta name="keywords" content="tensor subrank, direct sums of tensors, slice rank, arithmetic tensor geometry, partition rank, exact causal channel simulation, Maniches, Eto Problem 7.13, lattice quantization, controlled martingales, bilinear matrix multiplication, Boolean analysis, Heisenberg antiferromagnet">
  <meta name="author" content="{AUTHOR}">
  <link rel="canonical" href="{SITE_URL}/">
  <link rel="alternate" type="application/atom+xml" title="nfz/math Atom Feed" href="{SITE_URL}/feed.atom">
  <meta property="og:type" content="website">
  <meta property="og:title" content="nfz/math — Mathematical Working Papers by {AUTHOR}">
  <meta property="og:description" content="23 independent mathematical working papers (475 pages) with standalone LaTeX sources, explicit scope boundaries, and zero-dependency verification suites.">
  <meta property="og:url" content="{SITE_URL}/">
  <script type="application/ld+json">{json.dumps(index_ld, ensure_ascii=False)}</script>
  <style>{COMMON_CSS}</style>
</head>
<body>
  <div class="wrap">
    <header>
      <h1>nfz/math</h1>
      <p class="sub">Independent mathematical working papers and reproducible verification suites by <strong>{AUTHOR}</strong> &middot; {len(records)} papers ({total_pages} pages)</p>
      <div class="nav-links">
        <a href="{REPO_URL}">GitHub Repository</a>
        <a href="{ZENODO_URL}">Zenodo Archive (DOI)</a>
        <a href="papers.json">JSON Index</a>
        <a href="feed.atom">Atom Feed</a>
        <a href="references.bib">BibTeX (All 23)</a>
        <a href="sitemap.xml">Sitemap</a>
      </div>
    </header>

    <div class="box" style="margin-top:0;">
      <p style="margin:0;font-size:0.92rem;">
        <strong>Core topics &amp; problem anchors:</strong>
        tensor subrank growth under direct sums and slice-rank partner duality (Derksen–Makam–Zuiddam 2205.15168, Chen–Ye 2506.16132, Ganz 2612.02495),
        arithmetic tensor geometry and robust partition rank (Eto Problem 7.13 / 2612.04265, OpenAI ATG, Berczi et al. 2307.08555),
        exact causal channel seed entropy and second-order sampling with input preview (Maniches 2612.27484, Peng–Zhou 1909.03530),
        controlled Gaussian martingales and regularity thresholds,
        two-reflection odd sign sums (Yu 2608.29703),
        lattice quantizer minimax prediction and Diophantine saturation rigidity,
        bilinear matrix multiplication compression and stability (Dai–Lim 2207.08769),
        and exact rational local certificates for the 2D square-lattice Heisenberg antiferromagnet.
      </p>
    </div>

    <div class="controls">
      <input id="q" type="search" placeholder="Filter by keyword, theorem, ID (e.g. P52c, subrank, Maniches, Eto, lattice, Heisenberg)..." aria-label="Search papers">
      <button type="button" class="active" data-filter="all">All ({len(records)})</button>
      <button type="button" data-filter="atg">Track I: Subrank &amp; ATG ({len(track1)})</button>
      <button type="button" data-filter="core">Track II: Core &amp; Certificates ({len(track2)})</button>
    </div>

    <section id="sec-atg">
      <h2>Track I — Tensor Subrank, Arithmetic Tensor Geometry &amp; Asymptotic Spectrum ({len(track1)} Papers)</h2>
      {render_cards(track1)}
    </section>

    <section id="sec-core">
      <h2>Track II — Core Self-Contained Mathematics &amp; Exact Certificates ({len(track2)} Papers)</h2>
      {render_cards(track2)}
    </section>

    <footer>
      <p><strong>Transparency notice:</strong> All manuscripts are working papers that have not undergone external journal peer review, with AI-assisted exploration, drafting, and finite verification under author supervision. Each paper provides explicit scope boundaries (<code>SCOPE.md</code>) and zero-dependency Python verification suites (<code>python3 -I -B verify_all.py</code>).</p>
    </footer>
  </div>
  <script>
    (function() {{
      const q = document.getElementById('q');
      const btns = Array.from(document.querySelectorAll('.controls button'));
      const cards = Array.from(document.querySelectorAll('.paper-card'));
      let track = 'all';
      function apply() {{
        const needle = q.value.trim().toLowerCase();
        cards.forEach(c => {{
          const okTrack = track === 'all' || c.dataset.track === track;
          const okText = !needle || c.dataset.search.includes(needle);
          c.style.display = (okTrack && okText) ? '' : 'none';
        }});
        ['atg', 'core'].forEach(t => {{
          const sec = document.getElementById('sec-' + t);
          const any = Array.from(sec.querySelectorAll('.paper-card')).some(c => c.style.display !== 'none');
          sec.style.display = any ? '' : 'none';
        }});
      }}
      q.addEventListener('input', apply);
      btns.forEach(b => b.addEventListener('click', () => {{
        track = b.dataset.filter;
        btns.forEach(x => x.classList.toggle('active', x === b));
        apply();
      }}));
    }})();
  </script>
</body>
</html>
"""
    (DOCS / "index.html").write_text(index_html, encoding="utf-8")
    print(f"Built docs/ for {len(records)} papers ({total_pages} pages).")


if __name__ == "__main__":
    build()
