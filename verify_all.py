#!/usr/bin/env python3
"""Zero-dependency verification harness for all 20 papers in nfz/math.

Validates every paper's SHA256SUMS manifest and executes its independent Python
standard-library verification suite under deterministic single-threaded flags.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MANIFEST_PATH = ROOT / "manifest.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_checksums(paper_dir: Path) -> tuple[bool, str]:
    manifest = paper_dir / "SHA256SUMS"
    if not manifest.is_file():
        return False, "missing SHA256SUMS"
    listed: set[str] = set()
    for lineno, raw in enumerate(manifest.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            return False, f"malformed SHA256SUMS line {lineno}"
        expected, rel = parts[0], parts[1].strip()
        target = paper_dir / rel
        if not target.is_file():
            return False, f"missing file {rel}"
        actual = sha256_file(target)
        if actual != expected:
            return False, f"checksum mismatch for {rel}"
        listed.add(rel)

    actual_files = {
        p.relative_to(paper_dir).as_posix()
        for p in paper_dir.rglob("*")
        if p.is_file() and p.name != "SHA256SUMS" and "__pycache__" not in p.parts
    }
    extra = sorted(actual_files - listed)
    # Allow README.md outside SHA256SUMS only if a pre-existing paper directory omits README.md from SHA256SUMS
    extra = [e for e in extra if not (paper_dir.name == "exact-causal-channels" and e == "README.md")]
    if extra:
        return False, f"unlisted files in {paper_dir.name}: {extra[:3]}"
    return True, f"{len(listed)} files"


def run_verifier(paper_dir: Path, verifier_rel: str, fast: bool, pid: str) -> tuple[bool, float, str]:
    if fast and pid == "P04":
        script = paper_dir / "checks/boundary.py"
        note = " (fast: boundary.py only)"
    else:
        script = paper_dir / verifier_rel
        note = ""
    if not script.is_file():
        return False, 0.0, f"missing verifier {script.name}"

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = ""

    t0 = time.monotonic()
    proc = subprocess.run(
        [sys.executable, "-I", "-B", "-O", str(script)],
        cwd=str(paper_dir),
        env=env,
        capture_output=True,
        text=True,
    )
    dt = time.monotonic() - t0
    if proc.returncode != 0:
        err_tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-3:]
        return False, dt, f"exit {proc.returncode}: {' | '.join(err_tail)}"
    out_lines = [ln.strip() for ln in (proc.stdout or "").splitlines() if ln.strip()]
    summary = out_lines[-1] if out_lines else "ok"
    return True, dt, summary[:90] + note


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify manifests and finite checks for all nfz/math papers.")
    parser.add_argument("--track", choices=["atg", "core", "all"], default="all", help="Filter by track.")
    parser.add_argument("--paper", action="append", default=[], help="Verify specific paper ID(s), e.g. --paper P40.")
    parser.add_argument("--fast", action="store_true", help="Skip P04's ~40s 1.3GB grid check (still runs P04 boundary.py).")
    parser.add_argument("--checksums-only", action="store_true", help="Verify SHA256SUMS only without running checks/.")
    args = parser.parse_args()

    entries = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    if args.track != "all":
        entries = [e for e in entries if e["track"] == args.track]
    if args.paper:
        wanted = {p.upper() for p in args.paper}
        entries = [e for e in entries if e["id"].upper() in wanted]
        if not entries:
            print(f"No matching papers for: {args.paper}", file=sys.stderr)
            return 2

    t_start = time.monotonic()
    failures: list[str] = []
    print(f"Verifying {len(entries)} nfz/math papers (Python {sys.version.split()[0]}, fast={args.fast})...")
    print("-" * 100)

    for entry in entries:
        pid = entry["id"]
        pdir = ROOT / entry["path"]
        ok_sha, sha_msg = verify_checksums(pdir)
        if not ok_sha:
            failures.append(f"{pid}: checksum failed ({sha_msg})")
            print(f"[FAIL] {pid:4s} ({entry['track']:4s}) | SHA256: {sha_msg}")
            continue

        if args.checksums_only:
            print(f"[PASS] {pid:4s} ({entry['track']:4s}) | SHA256 OK ({sha_msg})")
            continue

        ok_chk, dt, chk_msg = run_verifier(pdir, entry["verifier"], args.fast, pid)
        status = "PASS" if ok_chk else "FAIL"
        if not ok_chk:
            failures.append(f"{pid}: verifier failed ({chk_msg})")
        print(f"[{status}] {pid:4s} ({entry['track']:4s}) | SHA256 OK ({sha_msg:8s}) | {dt:5.2f}s | {chk_msg}")

    elapsed = time.monotonic() - t_start
    print("-" * 100)
    if failures:
        print(f"FAILED: {len(failures)}/{len(entries)} papers failed in {elapsed:.2f}s:")
        for f in failures:
            print(f"  - {f}")
        return 1
    print(f"ALL PASSED: {len(entries)}/{len(entries)} papers verified in {elapsed:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
