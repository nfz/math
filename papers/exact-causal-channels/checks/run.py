"""Run every finite check from any directory and compare the saved transcript."""

from pathlib import Path
import subprocess
import sys


def main():
    here = Path(__file__).resolve().parent
    outputs = []
    for script in ("verify.py", "crosscheck.py", "test_feedback.py",
                   "test_mutations.py", "test_manuscript.py", "test_binary.py",
                   "test_refinement.py", "transition.py", "prices.py",
                   "combined.py", "critical.py", "packing.py",
                   "barriers.py", "ranks.py", "final_audit.py",
                   "test_prefixes.py"):
        cmd = [sys.executable, "-I", "-B"]
        if sys.flags.optimize:
            cmd.append("-" + "O" * sys.flags.optimize)
        result = subprocess.run(cmd + [str(here / script)], check=True,
                                stdout=subprocess.PIPE, text=True)
        transcript = f"--- {script} ---\n{result.stdout}"
        print(transcript, end="", flush=True)
        outputs.append(transcript)
    if "".join(outputs) != (here / "expected.txt").read_text(encoding="utf-8"):
        raise SystemExit("Output differs from checks/expected.txt")
    print("All sixteen checks passed. Output matches checks/expected.txt.")


if __name__ == "__main__":
    main()
