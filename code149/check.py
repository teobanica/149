"""Reproduce the finite examples for Commuting families of Hadamard matrices 1."""
from difflib import unified_diff
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
CASES = (
    "products", "placements", "digits", "tower_check",
    "axis_check", "block_cpu", "moving", "winding", "optimizers", "twofour",
)


def main():
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Use Python 3.10+ without -O or PYTHONOPTIMIZE.")
    for stem in CASES:
        ref = HERE / ("cpu_run.txt" if stem == "block_cpu" else stem + ".txt")
        expected = ref.read_text(encoding="utf-8")
        actual = subprocess.check_output(
            [sys.executable, "-B", stem + ".py"], cwd=HERE, text=True
        )
        if actual != expected:
            difference = unified_diff(
                expected.splitlines(keepends=True), actual.splitlines(keepends=True),
                fromfile=ref.name, tofile=stem + ".py output"
            )
            raise SystemExit("".join(difference))
        print(f"PASS {stem}.py", flush=True)
    print("All 10 CPU checks passed, including comparison with the archived CUDA histogram.")


if __name__ == "__main__":
    main()
