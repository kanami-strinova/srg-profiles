"""Run every finite check, without downloading packages or writing data."""

import subprocess
import sys
from pathlib import Path

CHECKS = ("rook", "extras", "folds", "check6", "witness6", "crossing")


def main():
    if not hasattr(int, "bit_count"):
        raise SystemExit("Python 3.10 or newer is required.")
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O or -OO.")
    root = Path(__file__).resolve().parent / "checks"
    for name in CHECKS:
        print(f"\n--- {name}.py ---", flush=True)
        subprocess.run(
            [sys.executable, "-B", "-S", str(root / f"{name}.py")], check=True
        )
    print("\nAll six finite checks passed.")


if __name__ == "__main__":
    main()
