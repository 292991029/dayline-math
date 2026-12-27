"""Run the offline checks from any directory. Standard library, Python 3.10+."""
from csv import DictReader
from pathlib import Path
import re
import subprocess
import sys


def check_sources(root):
    text = (root / "note.tex").read_text(encoding="utf-8")
    with (root / "checks" / "东航逐月.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(DictReader(f))
    if len(rows) != 14 or any(row["原件"] not in text for row in rows):
        raise RuntimeError("Missing report link in the shared manuscript.")
    for pattern, reference, name in [
        (r"\\label\{([^}]+)\}", r"\\(?:eqref|ref)\{([^}]+)\}", "label"),
        (r"\\bibitem\{([^}]+)\}", r"\\cite\{([^}]+)\}", "citation"),
    ]:
        keys = re.findall(pattern, text)
        used = {key for group in re.findall(reference, text) for key in group.split(",")}
        if not keys or len(keys) != len(set(keys)) or used - set(keys):
            raise RuntimeError(f"Missing or duplicate {name}.")
    print("14 monthly links present. Internal labels and citations resolved.", flush=True)


def main():
    root = Path(__file__).resolve().parent
    check_sources(root)
    for path in ("verify.py",):
        subprocess.run([sys.executable, "-I", "-B", "-S", "-X", "utf8",
                        str(root / "checks" / path)], check=True)
    print("All offline checks passed.")


if __name__ == "__main__":
    main()
