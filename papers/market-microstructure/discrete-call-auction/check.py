"""Run all offline tests from any working directory. Standard library, Python 3.10+."""
from pathlib import Path
import re
import subprocess
import sys


def verify_sources(root):
    """Check all inline and display mathematics as well as references in both editions."""
    texts = [(root / f"auction-{language}.tex").read_text(encoding="utf-8")
             for language in ("zh", "en")]
    patterns = {
        "inline": r"\$[^$]+\$",
        "display": r"\\\[.*?\\\]|\\begin\{(?:equation|align\*?)\}.*?\\end\{(?:equation|align\*?)\}",
        "labels": r"\\label\{[^}]+\}",
        "references": r"\\(?:ref|eqref|cite)\{[^}]+\}",
        "URLs": r"\\href\{[^}]+\}",
        "bibliography": r"\\bibitem\{[^}]+\}",
    }
    for label, pattern in patterns.items():
        a, b = [re.findall(pattern, t, re.S) for t in texts]
        if not a or a != b:
            raise RuntimeError(f"Bilingual mismatch: {label}")
        print(label, len(a))
    for t in texts:
        labels = re.findall(r"\\label\{([^}]+)\}", t)
        refs = re.findall(r"\\(?:eqref|ref)\{([^}]+)\}", t)
        bib = re.findall(r"\\bibitem\{([^}]+)\}", t)
        cited = [v for group in re.findall(r"\\cite\{([^}]+)\}", t) for v in group.split(",")]
        if len(set(labels)) != len(labels) or set(refs) - set(labels):
            raise RuntimeError("Missing or duplicate label")
        if len(set(bib)) != len(bib) or set(bib) != set(cited):
            raise RuntimeError("Missing or duplicate bibliography entry")


def main():
    code = Path(__file__).resolve().parent / "code"
    verify_sources(code.parent)
    tests = (("opening",), ("same_limit",), ("snapshots",), ("by_rank",),
             ("verify", "--more"), ("verify_bilateral", "--more"))
    for module, *arguments in tests:
        print("\n==", module, *arguments, "==", flush=True)
        subprocess.run([sys.executable, "-I", "-S", "-B", "-X", "utf8",
                        str(code / (module + ".py")), *arguments], check=True)
    print("\nAll six offline suites passed.")


if __name__ == "__main__":
    main()
