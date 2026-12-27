"""Run the article checks in isolation, with no external data by default."""
import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Do not use -O or -OO.")


def run(*cmd):
    print("\n---", cmd[0], " ".join(str(t) for t in cmd[1:] if not isinstance(t, Path)), flush=True)
    subprocess.run([sys.executable, "-B", "-X", "utf8", *cmd], check=True, cwd=HERE)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--only", choices=["A", "B"])
    p.add_argument("--quick", action="store_true", help="skip the 98,639 small-grid inputs")
    p.add_argument("--source", type=Path)
    p.add_argument("--legacy", type=Path)
    a = p.parse_args()
    if a.legacy and not a.source:
        p.error("--legacy requires --source")
    if a.only == 'A' and a.source:
        p.error("--source is for B only")
    if a.only != "B":
        run("-c", "import summary; summary.run(full=" + str(not a.quick) + ")")
        run("small.py")
        run("four_lower.py")
        run("four_cap.py")
        run("five.py")
        run("exactn.py")
        for n in ("6", "7", "8"):
            run("counter.py",n)
    if a.only != "A":
        run("quotes.py")
        run("historical.py")
        if a.source:
            old = ["--legacy", a.legacy.resolve()] if a.legacy else []
            run("historical.py", "--source", a.source.resolve(), *old)
    print("\nAll requested checks passed.")


if __name__=="__main__":
    main()
