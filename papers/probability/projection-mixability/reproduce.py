"""Run exact checks by default. --full runs optional SciPy tests in a clean copy."""
from pathlib import Path
import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
EXACT = ("manuscript", "bounds", "exact_menus", "from_appendix", "certified_constants", "extensions")
NUMERIC = ("verify_revision","menu_loss")


def run(src, program, verbose):
    start = time.perf_counter()
    args = [sys.executable,"-X","utf8","-B",str(src/"checks"/(program+".py"))]
    proc = subprocess.run(args,cwd=src,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    output = proc.stdout.decode("utf8",errors="replace")
    elapsed = time.perf_counter()-start
    if proc.returncode or verbose:
        print(output.rstrip())
    proc.check_returncode()
    print(f"{program:24s} OK  {elapsed:7.3f} s",flush=True)


def compare_numbers(x,y,path=""):
    """Separate numerical drift from changes to the data or arrangement."""
    if isinstance(x,dict) and isinstance(y,dict) and x.keys()==y.keys():
        for key in x:
            yield from compare_numbers(x[key],y[key],path+"."+key)
    elif isinstance(x,list) and isinstance(y,list) and len(x)==len(y):
        for idx,(a,b) in enumerate(zip(x,y)):
            yield from compare_numbers(a,b,f"{path}[{idx}]")
    elif type(x) in (int,float) and type(y) in (int,float) and not (
        isinstance(x,int) and isinstance(y,int)):
        if not math.isfinite(x) or not math.isfinite(y):
            raise ValueError((path,x,y))
        if x!=y:
            yield (abs(x-y), path, x, y)
    elif x!=y or type(x) is not type(y):
        raise ValueError(("value or shape changed",path,x,y))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument("--quick",action="store_true",help="exact and bilingual checks only (default)")
    mode.add_argument("--full",action="store_true",help="also run both NumPy/SciPy diagnostics")
    ap.add_argument("--verbose",action="store_true",help="show all script output")
    args=ap.parse_args()
    for script in EXACT:
        run(ROOT,script,args.verbose)
    if args.full:
        with tempfile.TemporaryDirectory(prefix="projection_checks_") as folder:
            target=Path(folder)
            (target/"checks").mkdir()
            for file in (ROOT/"checks").iterdir():
                if file.suffix==".py" or file.name in ("menus_exact.json","relative_example.json"):
                    shutil.copyfile(file,target/"checks"/file.name)
            for script in NUMERIC:
                run(target,script,args.verbose)
            info=json.loads((target/"checks"/"revision_checks.json").read_text(encoding="utf8"))
            print("Numerical environment",info["versions"])
            for key in ["ordered_lp","relative_lp"]:
                v=info[key]
                print(key,len(v),"programs, maximum absolute error",max(x["error"] for x in v))
            for name in ("revision_checks.json","menu_loss.json","risk_d3.csv"):
                identical=(target/"checks"/name).read_bytes()==(ROOT/"checks"/name).read_bytes()
                print(name, "identical" if identical else "different bytes, numerical assertions passed")
                if name=="menu_loss.json" and not identical:
                    before,after=(json.loads((p/"checks"/name).read_text(encoding="utf8"))
                                  for p in (ROOT,target))
                    diff=list(compare_numbers(before,after))
                    print("Changed floating values:",len(diff))
                    if diff:
                        print("Largest absolute change, field, stored, recomputed:",max(diff))
    print("All selected checks completed.")


if __name__=="__main__":
    main()
