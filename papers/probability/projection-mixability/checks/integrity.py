"""Verify the contents of an extracted release before rebuilding it."""
from pathlib import Path
from hashlib import sha256
import re

root = Path(__file__).resolve().parent.parent
manifest = root/"SHA256SUMS.txt"


def check(test, name):
    if not test:
        raise SystemExit("Check failed: "+str(name))


def safe(name):
    p = (root/name).resolve()
    check(root in p.parents and p.is_file(), name)
    return p


def main():
    check(manifest.is_file(), "Run inside the unmodified extracted ZIP.")
    seen = set()
    for entry in manifest.read_text(encoding="utf8").splitlines():
        digest, file = entry.split("  ",1)
        check(file not in seen and len(digest)==64,file)
        seen.add(file)
        check(sha256(safe(file).read_bytes()).hexdigest()==digest,file)
    entries = {f"{doc}-{lang}.tex" for doc in ("main", "supplement") for lang in ("en", "zh")}
    todo = list(entries)
    checked = set()
    while todo:
        name = todo.pop()
        if name in checked:
            continue
        check(name in seen, "unlisted TeX file "+name)
        checked.add(name)
        data = safe(name).read_text(encoding="utf8")
        todo.extend(re.findall(r"\\input\{([^}]+\.tex)\}", data))
    for name in entries:
        check(name[:-4]+".pdf" in seen, name)
    for folder in ("checks", "figures"):
        for file in (root/folder).rglob("*"):
            if file.is_file() and file.suffix in {".py",".csv",".json",".pdf"}:
                check(file.relative_to(root).as_posix() in seen, file)
    print("Verified",len(seen),"SHA-256 digests and",len(checked),"reachable TeX files.")


if __name__ == "__main__":
    main()
