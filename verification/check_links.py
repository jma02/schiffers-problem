"""Check local references in the research notes and links between manuscripts."""

from functools import lru_cache
from pathlib import Path
import os
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


@lru_cache(maxsize=32)
def read(path):
    return (ROOT / path).read_text(encoding="utf-8")


def links(path):
    text = read(path)
    if path.suffix == ".md":
        for href in re.findall(r"\]\(([^()\s]+)\)", text):
            # In the math notes, expressions like [a,b](x) are common.
            name = href.partition("#")[0]
            if ":" not in href and (not name or "." in name or "/" in name):
                yield href
    elif path.suffix == ".tex":
        yield from re.findall(r"\\href\{run:([^}#]+)\}", text)
        for stem in re.findall(r"\\source\{([^}#]+)\}", text):
            yield stem + ".pdf"


def valid(target, anchor, tracked):
    if target not in tracked:
        return False
    if not anchor:
        return True
    if target.suffix == ".md":
        titles = re.findall(r"^#+[ \t]+(.+)", read(target), re.MULTILINE)
        return any(
            re.sub(r"[^\w -]", "", h.lower()).strip().replace(" ", "-") == anchor
            for h in titles
        )
    if match := re.fullmatch(r"L(\d+)(?:-L?(\d+))?", anchor):
        start, end = match.groups()
        return 1 <= int(start) <= int(end or start) <= len(read(target).splitlines())
    return True  # PDF page numbers are left to the PDF reader.


def main():
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT, text=True)
    tracked = {Path(name) for name in names.split("\0") if name}
    count = errors = 0
    for source in sorted(tracked):
        if source.suffix not in {".md", ".tex"}:
            continue
        for href in links(source):
            count += 1
            name, _, anchor = href.partition("#")
            target = Path(os.path.normpath(source.parent / name)) if name else source
            if not valid(target, anchor, tracked):
                errors += 1
                print(f"{source} -> {href}", file=sys.stderr)
    print(f"Checked {count} local links, {errors} unresolved.")
    return int(errors > 0)


if __name__ == "__main__":
    sys.exit(main())
