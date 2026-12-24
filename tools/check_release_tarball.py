"""Check an extracted release tarball for what a build cannot see.

A release tarball is `git archive` output: the tree minus everything
`.gitattributes` marks export-ignore (docs/RELEASING.md step 14). Given the
directory such an archive was extracted into, this script fails if

1. the top level or docs/ holds anything not listed in SHIPPED below: either
   export-ignore was not applied, or a new file needs a decision. Mark it
   export-ignore in .gitattributes, or add it here if consumers need it; or
2. a shipped Markdown file links to a relative path the tarball lacks.
   Shipped docs may *name* repo-only files as provenance, but a link that
   resolves to nothing is a defect.

Usage:
    git archive HEAD | tar -x -C <dir>
    python3 tools/check_release_tarball.py <dir>

CI runs this, then configures, builds and tests <dir> (ci.yml, Linux job).
Standard library only.
"""

import re
import sys
from pathlib import Path

# Everything the tarball may hold at its top level and in docs/. An allowlist,
# so a new maintainer document or evidence folder cannot ship unnoticed.
SHIPPED = {
    ".": {
        "CMakeLists.txt",
        "CMakePresets.json",
        "LICENSE",
        "NOTICE",
        "README.md",
        "SECURITY.md",
        "cmake",
        "consumer_example",
        "docs",
        "examples",
        "include",
        "src",
        "tests",
    },
    "docs": {
        "ACCURACY.md",
        "ARCHITECTURE.md",
        "PERFORMANCE.md",
        "USER-GUIDE.md",
        "VERSIONING.md",
        "architecture-layers.svg",
    },
}

# [text](target) with an optional #fragment; inline code and URLs are skipped.
LINK = re.compile(r"\]\(([^)#\s]+)(?:#[^)]*)?\)")
EXTERNAL = re.compile(r"^(?:[a-z][a-z0-9+.-]*:|//)", re.IGNORECASE)


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        print(__doc__)
        return 2
    root = Path(argv[0]).resolve()
    if not root.is_dir():
        print(f"error: {root} is not a directory")
        return 2

    problems = 0

    for folder, allowed in SHIPPED.items():
        present = {p.name for p in (root / folder).iterdir()} if (root / folder).is_dir() else set()
        for name in sorted(present - allowed):
            problems += 1
            print(f"not a shipped path: {(Path(folder) / name).as_posix()}")
        for name in sorted(allowed - present):
            problems += 1
            print(f"missing from the tarball: {(Path(folder) / name).as_posix()}")

    for doc in sorted(root.rglob("*.md")):
        text = doc.read_text(encoding="utf-8", errors="replace")
        for line_no, line in enumerate(text.split("\n"), 1):
            for match in LINK.finditer(line):
                target = match.group(1)
                if EXTERNAL.match(target):
                    continue
                if not (doc.parent / target).exists():
                    problems += 1
                    rel = doc.relative_to(root).as_posix()
                    print(f"{rel}:{line_no}: link to a file not in the tarball: {target}")

    if problems:
        print(f"{problems} problem(s) in the release tarball")
        return 1
    print("release tarball: only shipped paths, no dangling Markdown links")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
