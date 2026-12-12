"""Inject demo_data.json into page_shell.html and write index.html.

ILLUSTRATIVE ONLY. The claims in the report are invented, not real patents.

Usage:  python export.py && python build.py
        python build.py --out docs/index.html    # the copy GitHub Pages serves
"""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).parent
PLACEHOLDER = "__DATA__"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="index.html",
                    help="where to write the page (default: index.html)")
    args = ap.parse_args(argv)

    shell = (HERE / "page_shell.html").read_text(encoding="utf-8")
    if shell.count(PLACEHOLDER) != 1:
        sys.exit(f"page_shell.html must contain exactly one {PLACEHOLDER} placeholder")
    source = HERE / "demo_data.json"
    if not source.exists():
        sys.exit(
            "demo_data.json is missing.\n"
            "It is generated output and is not committed to the repository.\n"
            "Produce it, then build the page:\n"
            "    python export.py && python build.py"
        )
    data = json.loads(source.read_text(encoding="utf-8"))
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=False)
    # Keep the payload from closing the <script> tag (SVGs contain "</svg>" etc.):
    # "<" only occurs inside JSON strings, where < is a valid escape.
    payload = payload.replace("<", "\\u003c")
    out = shell.replace(PLACEHOLDER, payload)
    target = Path(args.out)
    if not target.is_absolute():
        target = HERE / target
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(out, encoding="utf-8")
    print(f"wrote {args.out} ({len(out) // 1024} KiB)")


if __name__ == "__main__":
    main()
