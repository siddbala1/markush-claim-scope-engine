"""Inject demo_data.json into page_shell.html and write index.html.

ILLUSTRATIVE ONLY. The claims in the report are invented, not real patents.

Usage:  python export.py && python build.py
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).parent
PLACEHOLDER = "__DATA__"


def main():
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
    (HERE / "index.html").write_text(out, encoding="utf-8")
    print(f"wrote index.html ({len(out) // 1024} KiB)")


if __name__ == "__main__":
    main()
