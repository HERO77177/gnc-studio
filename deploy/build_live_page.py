#!/usr/bin/env python3
"""Build the published GNC Studio page into dist/index.html.

The page at gnc-studio.pages.dev is archive/gnc-phase2/gnc-studio.html plus
three additions that belong to the site rather than to the deposited archive:

  1. one CSS rule that styles the credit line,
  2. the credit line itself, at the end of the footer,
  3. the Cloudflare Web Analytics beacon, before </body>.

The archive copy is never modified. This script reads it, adds the three
pieces, and writes dist/index.html for Cloudflare Pages to publish.

Run from the repository root:  python3 deploy/build_live_page.py
"""

import pathlib
import sys

SOURCE = pathlib.Path("archive/gnc-phase2/gnc-studio.html")
OUTPUT = pathlib.Path("dist/index.html")

CREDIT_CSS = (
    "  footer .credit{display:block;margin-top:10px;font-family:var(--mono);font-size:10.5px;\n"
    "    letter-spacing:.14em;color:var(--muted);text-align:center}\n"
)
CREDIT_LINE = '    <span class="credit">Made by M. K. Gad @engdrgad</span>\n'
BEACON = (
    "<!-- Cloudflare Web Analytics -->"
    "<script type='module' src='https://static.cloudflareinsights.com/beacon.min.js' "
    "data-cf-beacon='{\"token\": \"014662c2156f403a912a419ab41cf9bc\"}'></script>"
    "<!-- End Cloudflare Web Analytics -->\n"
)


def insert_after(text, anchor, addition, what):
    """Insert addition on its own line directly after the line holding anchor."""
    if text.count(anchor) != 1:
        sys.exit("%s: expected exactly one %r, found %d" % (what, anchor, text.count(anchor)))
    index = text.index(anchor) + len(anchor)
    if not text[index:index + 1] == "\n":
        sys.exit("%s: anchor %r does not end its line" % (what, anchor))
    return text[:index + 1] + addition + text[index + 1:]


def insert_before(text, anchor, addition, what):
    """Insert addition on its own line directly before anchor."""
    if text.count(anchor) != 1:
        sys.exit("%s: expected exactly one %r, found %d" % (what, anchor, text.count(anchor)))
    index = text.index(anchor)
    return text[:index] + addition + text[index:]


def main():
    if not SOURCE.is_file():
        sys.exit("source not found: %s (run from the repository root)" % SOURCE)
    page = SOURCE.read_text(encoding="utf-8")

    page = insert_after(
        page,
        "footer{margin-top:26px;padding-top:12px;border-top:1px solid var(--rule);"
        "color:var(--muted);font-size:11.5px}",
        CREDIT_CSS,
        "credit CSS",
    )
    page = insert_before(page, "  </footer>", CREDIT_LINE, "credit line")
    page = insert_before(page, "</body>", BEACON, "analytics beacon")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(page, encoding="utf-8")
    print("wrote %s (%d bytes)" % (OUTPUT, len(page.encode("utf-8"))))


if __name__ == "__main__":
    main()
# push-to-deploy check 2027-01-01
