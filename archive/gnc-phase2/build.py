"""Inline the validated core and the reference fixture into a single HTML file."""
import json
import pathlib

here = pathlib.Path(__file__).parent
tpl = (here / "app-template.html").read_text()
core = (here / "gnc-core.js").read_text()
ref = json.loads((here / "reference-vectors.json").read_text())

# ---- payload -----------------------------------------------------------------
ref_js = json.dumps(ref, separators=(",", ":")).replace("</", "<\\/")

out = tpl.replace("/*__CORE__*/", core).replace("/*__REF__*/", ref_js)

# ---- integrity: the placeholders must be gone, and the payload must be valid --
assert "__CORE__" not in out and "__REF__" not in out, "placeholder left behind"
assert len(ref["deckRows"]) == 75, "deck fixture incomplete"

# The archive's gnc-studio.html is the deposited artifact and is never written
# here: this build goes to <repo>/build/, which git ignores.
target = (here.parent.parent / "build" / "gnc-studio.html").resolve()
target.parent.mkdir(parents=True, exist_ok=True)
target.write_text(out)
print(f"wrote {target.relative_to(here.parent.parent)}: {len(out)/1024:.1f} KiB")
print(f"  core      {len(core)/1024:.1f} KiB")
print(f"  fixture   {len(ref_js)/1024:.1f} KiB  ({len(ref['deckRows'])} deck rows, "
      f"{len(ref['step'])} step samples)")
