"""Render the 3D plates. python render.py [1-6 ...] [--preview | --anchors]

Full plates go to plates/ as JPEG on the page colour, with the projected label
anchors beside them as JSON. Previews go to .cache/preview/. --anchors rebuilds
the geometry without rendering and compares it with the stored anchors.
"""
import json
import sys
from pathlib import Path

from PIL import Image

from atlas.palette import HEX
from atlas.scenes import SCENES

HERE = Path(__file__).parent
SAMPLES = {5: 40}  # paths per pixel, 24 elsewhere
if __name__ == "__main__":
    preview = "--preview" in sys.argv
    pick = [int(a) for a in sys.argv[1:] if a.isdigit()] or list(SCENES)
    size = (960, 600) if preview else (3840, 2400)
    if "--anchors" in sys.argv:
        for n in pick:
            old = json.loads((HERE / f"plates/fig{n}.json").read_text())
            new = SCENES[n]((3840, 2400), 1).anchors()
            worst = max(abs(a - b) for k in new for p, q in zip(new[k], old[k]) for a, b in zip(p, q))
            same = new.keys() == old.keys() and worst < 1e-5
            print(f"figure {n}: {len(new)} anchors, largest shift {worst:.1e} of the page", "PASS" if same else "FAIL")
            if not same:
                sys.exit(1)
        sys.exit()
    for n in pick:
        out = HERE / (".cache/preview" if preview else ".cache/plates") / f"fig{n}.png"
        SCENES[n](size, 10 if preview else SAMPLES.get(n, 24)).render(out)
        if not preview:
            plate = Image.open(out).convert("RGBA")
            page = Image.new("RGBA", plate.size, HEX["page"])
            page.alpha_composite(plate)
            (HERE / "plates").mkdir(exist_ok=True)
            page.convert("RGB").save(HERE / f"plates/fig{n}.jpg", quality=94, subsampling=0)
            (HERE / f"plates/fig{n}.json").write_text(out.with_suffix(".json").read_text())
        print("plate", out, flush=True)
