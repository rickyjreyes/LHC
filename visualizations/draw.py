"""Draw the figures. python draw.py [1-6 ...] [--preview | --verify]

Writes figures/figN_*.png, .pdf and .svg. --preview writes small PNGs to
.cache/preview. --verify draws again and compares the pixels with figures/.
"""
import sys
from pathlib import Path

import numpy as np
from PIL import Image

from atlas import figures as F
from atlas.page import Page

FIGS = {1: ("spectra_and_residuals", 11.9), 2: ("log_phase_geometry", 12.8), 3: ("frozen_harmonic_validation", 13.7),
        4: ("background_identifiability", 13.7), 5: ("lhcb_controls_and_failed_transfer", 12.8),
        6: ("physical_origin_constraints", 14.35)}


def main(args):
    preview, verify, ok = "--preview" in args, "--verify" in args, True
    for n in [int(a) for a in args if a.isdigit()] or list(FIGS):
        name, height = FIGS[n]
        page = Page(n, name, height, preview)
        getattr(F, f"fig{n}")(page)
        if verify:
            old = Path(__file__).parent / f"figures/fig{n}_{name}.png"
            gap = np.abs(page.raster().astype(int) - np.asarray(Image.open(old).convert("RGB"), int)).max()
            ok &= gap <= 2
            print(f"figure {n}: largest pixel difference {gap} of 255", "PASS" if gap <= 2 else "FAIL", flush=True)
            continue
        page.save()
        print("figure", n, flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
