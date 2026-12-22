"""Merge the Latin and Greek subsets of IBM Plex Sans (OFL 1.1) into TTF files.

Usage: build_fonts.py <unpacked @fontsource/ibm-plex-sans package> . Needed only
to rebuild the files next to this script. The merged fonts carry another family
name because "Plex" is a reserved font name under the licence.
"""
import sys
import tempfile
from pathlib import Path

from fontTools import merge
from fontTools.ttLib import TTFont

src, here = Path(sys.argv[1]) / "files", Path(__file__).parent
for weight, style, label in [(400, "normal", "Regular"), (500, "normal", "Medium"),
                             (600, "normal", "SemiBold"), (400, "italic", "Italic")]:
    with tempfile.TemporaryDirectory() as tmp:
        parts = []
        for subset in ("latin", "latin-ext", "greek"):
            f = TTFont(src / f"ibm-plex-sans-{subset}-{weight}-{style}.woff")
            f.flavor = None
            for tag in ("GSUB", "GPOS", "GDEF"):
                if tag in f:
                    del f[tag]
            parts.append(str(Path(tmp) / f"{subset}.ttf"))
            f.save(parts[-1])
        out = merge.Merger().merge(parts)
    for n in out["name"].names:
        if n.nameID in (1, 16):
            n.string = "Atlas Sans"
        elif n.nameID in (2, 17):
            n.string = label
        elif n.nameID in (3, 4, 6):
            n.string = "AtlasSans-" + label
    out["OS/2"].usWeightClass = weight
    out.save(here / f"AtlasSans-{label}.ttf")
