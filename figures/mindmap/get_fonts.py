"""Prepare the Roboto files used by make_litmap.py (run once from figures/mindmap).

    npm install @fontsource/roboto@5.0.8
    python get_fonts.py

Copies the latin and greek .woff2 files (embedded in the SVG) and converts the
latin .woff files to .ttf (used only to measure text for wrapping) into fonts/.
Roboto is distributed under the Apache License 2.0.
"""
import shutil
from pathlib import Path
from fontTools.ttLib import TTFont

SRC = Path("node_modules/@fontsource/roboto/files")
OUT = Path(__file__).resolve().parent / "fonts"
OUT.mkdir(exist_ok=True)
for w in (400, 500, 700):
    for sub in ("latin", "greek"):
        shutil.copy(SRC / f"roboto-{sub}-{w}-normal.woff2", OUT)
    f = TTFont(SRC / f"roboto-latin-{w}-normal.woff"); f.flavor = None; f.save(OUT / f"Roboto-{w}.ttf")
print("fonts written to", OUT)
