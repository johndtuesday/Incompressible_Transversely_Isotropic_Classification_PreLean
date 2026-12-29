"""Render the manuscript's vector drawings as GitHub previews on white pages."""
from pathlib import Path
import fitz

base = Path(__file__).resolve().parents[1]
out = base / 'docs/images'
out.mkdir(parents=True,exist_ok=True)
for name in ['specimen','leads','sixmeasures','sixcounts']:
    with fitz.open(base / 'paper/figures' / (name + '.pdf')) as file:
        scale = 1680 / file[0].rect.width
        pix=file[0].get_pixmap(matrix=fitz.Matrix(scale,scale), alpha=False)
        pix.save(out/(name+'.png'))
