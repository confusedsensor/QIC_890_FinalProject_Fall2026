"""Extract Fig. 5 vector objects from the supplied APS version, page 043401-3."""
from pathlib import Path
import csv
import sys
import numpy as np
import pymupdf as pdf

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "data/digitized/fig5.csv"


def extract(path):
    with pdf.open(path) as paper:
        paths = paper[2].get_drawings()
    # Bottom and left axes have labelled ticks every 100 kHz and 0.1.
    axes = [d for d in paths if d['rect'].x0 > 310 and len(d['items']) == 96]
    dots = [d for d in paths if d['rect'].x0 > 310 and len(d['items']) == 8
            and d['fill'] and abs(d['rect'].width - 2.3) < .02]
    if len(dots) != 200 or len(axes) != 2:
        raise ValueError('Expected the APS vector PDF of PRA 85, 043401 (2012).')
    rows = []
    for side, axis in zip(['red','blue'],sorted(axes,key=lambda a:a['rect'].y0)):
        rect = axis['rect']
        major = [(a,b) for op,a,b in axis['items'] if op == 'l' and abs(a-b)>2.3]
        xs = sorted(a.x for a,b in major if a.y > rect.y1-0.1 and a.x==b.x)
        ys = sorted((a.y for a,b in major if a.x < rect.x0+0.1 and a.y==b.y),reverse=True)
        assert len(xs)==8 and len(ys)==7
        fx = np.poly1d(np.polyfit(xs,np.arange(-300,401,100),1))
        fy = np.poly1d(np.polyfit(ys,np.arange(-1,6)/10,1))
        print(side, 'max tick residual (kHz, excitation)',
              abs(fx(xs)-np.arange(-300,401,100)).max(),abs(fy(ys)-np.arange(-1,6)/10).max())
        for when in ['before','after']:
            # Each panel has dark markers before and brighter markers after.
            series = [d['rect'] for d in dots if rect.contains(d['rect']) and
                      (max(d['fill']) > .5) == (when=='after')]
            assert len(series)==50
            # Read the actual cap positions, including the separately drawn red caps.
            # Caps belong to the same bar if their x coordinates coincide.
            # Determine the two x locations from the plotted bar positions.
            cx = {('red','before'):356.735,('red','after'):352.92,
                  ('blue','before'):367.86,('blue','after'):347.352}[side,when]
            yy=[a.y for d in paths for item in d['items'] if item[0]=='l'
                for a,b in [item[1:]] if a.y==b.y and abs((a.x+b.x)/2-cx)<.02
                and abs(abs(a.x-b.x)-3.318)<.01 and rect.y0<a.y<rect.y1]
            assert len(yy)==2
            sigma=abs(fy(yy[0])-fy(yy[1]))/2
            for r in sorted(series,key=lambda r:r.x0):
                x,y=(r.x0+r.x1)/2,(r.y0+r.y1)/2
                rows.append([side,when,*(f'{z:.8f}' for z in (x,y,fx(x),fy(y),sigma))])
    with DEST.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['sideband','cooling','x_pt','y_pt','frequency_kHz','excitation','representative_sigma'])
        w.writerows(rows)


if __name__=='__main__':
    extract(sys.argv[1])
