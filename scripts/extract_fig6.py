"""Digitize the main plot and inset of Fig. 6 in APS PRA 85, 043401 (2012)."""
import sys
from pathlib import Path
import numpy as np
import pymupdf as pdf

DEST = Path(__file__).resolve().parents[1] / 'data/digitized'


def fit_axis(ticks, labels):
    transform = np.poly1d(np.polyfit(ticks, labels, 1))
    print("Max absolute tick residual", np.max(abs(transform(ticks)-labels)))
    return transform


def extract(filename):
    with pdf.open(filename) as paper:
        paths = paper[3].get_drawings()

    def strokes(count):
        # The APS PDF stores each tick group as a single stroked path.
        group, = [d for d in paths if d['type']=='s' and len(d['items'])==count]
        return group['items']

    def markers(diameter):
        dots = [(r.x0+r.width/2, r.y0+r.height/2)
                for d in paths if d['type']=='f' and len(d['items'])==8
                for r in [d['rect']] if abs(r.width-diameter)<0.02 and r.x0>330]
        return np.array(sorted(dots))

    # Identify major ticks on the bottom and left of the main plot.
    lines=strokes(124)
    nx=fit_axis([a.x for _,a,b in lines if a.x==b.x and a.y>210 and abs(a-b)>2],
                np.arange(0,51,10))
    vis=fit_axis([a.y for _,a,b in lines if a.y==b.y and a.x<337 and abs(a-b)>2],
                 np.arange(3,11)/10)
    dots=markers(3.673)
    assert dots.shape==(6,2)
    # Each main point has six segments (horizontal span, caps, vertical span,
    # caps). Exclude the smooth curve that follows the six error-bar groups.
    group=strokes(150)
    rows=[]
    for j,(x,y) in enumerate(dots[::-1]):
        _,l,r=group[6*j]
        _,t,b=group[6*j+3]
        assert abs(l.y-y)<.04 and abs(t.x-x)<.04
        assert abs((l.x+r.x)/2-x)<.04 and abs((t.y+b.y)/2-y)<.04
        rows.append([nx(x),abs(nx(l.x)-nx(r.x))/2,vis(y),abs(vis(t.y)-vis(b.y))/2,x,y])
    np.savetxt(DEST/'fig6.csv',rows[::-1],delimiter=',',fmt='%.8f',comments='',
               header='n_per_mode,sigma_n,visibility,sigma_visibility,x_pt,y_pt')

    # The inset has labelled counts on its right edge, in steps of 200.
    ticks=strokes(122)
    u=fit_axis([a.x for _,a,b in ticks if a.x==b.x and a.y>131 and abs(a-b)>1],
               np.arange(0,121,20))
    right=[a.y for _,a,b in ticks if a.x>542 and a.y==b.y and abs(a-b)>1]
    counts=fit_axis(right[::2],np.arange(0,601,200))
    dots=markers(1.002)
    assert dots.shape==(120,2)
    x,y=dots.T
    assert np.max(abs(u(x)-np.arange(1,121)))<.05
    np.savetxt(DEST/'fig6_inset.csv',np.c_[u(x),counts(y),x,y],delimiter=',',fmt='%.8f',
               comments='',header='piezo_arb,counts_per_100ms,x_pt,y_pt')


if __name__=='__main__':
    extract(sys.argv[1])
