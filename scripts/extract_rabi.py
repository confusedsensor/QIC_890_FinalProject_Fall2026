"""Recover both Fig. 4.4 series from Slodicka's 2013 Innsbruck thesis."""
import csv
from pathlib import Path
import sys
import numpy as np
import pymupdf

ROOT=Path(__file__).resolve().parents[1]


def extract(source):
    with pymupdf.open(source) as doc:
        page=doc[56]  # printed page 47
        if 'Figure 4.4' not in page.get_text():
            raise ValueError('Expected the 2013 Innsbruck dissertation, PDF page 57')
        paths=page.get_drawings()
    ticks=[p['rect'] for p in paths if p['type']=='s' and len(p['items'])==1
           and abs(max(p['rect'].height,p['rect'].width)-2.78)<0.02]
    dots=[p['rect'] for p in paths if p['type']=='f' and len(p['items'])==8
          and abs(p['rect'].width-2.64)<0.02]
    rows=[]
    for name,bottom,labels,count in [('doppler',254.10,np.arange(0,201,50),199),
                                      ('sideband',436.54,np.arange(0,601,100),60)]:
        xt=sorted(t.x0 for t in ticks if t.height>2 and abs(t.y1-bottom)<0.1)
        yt=sorted((t.y0 for t in ticks if t.width>2 and t.x0<180 and
                   bottom-146<t.y0<bottom+0.1),reverse=True)
        assert len(xt)==len(labels) and len(yt)==6
        tmap=np.poly1d(np.polyfit(xt,labels,1))
        pmap=np.poly1d(np.polyfit(yt,np.linspace(0,1,6),1))
        markers=sorted((r.x0+r.width/2,r.y0+r.height/2) for r in dots
                       if bottom-146<r.y0+r.height/2<bottom+0.1)
        assert len(markers)==count
        print(name,len(markers),'max tick residuals (us, probability)',
              max(abs(tmap(xt)-labels)),max(abs(pmap(yt)-np.linspace(0,1,6))))
        for x,y in markers:
            rows.append([name,*[f'{a:.8f}' for a in (tmap(x),pmap(y),x,y)]])
    path=ROOT/'data/digitized/fig44.csv'
    with path.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['preparation','time_us','excitation','x_pt','y_pt'])
        w.writerows(rows)


if __name__=='__main__':
    extract(sys.argv[1])
