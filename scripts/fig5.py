"""Reconstruct the Fig. 5 area ratios from the digitized markers in this project."""
from pathlib import Path
import csv
from statistics import NormalDist
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/processed'
FIG = ROOT / 'figures'
W = 200.0
STATES = ['before', 'after']
SIDES = ['red', 'blue']


def load():
    tab = np.genfromtxt(ROOT/'data/digitized/fig5.csv', delimiter=',', names=True,
                        dtype=None, encoding='utf8')
    curves = {}
    for state in STATES:
        for side in SIDES:
            rows=tab[(tab['sideband']==side)&(tab['cooling']==state)]
            x,y=rows['frequency_kHz'],rows['excitation']
            assert x.size==50 and np.max(abs(x-(np.arange(50)*15-342.5))) < .3
            curves[state,side]=x,y,rows['representative_sigma'][0]
    return curves


def weights(x,half):
    """Integrate linear basis functions. The same weights propagate point noise."""
    lo,hi = (-half,half) if half else (x[0],x[-1])
    assert x[0] <= lo < hi <= x[-1]
    grid = np.r_[lo,x[(lo<x)&(x<hi)],hi]
    w=np.array([np.trapezoid(np.interp(grid,x,v),grid) for v in np.eye(len(x))])
    assert np.isclose(w.sum(),hi-lo) and min(w)>=0
    return w


def estimate(curves,state,half):
    area,err,scatter,means={}, {}, {}, {}
    for side in SIDES:
        x,y,s=curves[state,side]
        w=weights(x,half)
        area[side]=w@y
        err[side]=np.linalg.norm(w)*s
        outer=y[abs(x)>W]
        scatter[side]=outer.std(ddof=1)
        means[side]=outer.mean()
    ar,ab=area.values()
    sr,sb=err.values()
    r=ar/ab
    dr=np.hypot(sr,r*sb)/ab
    # One-sided Gaussian test of Ar - q Ab, assuming known, independent errors.
    z=NormalDist().inv_cdf(.95)
    a=ab**2-z**2*sb**2
    if a<=0: raise ValueError('Blue area too uncertain for a finite ratio bound')
    upper=(ar*ab+np.sqrt((ar*ab)**2-a*(ar**2-z**2*sr**2)))/a
    return dict(state=state,half_kHz=half or 'full',Ar_kHz=ar,Ab_kHz=ab,
                sr_kHz=sr,sb_kHz=sb,R=r,sigma_R=dr,nbar=r/(1-r),P0=1-r,
                upper_R95=upper,upper_n95=upper/(1-upper) if upper<1 else np.inf,
                red_outer_sd=scatter['red'],blue_outer_sd=scatter['blue'],
                red_outer_mean=means['red'],blue_outer_mean=means['blue'])


def save_table(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def analyze(curves):
    results=[estimate(curves,state,h) for state in STATES
             for h in (150,175,W,225,250,300,None)]
    save_table('fig5_windows.csv',results)
    rows=[r for r in results if r['half_kHz']==W]
    cool=rows[1]
    spread=cool['red_outer_sd']
    offsets=[]
    for b in np.linspace(-spread,spread,201):
        rec=dict(b_red=b)
        for mult,name in [(-1,'low'),(0,'nominal'),(1,'high')]:
            ab=cool['Ab_kHz']-2*W*mult*cool['blue_outer_sd']
            ratio=(cool['Ar_kHz']-2*W*b)/ab
            rec['R_blue_'+name]=ratio
            rec['n_blue_'+name]=ratio/(1-ratio)
        offsets.append(rec)
    save_table('fig5_baseline.csv',offsets)
    for row in rows:
        print(row)
        state=row['state']
        # Recalculate on the nominal grid, then perturb each vertical scale
        # by +/-0.0003. These are numerical sensitivity tests, not noise models.
        nom={(k,s):(np.arange(50)*15-342.5,y,sig) for (k,s),(x,y,sig) in curves.items()}
        print('grid shift in R',estimate(nom,state,W)['R']-row['R'])
        ar,ab=row['Ar_kHz'],row['Ab_kHz']
        print('vertical perturbation in R',[(ar+d)/(ab-d)-row['R'] for d in (-.12,.12)])
    return rows,offsets,results


def figures(curves,rows,offsets,results):
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#798591','axes.linewidth':.65,
                         'axes.labelcolor':'#1e2f40','xtick.color':'#354559',
                         'ytick.color':'#354559','pdf.fonttype':42,'axes.titlepad':5})
    red,blue,ink,teal='#bc3f29','#225aa1','#172637','#007469'
    fig,axes=plt.subplots(1,2,figsize=(6.95,2.43))
    fig.subplots_adjust(left=.088,right=.988,top=.775,bottom=.215,wspace=.22)
    qref=.03/1.03
    for ax,state,title in zip(axes,STATES,['(a)   Before cooling','(b)   After 10 ms']):
        ax.axvspan(-W,W,color='#ebf1f5',zorder=0)
        ax.axhline(0,color='#788390',lw=.7)
        for side,color,marker,off in [('blue',blue,'o',-305),('red',red,'^',-255)]:
            x,y,sigma=curves[state,side]
            ax.scatter(x,y,c=color,marker=marker,s=12,label=side.capitalize(),linewidths=0,zorder=3)
            ax.errorbar(off,.37 if state=='before' else .15,yerr=sigma,c=color,
                        capsize=2.4,elinewidth=1.1,fmt='none')
        if state=='after':
            x,y,_=curves[state,'blue']
            ax.plot(x,y*qref,lw=1.35,color=ink,label='Red predicted from published mean',zorder=2)
        ax.set_title(title,loc='left',fontsize=9.6,fontweight='bold',color=ink)
        ax.set_ylim((-.067,.46) if state=='before' else (-.056,.208))
        ax.set_xticks([-300,-150,0,150,300])
        ax.set_xlim(-360,410)
        ax.set_xlabel('Local frequency (kHz)',labelpad=2)
        ax.tick_params(labelsize=8,length=3)
    axes[0].set_ylabel('Mean excitation',labelpad=2)
    fig.legend(*axes[1].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False,
               bbox_to_anchor=(.51,1.025),handletextpad=.5,columnspacing=1.7,fontsize=8.4)
    fig.savefig(FIG/'fig5_spectra.pdf')
    plt.close(fig)

    fig,axes=plt.subplots(1,2,figsize=(6.95,2.26))
    fig.subplots_adjust(left=.093,right=.982,bottom=.24,top=.84,wspace=.345)
    ax=axes[0]
    b=np.array([r['b_red'] for r in offsets])
    low,base,high=[np.array([r['n_blue_'+key] for r in offsets]) for key in ['low','nominal','high']]
    ax.fill_between(b,low,high,color='#c8e3de')
    ax.plot(b,base,color=teal,lw=1.6)
    ax.axhline(0,color=ink,lw=.7)
    ax.axvline(0,color=ink,lw=.65,ls=':')
    ax.scatter(0,rows[1]['nbar'],color=ink,s=18,zorder=5)
    ax.set(xlim=(-.019,.019),ylim=(-.4,1.45),yticks=[-.3,0,.4,.8,1.2],
           xticks=[-.015,-.01,-.005,0,.005,.01,.015],xticklabels=['−1.5','−1','−0.5','0','0.5','1','1.5'])
    ax.set_xlabel('Subtracted red offset (percentage points)',fontsize=8.3)
    ax.set_ylabel(r'Inferred $\bar{n}$',labelpad=2)
    ax.set_title('(a)   Residual baseline',loc='left',fontsize=9.6,fontweight='bold',color=ink)
    ax=axes[1]
    trials=[r for r in results if r['state']=='after' and r['half_kHz']!='full']
    ax.plot([r['half_kHz'] for r in trials],[r['nbar'] for r in trials],'-o',color=teal,ms=4,lw=1.15)
    ax.scatter(W,rows[1]['nbar'],c=ink,s=18,zorder=3)
    ax.axhline(.03,color='#965628',ls='--',lw=1.1)
    ax.text(298,.033,'Published mean',ha='right',va='bottom',color='#87451d',fontsize=7.6)
    ax.set(xlim=(143,307),ylim=(0,.13),xticks=[150,175,200,225,250,300],yticks=[0,.03,.06,.09,.12])
    ax.set_xlabel('Integration half-width (kHz)',fontsize=8.3)
    ax.set_ylabel(r'Inferred $\bar{n}$',labelpad=2)
    ax.set_title('(b)   Window choice',loc='left',fontsize=9.6,fontweight='bold',color=ink)
    for ax in axes:
        ax.tick_params(labelsize=8,length=3)
    fig.savefig(FIG/'fig5_sensitivity.pdf')
    plt.close(fig)


if __name__=='__main__':
    OUT.mkdir(parents=True,exist_ok=True)
    FIG.mkdir(exist_ok=True)
    data=load()
    figures(data,*analyze(data))
