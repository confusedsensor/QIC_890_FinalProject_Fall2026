"""Fit resonant blue-sideband oscillations in Slodicka (2013), Fig. 4.4."""
from pathlib import Path
from itertools import product
import json
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/processed'
FIG = ROOT / 'figures'


def thermal(t_us, mean, f_khz, tol=1e-10):
    """Blue probability for a square pulse. Frequency is Omega_b,0 / (2 pi)."""
    q = mean/(1.0+mean)
    count = 1 if q == 0 else int(np.ceil(np.log(tol)/np.log(q)))
    n = np.arange(count)
    phases = np.outer(np.pi * 1e-3 * f_khz * np.asarray(t_us), np.sqrt(n+1))
    return np.sin(phases)**2 @ ((1-q) * q**n)


def predict(t, params):
    mean, freq, scale, offset = params
    return offset + scale * thermal(t, mean, freq)


def fit(t,y,variant):
    """Minimize unweighted squared residuals with multiple positive starting points."""
    size = {'unit':2, 'contrast':3, 'background':4}[variant]

    def unpack(p):
        return [*p, *[1.0,0.0][size-2:]]

    def residual(p):
        return predict(t,unpack(p)) - y

    fits=[]
    for mu,freq in product((.15,3.,12.),(1.,2.,4.,7.)):
        opt=least_squares(residual,[mu,freq,.9,0][:size],
                          bounds=([0,.1,0,0][:size],[40,15,1,.1][:size]),
                          max_nfev=200)
        if opt.success:
            fits.append(opt)
    best=min(fits,key=lambda r:r.cost)
    mean,freq,scale,bg=unpack(best.x)
    if bg+scale>1+1e-6:
        raise ValueError('Unphysical background plus contrast')
    return dict(nbar=mean,f_kHz=freq,contrast=scale,offset=bg,
                rms_probability=np.sqrt(2*best.cost/len(t)))


def run():
    data=np.genfromtxt(ROOT/'data/digitized/fig44.csv',delimiter=',',names=True,
                       dtype=None,encoding='utf8')
    OUT.mkdir(parents=True,exist_ok=True)
    FIG.mkdir(parents=True,exist_ok=True)
    results={}
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#8395a5','axes.linewidth':.65,
                         'axes.labelcolor':'#152f43','xtick.color':'#354559',
                         'ytick.color':'#354559','pdf.fonttype':42,'xtick.labelsize':8,
                         'ytick.labelsize':8})
    fig,axes=plt.subplots(1,2,figsize=(6.95,2.12),sharey=True)
    fig.subplots_adjust(left=.088,right=.975,bottom=.235,top=.82,wspace=.115)
    for ax,name,count,title,color,xmax in zip(axes,['doppler','sideband'],[199,60],
            ['(a)   Doppler cooling','(b)   Sideband cooling, 7 ms'],['#1e6596','#008375'],[200,600]):
        series=data[data['preparation']==name]
        t=series['time_us']
        y=series['excitation']
        assert len(t)==count and np.all(np.diff(t)>0)
        fits={v:fit(t,y,v) for v in ('contrast','unit','background')}
        main=fits['contrast']
        params=[main[key] for key in ('nbar','f_kHz','contrast','offset')]
        center=predict(t,params)
        # Check convergence on the observed time grid with a tighter tail cutoff.
        tighter=params[2]*thermal(t,*params[:2],tol=1e-13)
        fits['max_change_tighter_cutoff']=float(np.max(abs(center-tighter)))
        assert fits['max_change_tighter_cutoff'] < 1.01e-10
        results[name]=fits
        np.savetxt(OUT/f'rabi_{name}.csv',np.c_[t,y,center,y-center],
                   delimiter=',',header='time_us,excitation,fit,residual',comments='',fmt='%.10g')
        fine=np.linspace(0,xmax,901)
        ax.scatter(t,y,s=8 if name=='doppler' else 11,edgecolors='none',color=color,alpha=.85)
        ax.plot(fine,predict(fine,params),color='#15283a',lw=1.3)
        ax.set(xlim=(-.01*xmax,1.01*xmax),ylim=(-.035,1.05),
               xlabel='Pulse duration (µs)')
        ax.set_xticks(np.arange(0,xmax+1,50 if xmax==200 else 100))
        ax.set_axisbelow(True)
        ax.tick_params(length=3)
        ax.grid(axis='y',color='#dce4e9',lw=.6)
        ax.set_title(title,fontsize=9.5,color='#15283a',fontweight='bold',loc='left')
    axes[0].set_ylabel('Excitation probability')
    fig.savefig(FIG/'rabi_validation.pdf')
    plt.close(fig)
    (OUT/'rabi_fits.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))


if __name__=='__main__':
    run()
