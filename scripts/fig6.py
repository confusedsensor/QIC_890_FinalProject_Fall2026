"""Reproduce the radial visibility model, residuals, and separate fringe check."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.constants import hbar, atomic_mass
from scipy.optimize import least_squares, brentq
from scipy.stats import chi2

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/digitized'
OUT=ROOT/'data/processed'
FIG=ROOT/'figures'
FREQ=np.array([1.75,1.71])*1e6
MASS=138*atomic_mass
K=2*np.pi/493e-9


def beta(freq):
    """Exponent coefficient for two independent modes each projected at 45 degrees."""
    return 2*K**2*np.mean(hbar/(2*MASS*2*np.pi*freq))


def model(x,c,b):
    return c*np.exp(-b*(2*x+1))


def fit(data,b):
    """Profile out the true occupations, treating both coordinates as noisy."""
    n,sn,v,sv=data.T

    def residual(x,c):
        return np.r_[(n-x)/sn,(v-model(x,c,b))/sv]

    def profile(c):
        result=least_squares(residual,n,args=(c,),bounds=(0,np.inf))
        assert result.success
        return 2*result.cost

    res=least_squares(lambda p: residual(p[1:],p[0]),np.r_[.9,n],
                      bounds=(0,np.r_[1,np.full(len(n),np.inf)]))
    assert res.success
    c=res.x[0]
    dev=2*res.cost
    target=lambda a: profile(a)-dev-1
    lo=brentq(target,0,c)
    hi=brentq(target,c,1)
    return c,lo,hi,dev,res.x[1:]


def fringe(u,p):
    return p[0]+p[1]*np.cos(p[3]*u)+p[2]*np.sin(p[3]*u)


def fit_inset(u,y):
    # Initialize from the dominant non-DC discrete Fourier component.
    w=2*np.pi*(1+np.argmax(abs(np.fft.rfft(y-y.mean()))[1:]))
    w/=len(u)*np.mean(np.diff(u))
    basis=np.c_[np.ones_like(u),np.cos(w*u),np.sin(w*u)]
    seed=np.r_[np.linalg.lstsq(basis,y,rcond=None)[0],w]
    result=least_squares(lambda p: fringe(u,p)-y,seed)
    assert result.success
    p=result.x
    cov=np.linalg.inv(result.jac.T@result.jac)*(2*result.cost)/(len(y)-len(p))
    amp=np.hypot(p[1],p[2])
    grad=np.r_[-amp/p[0]**2,p[1:3]/(amp*p[0]),0.]
    return p,amp/p[0],np.sqrt(grad@cov@grad)


def analyze():
    data=np.loadtxt(DATA/'fig6.csv',delimiter=',',skiprows=1,usecols=range(4))
    n,sn,v,sv=data.T
    b=beta(FREQ)
    c,lo,hi,dev,x=fit(data,b)
    df=len(n)-1
    yhat=model(n,c,b)
    assert abs(dev-np.sum(((x-n)/sn)**2+((model(x,c,b)-v)/sv)**2))<1e-8
    # Compare the text's first occupation with the printed point.
    alt=data.copy()
    alt[0,0]=1.1
    constant=beta(np.full(2,FREQ.mean()))
    cdeg=fit(data,constant)[0]
    grid=np.linspace(0,50,501)
    fixed=np.exp(-b*(2*n+1))
    c_vertical=np.sum(fixed*v/sv**2)/np.sum((fixed/sv)**2)
    u,y=np.loadtxt(DATA/'fig6_inset.csv',delimiter=',',skiprows=1,usecols=(0,1),unpack=True)
    p,vi,si=fit_inset(u,y)
    summary=dict(mass_u=138,freq_MHz=(FREQ/1e6).tolist(),sigma0_nm=np.sqrt(b/2)/K*1e9,
                 beta=b,C=c,C_low=lo,C_high=hi,chi2=dev,dof=df,p_value=chi2.sf(dev,df),
                 C_if_first_n_1_1=fit(alt,b)[0],C_vertical_only=c_vertical,
                 C_degenerate=cdeg,max_abs_visibility_change_degenerate_fixed_C=
                 max(abs(model(grid,c,b)-model(grid,c,constant))),
                 V0=model(0,c,b),zero_point_loss_fraction=1-np.exp(-b),
                 near_zero_slope=2*b*model(0,c,b),sigma_n_known_C=sv.mean()/(2*b*model(0,c,b)),
                 V_at_16=model(16,c,b),inset_V=vi,inset_V_se=si,
                 inset_coefficients=p.tolist(),inset_period=2*np.pi/p[3],
                 max_abs_residual=max(abs(v-yhat)),max_abs_standardized_vertical=max(abs((v-yhat)/sv)))
    print(json.dumps(summary,indent=2))
    (OUT/'fig6_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    np.savetxt(OUT/'fig6_residuals.csv',np.c_[data,yhat,v-yhat,x,model(x,c,b)],delimiter=',',
               header='n_measured,sigma_n,V_measured,sigma_V,V_at_measured_n,residual,n_profiled,V_at_profiled_n',
               fmt='%.9g',comments='')
    np.savetxt(OUT/'fig6_fringe.csv',np.c_[u,y,fringe(u,p),y-fringe(u,p)],delimiter=',',
               header='piezo_arb,counts_per_100ms,fit,residual',fmt='%.9g',comments='')
    return data,summary,u,y,p


def plot(data,summary,u,y,p):
    n,sn,v,sv=data.T
    b,c,lo,hi=[summary[key] for key in ('beta','C','C_low','C_high')]
    ink,blue,teal,warm='#162e42','#2159a0','#007668','#ab502c'
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#91a0aa','axes.linewidth':.65,
                         'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                         'pdf.fonttype':42,'xtick.labelsize':8,'ytick.labelsize':8,
                         'xtick.major.size':3,'ytick.major.size':3})
    fig,ax=plt.subplots(figsize=(6.85,1.65))
    fig.subplots_adjust(left=.098,right=.98,bottom=.285,top=.94)
    fine=np.linspace(0,120,900)
    ax.scatter(u,y,s=8,color=teal,alpha=.9,edgecolors='none',label='Inset data',zorder=3)
    ax.plot(fine,fringe(fine,p),lw=1.2,color=ink,label='Sinusoidal fit')
    ax.set(xlim=(0,120.5),ylim=(0,720),yticks=[0,200,400,600],
           xlabel='Piezo voltage (arb. units)',ylabel='Counts / 100 ms')
    ax.grid(axis='y',color='#e4e9ec',lw=.55)
    ax.set_axisbelow(True)
    fig.savefig(FIG/'fig6_fringe.pdf')
    plt.close(fig)

    fig,(a,r)=plt.subplots(1,2,figsize=(6.95,2.76),gridspec_kw={'width_ratios':[1.83,1]})
    fig.subplots_adjust(left=.078,right=.98,top=.838,bottom=.21,wspace=.37)
    grid=np.linspace(0,50,501)
    a.fill_between(grid,model(grid,lo,b),model(grid,hi,b),color='#c6dde8')
    a.plot(grid,model(grid,c,b),color=ink,lw=1.25)
    a.set(xlim=(-1,50),ylim=(.4,.969),xticks=np.arange(0,51,10),
          yticks=np.arange(.4,1,.1),ylabel='Fringe visibility',
          xlabel='Mean phonons per radial mode')
    a.set_title('(a)   Visibility and fitted model',loc='left',fontsize=9.6,
                fontweight='bold',color=ink,pad=7)
    r.set_title('(b)   Residuals',loc='left',fontsize=9.6,fontweight='bold',color=ink,pad=7)
    r.axvline(0,lw=.9,color=ink)
    r.set(yticks=np.arange(6),yticklabels=[f'{z:.2f}' for z in n],
          xlim=(-4.55,4.55),xticks=[-4,-2,0,2,4],ylim=(5.55,-.55),
          xlabel='Residual (percentage points)')
    r.set_ylabel(r'$\bar n$ per mode',labelpad=1)
    pred=model(n,c,b)
    for mask,col,mark,label in [(slice(3),teal,'o','Sideband cooled'),
                                (slice(3,6),warm,'s','Doppler cooled')]:
        kw=dict(fmt=mark,markersize=4.2,capsize=2.2,color=col,elinewidth=1,
                markeredgewidth=.9,zorder=3)
        a.errorbar(n[mask],v[mask],xerr=sn[mask],yerr=sv[mask],label=label,**kw)
        r.errorbar(100*(v-pred)[mask],np.arange(6)[mask],
                   xerr=100*sv[mask],**kw)
    a.legend(frameon=False,loc='lower left',fontsize=8,handlelength=1.25)
    for ax in [a,r]:
        ax.grid(axis='y',lw=.55,color='#e4e9ec')
        ax.set_axisbelow(True)
    fig.savefig(FIG/'fig6_visibility.pdf')
    plt.close(fig)


if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    FIG.mkdir(exist_ok=True)
    plot(*analyze())
