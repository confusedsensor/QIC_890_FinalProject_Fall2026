"""Predict coherent n=1 red-sideband pi times for a calibrated n=0 carrier."""
from pathlib import Path
import json
import csv
import numpy as np
from scipy.constants import atomic_mass, hbar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]


def coupling(f_khz, mass_u, wavelength_nm, theta_deg):
    """Return the ground-state rms length (m) and absolute projected eta."""
    if min(f_khz,mass_u,wavelength_nm)<=0:
        raise ValueError("Frequency, mass and wavelength must be positive")
    x0=np.sqrt(hbar/(2*mass_u*atomic_mass*2*np.pi*f_khz*1e3))
    projection=np.abs(np.cos(np.deg2rad(theta_deg)))
    eta=2*np.pi*x0/(wavelength_nm*1e-9)*np.where(projection<1e-14,0,projection)
    return x0,eta


def transfer(t_ms, t_pi_ms, detuning_hz):
    """Isolated, coherent rectangular pulse with angular Rabi rate pi/t_pi."""
    omega=np.pi/(t_pi_ms*1e-3)
    w=np.hypot(omega,2*np.pi*detuning_hz)
    return (omega/w*np.sin(w*t_ms*1e-3/2))**2


def run():
    params=json.loads((ROOT/'config/phoenix.json').read_text())
    angles=params['angles_deg']
    carriers=np.array(params['carrier_us'],float)
    example=params['example_angle_deg']
    tc=params['reference_carrier_us']
    if min(carriers)<=0 or tc<=0:
        raise ValueError('A carrier pi time must be positive')
    x0,eta=coupling(params['frequency_kHz'],params['mass_u'],params['wavelength_nm'],angles)
    if any(eta==0):
        raise ValueError('No finite red pi time for a perpendicular beam')
    tp=tc/(1000*eta[angles.index(example)])
    out=ROOT/'data/processed'
    out.mkdir(exist_ok=True,parents=True)
    with (out/'phoenix_pi_times.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['angle_deg','rms_length_nm','abs_eta','time_ratio','carrier_us',
                         'carrier_rabi_kHz','red_ms','red_rabi_Hz'])
        for a,e in zip(angles,eta):
            for t in carriers:
                writer.writerow([a,x0*1e9,e,1/e,t,500/t,t/(1000*e),5e5*e/t])
    print('rms length (nm)',x0*1e9,'eta',eta,'ratio',1/eta)
    print('example red pi (ms)',tp,'red Rabi rate (Hz)',500/tp)
    print('P at 0 and 100 Hz',transfer(tp,tp,np.array([0,100])))
    print('occupations 0,1,2 at example time',np.sin(np.pi/2*np.sqrt([0,1,2]))**2)

    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#8395a5','axes.linewidth':.65,
                         'axes.labelcolor':'#152f43','xtick.color':'#354559',
                         'ytick.color':'#354559','pdf.fonttype':42,'xtick.labelsize':8,
                         'ytick.labelsize':8})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(6.95,2.85),gridspec_kw={'width_ratios':[1.3,1]})
    fig.subplots_adjust(left=.08,right=.955,bottom=.20,top=.84,wspace=.34)
    palette=['#516186','#2681a5','#007566','#b45228']
    for i,(a,e) in enumerate(zip(angles,eta)):
        x=np.linspace(min(carriers),max(carriers),160)
        y=x/(1000*e)
        color=palette[i%len(palette)]
        ax.plot(x,y,lw=2 if a==example else 1.35,color=color)
        ax.text(x[-1]+1.6,y[-1],f'{a:g}°',va='center',color=color,fontsize=8)
    ax.scatter(tc,tp,s=23,c='#112b43',zorder=4,edgecolors='white',linewidths=.5)
    ax.set(xlim=(0,1.15*max(carriers)),ylim=(0,1.1*max(carriers)/(1000*min(eta))),
           xlabel=r'Carrier $\pi$ time ($\mu$s)',ylabel=r'Red-sideband $\pi$ time (ms)')
    ax.set_title('(a)   Beam angle to mode axis',loc='left',fontsize=9.5,fontweight='bold',pad=7)
    d=np.linspace(-2,2,401)*500/tp
    prob=transfer(tp,tp,d)
    bx.plot(d/1000,prob,color='#007566',lw=1.8)
    bx.axvline(0,color='#586575',lw=.8,ls=':',zorder=0)
    bx.set(xlim=(d[0]/1000,d[-1]/1000),ylim=(0,1.07),xlabel='Residual detuning (kHz)',
           ylabel='Transfer probability')
    bx.set_title(f'(b)   {tp*1000:.0f} µs pulse at {example:g}°',loc='left',fontsize=9.5,
                 fontweight='bold',pad=7)
    for a in (ax,bx):
        a.grid(axis='y',lw=.55,color='#e0e8ec')
        a.set_axisbelow(True)
    fig.savefig(ROOT/'figures/phoenix_timing.pdf')
    plt.close(fig)


if __name__=='__main__':
    run()
