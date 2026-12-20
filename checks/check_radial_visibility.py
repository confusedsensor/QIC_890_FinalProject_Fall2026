"""Check the visibility exponent against thermal oscillator matrix elements.

Run from the project root with python checks/check_radial_visibility.py.
This compares two independent evaluations of the thermal phase average.
"""
from pathlib import Path
import sys
import numpy as np
from scipy.constants import atomic_mass, hbar
from scipy.special import eval_laguerre
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.fig6 import beta, model, FREQ, K


def oscillator_sum(freq, nbar):
    """Thermal average of <l|exp(i Q x)|l> for a single projected mode."""
    q = nbar/(1+nbar)
    # Omitted weights sum to less than 1e-12.
    top = int(np.ceil(np.log(1e-12)/np.log(q))) if q else 1
    levels = np.arange(top)
    weights = (1-q)*q**levels
    # Round-trip wavevector projected onto this mode.
    Q = 2*K*np.cos(np.pi/4)
    length2 = hbar/(2*138*atomic_mass*2*np.pi*freq)
    arg = Q**2*length2
    return np.dot(weights, np.exp(-arg/2)*eval_laguerre(levels,arg))


if __name__=='__main__':
    deviations=[]
    for nbar in (0.,0.1,1.,1.71,5.,16.,24.5,39.,50.):
        value=np.prod([oscillator_sum(f,nbar) for f in FREQ])
        deviations.append(abs(value-model(nbar,1,beta(FREQ))))
    if max(deviations)>2.1e-12:
        raise ArithmeticError(deviations)
    print(f'Nine occupations checked. Max discrepancy {max(deviations):.3g}')
