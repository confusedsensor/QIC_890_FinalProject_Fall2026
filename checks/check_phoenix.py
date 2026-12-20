"""Test the calibration against coherent dynamics retaining off-resonant terms.

Run python checks/check_phoenix.py from the extracted project root.
Internal levels S,D share one harmonic mode. Frequencies are in Hz, so the
propagator is exp(-2 pi i (H/h) t). No optical reset is applied in this test.
"""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.linalg import expm, eigh
from scipy.optimize import minimize_scalar

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from scripts.phoenix import coupling, transfer


def evaluate(p,dim):
    x0,eta=coupling(p['frequency_kHz'],p['mass_u'],p['wavelength_nm'],p['example_angle_deg'])
    f=p['frequency_kHz']*1000
    tc=p['reference_carrier_us']*1e-6
    fc=1/(2*tc)
    a=np.diag(np.sqrt(np.arange(1,dim)),1)
    displacement=expm(1j*eta*(a+a.T))
    ratio=abs(displacement[0,1]/displacement[0,0])
    np.testing.assert_allclose(ratio,eta,rtol=1e-10)
    tp=tc/eta
    np.testing.assert_allclose(transfer(tp*1000,tp*1000,0.),1,atol=1e-13)
    motional=np.diag(f*np.arange(dim))
    drive=fc*displacement/(2*abs(displacement[0,0]))
    def probability(offset):
        detuning=-f+offset
        matrix=np.block([[motional,drive.conj().T],[drive,motional-np.eye(dim)*detuning]])
        d,v=eigh(matrix)
        return abs((v[dim,:]*v[1,:].conj()) @ np.exp(-2j*np.pi*d*tp))**2
    estimate=fc**2/(2*f)
    # Search within the central lobe around the perturbative prediction.
    half=0.65*eta*fc
    result=minimize_scalar(lambda off:-probability(off),bounds=(estimate-half,estimate+half),
                           method='bounded')
    assert result.success
    return np.array([estimate,result.x,-result.fun,probability(0)])


if __name__=='__main__':
    config=json.loads((ROOT/'config/phoenix.json').read_text())
    small=evaluate(config,8)
    large=evaluate(config,12)
    np.testing.assert_allclose(small,large,rtol=1e-6,atol=1e-7)
    report=dict(zip(['perturbative_Hz','peak_shift_Hz','P_at_peak','P_unshifted'],large))
    print(report)
    (ROOT/'data/processed/phoenix_check.json').write_text(json.dumps(report,indent=2)+'\n')
