"""Verify Section 3 for coherent square pulses, using only Python's standard library.

Run with python3 checks/check_sideband_ratio.py. All angular frequencies are
in units of |eta| Omega_0 and durations are in units of 1/(|eta| Omega_0).
"""
from math import fsum, hypot, isclose, pi, sin, sqrt

TOL = 1e-8


def excitation(omega, delta, duration):
    """Return the population transferred from S to D for one number state."""
    if omega == 0:
        return 0.0
    generalized = hypot(omega, delta)
    return (omega / generalized * sin(generalized * duration / 2)) ** 2


def check():
    """Compare independently summed spectra with the thermal ratio identity."""
    worst = 0.0
    count = 0
    for mean in (0.0, 0.03, 0.5, 1.0, 10.0, 50.0):
        q = mean / (mean + 1)
        cutoff = 0
        while q ** (cutoff + 1) >= TOL:
            cutoff += 1
        tail = q ** (cutoff + 1)
        weights = [(1 - q) * q**n for n in range(cutoff + 1)]
        if not isclose(fsum(weights) + tail, 1.0, rel_tol=1e-14):
            raise ArithmeticError("Thermal weights failed normalization")
        for duration in (0.05, 1.0, pi, 5.2):
            for delta in (0.0, 0.5, 1.5, -3.2):
                red, blue = [
                    fsum(p * excitation(sqrt(n + shift), delta, duration)
                         for n, p in enumerate(weights))
                    for shift in (0, 1)
                ]
                # The unmatched last blue term is at most (1-q) q^(N+1).
                error = abs(red - q * blue)
                if error > (1 - q) * tail + 1e-14:
                    raise ArithmeticError((mean, duration, delta, red, blue))
                if mean == 0 and delta == 0 and duration == pi:
                    if red != 0 or not isclose(blue, 1.0, rel_tol=1e-14):
                        raise ArithmeticError("Ground-state pi-pulse check failed")
                worst = max(worst, error)
                count += 1
    print(f"{count} cases passed. Maximum absolute |P_red - q P_blue| = {worst:.3g}")


if __name__ == "__main__":
    check()
