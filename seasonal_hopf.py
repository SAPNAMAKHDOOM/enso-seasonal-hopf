"""Floquet analysis of a seasonally forced linear recharge oscillator.

x = (T, h);  dx/dt = A(t) x,  A(t+P) = A(t),  P = 12 months
A(t) = [[ R(t),  gamma],
        [-alpha, -r(t)]]
R(t) = R0 + R1 cos(w t + phi1)   destabilizing (growth) term
r(t) = r0 + r1 cos(w t + phi2)   stabilizing (damping) term
Time unit: months. Stability: monodromy matrix M, multipliers mu_i.
"""
import numpy as np
from scipy.integrate import solve_ivp

P = 12.0
W = 2 * np.pi / P

def A(t, R0, r0, R1=0.0, r1=0.0, phi1=0.0, phi2=0.0, gamma=0.5, alpha=0.5):
    R = R0 + R1 * np.cos(W * t + phi1)
    r = r0 + r1 * np.cos(W * t + phi2)
    return np.array([[R, gamma], [-alpha, -r]])

def monodromy(**p):
    def rhs(t, y):
        return (A(t, **p) @ y.reshape(2, 2)).ravel()
    s = solve_ivp(rhs, [0, P], np.eye(2).ravel(), rtol=1e-10, atol=1e-12)
    return s.y[:, -1].reshape(2, 2)

def growth_rate(**p):
    """Floquet exponent (per month) = max Re(log mu)/P. Zero on the stability boundary."""
    mu = np.linalg.eigvals(monodromy(**p))
    return np.max(np.log(np.abs(mu) + 1e-300)) / P

def hopf_R0(r0, bracket=(-1.0, 1.0), **p):
    """Value of R0 where growth_rate = 0 (bisection) for fixed r0."""
    lo, hi = bracket
    f = lambda x: growth_rate(R0=x, r0=r0, **p)
    flo = f(lo)
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if np.sign(fm) == np.sign(flo): lo, flo = mid, fm
        else: hi = mid
    return 0.5 * (lo + hi)
