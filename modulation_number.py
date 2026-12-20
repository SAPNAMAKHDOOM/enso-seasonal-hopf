"""Test: does one number, Lambda = R1 / (2|W - 2 w0|), control when the stability
boundary moves?  Toy linear recharge oscillator, seasonal growth rate R(t) only.
Run: python modulation_number.py   (about 30-60 s)"""
import numpy as np
from scipy.linalg import expm
P = 12.0; W = 2*np.pi/P; r0 = 0.05

def monodromy(R0, R1, g, a, N=240):
    dt = P/N; M = np.eye(2)
    for k in range(N):
        t = (k+0.5)*dt
        A = np.array([[R0 + R1*np.cos(W*t), g], [-a, -r0]])
        M = expm(A*dt) @ M
    return M

def growth(R0, R1, g, a):
    mu = np.linalg.eigvals(monodromy(R0, R1, g, a))
    return np.log(np.abs(mu).max())/P

def critical_shift(period, R1):
    w0 = 2*np.pi/period; g = a = np.sqrt(w0**2 + r0**2)
    lo, hi = -2.0, 2.0; flo = growth(lo, R1, g, a)
    for _ in range(40):
        m = 0.5*(lo+hi); fm = growth(m, R1, g, a)
        if np.sign(fm) == np.sign(flo): lo, flo = m, fm
        else: hi = m
    return 0.5*(lo+hi) - r0

if __name__ == "__main__":
    for period in (60, 48, 40, 34):
        w0 = 2*np.pi/period; det = 2*abs(W - 2*w0)
        print(period, [round(critical_shift(period, L*det), 3) for L in (0.8, 1.5, 2.5)])
