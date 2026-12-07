"""Chapter 19 lab: the continuous-time Fourier transform by numerical integration.

Run:  python3 ch19_fourier_transform.py
Standard library only.
"""
import cmath
import math

def z(v):
    return 0.0 if abs(v) < 1e-9 else v

def ft(x, w, lo, hi, n=40000):
    """X(w) = integral of x(t) exp(-j w t) dt over [lo, hi] (midpoint rule)."""
    d = (hi - lo) / n
    return sum(x(lo + (i + 0.5) * d) * cmath.exp(-1j * w * (lo + (i + 0.5) * d)) for i in range(n)) * d

sinc = lambda v: 1.0 if v == 0 else math.sin(math.pi * v) / (math.pi * v)
cs = lambda c: f"{z(c.real):8.4f}{z(c.imag):+8.4f}j"

# ---- 1. One-sided exponential e^{-at} u(t), a = 2 ----------------------
a = 2.0
x1 = lambda t: math.exp(-a * t) if t >= 0 else 0.0
print("x(t) = e^(-2t) u(t):  X(w) numerical          1/(a + jw)")
for w in (0.0, 2.0, 10.0):
    print(f"  w = {w:4.1f}   {cs(ft(x1, w, 0, 20))}   {cs(1 / (a + 1j * w))}")

# ---- 2. Rectangular pulse of width 1, height 1 -------------------------
x2 = lambda t: 1.0 if abs(t) < 0.5 else 0.0
print("\nrect(t), width 1:  X(f) numerical, sinc(f); f = 0, 0.5, 1, 1.5, 2")
print("  numerical:", [round(z(ft(x2, 2 * math.pi * f, -0.5, 0.5).real), 4) for f in (0, 0.5, 1, 1.5, 2)])
print("  sinc(f)  :", [round(z(sinc(f)), 4) for f in (0, 0.5, 1, 1.5, 2)])

# ---- 3. Two-sided exponential e^{-a|t|} --------------------------------
x3 = lambda t: math.exp(-a * abs(t))
print("\ne^(-2|t|):  X(w) numerical and 2a/(a^2 + w^2) at w = 0, 2, 4")
print("  numerical:", [round(ft(x3, w, -15, 15, 60000).real, 4) for w in (0, 2, 4)])
print("  formula  :", [round(2 * a / (a * a + w * w), 4) for w in (0, 2, 4)])

# ---- 4. Synthesis: rebuild the pulse from its transform ----------------
def synth(F, t, n=20000):
    """x(t) = integral over |f| < F of sinc(f) cos(2 pi f t) df (the transform is real and even)."""
    d = 2 * F / n
    return sum(sinc(-F + (i + 0.5) * d) * math.cos(2 * math.pi * (-F + (i + 0.5) * d) * t) for i in range(n)) * d
print("\nsynthesis with |f| < F: x(0.25), x(0.5), x(0.75)   (rect has 1, 0.5 at the edge, 0)")
for F in (2, 10, 50):
    print(f"  F = {F:3d}: " + "  ".join(f"{synth(F, t):7.4f}" for t in (0.25, 0.5, 0.75)))

# ---- 5. Pulse train coefficients are samples of the transform ----------
tau, T0 = 0.2, 1.0
xp = lambda t: 1.0 if abs(t) < tau / 2 else 0.0
print("\npulse (A = 1, width 0.2 s): X(k f0)/T0 for f0 = 1 Hz, k = 0..5 (compare Chapter 18)")
print("  ", [round(z((ft(xp, 2 * math.pi * k / T0, -tau / 2, tau / 2) / T0).real), 4) for k in range(6)])
print("   0.2 sinc(0.2 k):", [round(z(0.2 * sinc(0.2 * k)), 4) for k in range(6)])

# ---- 6. Width against spectrum -----------------------------------------
print("\nfirst null of a rectangular pulse of width tau is at f = 1/tau:")
for tau in (1e-3, 1e-6):
    print(f"  tau = {tau:g} s -> first null at {1 / tau:g} Hz")
print("NRZ bit stream at 1 Mbit/s: Tb = 1 us, first null at", 1 / 1e-6, "Hz")
