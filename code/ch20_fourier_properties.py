"""Chapter 20 lab: properties of the Fourier transform, checked numerically.

Run:  python3 ch20_fourier_properties.py
Standard library only.
"""
import cmath
import math

def z(v):
    return 0.0 if abs(v) < 1e-6 else v

def ft(x, w, lo, hi, n=40000):
    d = (hi - lo) / n
    return sum(x(lo + (i + 0.5) * d) * cmath.exp(-1j * w * (lo + (i + 0.5) * d)) for i in range(n)) * d

sinc = lambda v: 1.0 if v == 0 else math.sin(math.pi * v) / (math.pi * v)
W = lambda f: 2 * math.pi * f
cs = lambda c: f"{z(c.real):8.4f}{z(c.imag):+8.4f}j"
deg = math.degrees

e2 = lambda t: math.exp(-2 * t) if t >= 0 else 0.0

# ---- 1. Time shift -----------------------------------------------------
t0, w = 0.5, 3.0
Xs = ft(lambda t: e2(t - t0), w, 0, 25)
X = ft(e2, w, 0, 25)
print("time shift: x = e^(-2t)u(t), t0 = 0.5, w = 3")
print(f"  X shifted: |.| = {abs(Xs):.4f}, phase = {deg(cmath.phase(Xs)):8.2f} deg")
print(f"  X        : |.| = {abs(X):.4f}, phase = {deg(cmath.phase(X)):8.2f} deg;  minus w t0 in degrees: {-deg(w * t0):.2f}")
print(f"  e^(-j w t0) X = {cs(cmath.exp(-1j * w * t0) * X)}   X shifted = {cs(Xs)}")

# ---- 2. Time scaling ---------------------------------------------------
rect = lambda t: 1.0 if abs(t) < 0.5 else 0.0
print("\nscaling: x(2t) with x = rect; X(f) at f = 0, 1, 2 (formula (1/2) sinc(f/2))")
print("  numerical:", [round(z(ft(lambda t: rect(2 * t), W(f), -0.25, 0.25).real), 4) for f in (0, 1, 2)])
print("  formula  :", [round(z(0.5 * sinc(f / 2)), 4) for f in (0, 1, 2)])

# ---- 3. Modulation: x(t) cos(2 pi 10 t) --------------------------------
xm = lambda t: rect(t) * math.cos(2 * math.pi * 10 * t)
print("\nmodulation: rect * cos(2 pi 10 t); X(f) at f = 0, 9.5, 10, 10.5")
print("  numerical:", [round(z(ft(xm, W(f), -0.5, 0.5, 80000).real), 4) for f in (0, 9.5, 10, 10.5)])
print("  (1/2)[sinc(f-10) + sinc(f+10)]:", [round(z(0.5 * (sinc(f - 10) + sinc(f + 10))), 4) for f in (0, 9.5, 10, 10.5)])

# ---- 4. Differentiation: x = t e^{-t} u(t) ---------------------------
x4 = lambda t: t * math.exp(-t) if t >= 0 else 0.0
dx4 = lambda t: (1 - t) * math.exp(-t) if t >= 0 else 0.0
w = 1.0
print("\ndifferentiation at w = 1:")
print(f"  X(1)           = {cs(ft(x4, w, 0, 40))}   exact 1/(1+j)^2 = {cs(1 / (1 + 1j) ** 2)}")
print(f"  FT of dx/dt    = {cs(ft(dx4, w, 0, 40))}   j w X        = {cs(1j * w * ft(x4, w, 0, 40))}")

# ---- 5. Convolution: rect * rect = triangle ----------------------------
tri = lambda t: max(0.0, 1 - abs(t))
print("\nconvolution: FT of the triangle at f = 0, 0.5, 1 against sinc^2(f)")
print("  numerical:", [round(z(ft(tri, W(f), -1, 1).real), 4) for f in (0, 0.5, 1)])
print("  sinc^2   :", [round(z(sinc(f) ** 2), 4) for f in (0, 0.5, 1)])

# ---- 6. Parseval -------------------------------------------------------
print("\nParseval for x = e^(-t) u(t): energy 0.5")
Wmax, n = 20000.0, 2000000
d = 2 * Wmax / n
I = sum(1 / (1 + (-Wmax + (i + 0.5) * d) ** 2) for i in range(n)) * d
print(f"  (1/2pi) integral of |X|^2 over |w| < {Wmax:g}: {I / (2 * math.pi):.5f}")
L, n = 2000.0, 800000
d = 2 * L / n
E = sum(sinc(-L + (i + 0.5) * d) ** 2 for i in range(n)) * d
print(f"energy of sinc(t) over |t| < {L:g}: {E:.5f}  (rect of width 1 has energy 1)")

# ---- 7. Real signals: X(-w) = conj X(w) --------------------------------
Xp, Xm = ft(e2, 3.0, 0, 25), ft(e2, -3.0, 0, 25)
print(f"\nX(3) = {cs(Xp)}   X(-3) = {cs(Xm)}   conj X(3) = {cs(Xp.conjugate())}")
