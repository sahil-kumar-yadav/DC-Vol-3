"""Chapter 8 lab: amplitude operations on signals.

Run:  python3 ch08_operations.py
Standard library only.
"""
import math
import random

def z(v):
    return 0.0 if abs(v) < 1e-12 else v

def trap(f, a, b, n=100000):
    h = (b - a) / n
    return h * (0.5 * f(a) + sum(f(a + i * h) for i in range(1, n)) + 0.5 * f(b))

# ---- 1. Scaling, inversion, offset -------------------------------------
x = lambda t: math.cos(2 * math.pi * t)
print("x(t) = cos(2 pi t); values of four signals at t = 0, 0.125, 0.25:")
rows = (("x", lambda t: x(t)), ("2 x", lambda t: 2 * x(t)),
        ("0.5 x", lambda t: 0.5 * x(t)), ("-x", lambda t: -x(t)),
        ("x + 1", lambda t: x(t) + 1))
for name, f in rows:
    print(f"  {name:6s}" + "".join(f"{z(f(t)):9.4f}" for t in (0, 0.125, 0.25)))
Pc = trap(lambda t: (x(t) + 1) ** 2, 0, 1)
print(f"power of cos(2 pi t) + 1 over one period: {Pc:.4f}  (0.5 + 1 = 1.5)")
for a in (2, 0.5):
    print(f"gain {a}: {20 * math.log10(a):6.2f} dB in amplitude, "
          f"{10 * math.log10(a * a):6.2f} dB in power")

# ---- 2. Energy of a scaled signal --------------------------------------
Ex = trap(lambda t: math.exp(-2 * t), 0.0, 30.0)
E3 = trap(lambda t: (3 * math.exp(-t)) ** 2, 0.0, 30.0)
print(f"\nx = e^(-t) u(t): Ex = {Ex:.5f};  3x: E = {E3:.5f};  9 Ex = {9 * Ex:.5f}")

# ---- 3. Energy of a sum: the cross term --------------------------------
c = lambda t: math.cos(2 * math.pi * t)
s = lambda t: math.sin(2 * math.pi * t)
print("\nOn 0 <= t <= 1:")
for name, f, g in (("cos, sin", c, s), ("cos, cos", c, c), ("cos, -cos", c, lambda t: -c(t))):
    Ef = trap(lambda t: f(t) ** 2, 0, 1)
    Eg = trap(lambda t: g(t) ** 2, 0, 1)
    Ec = trap(lambda t: f(t) * g(t), 0, 1)
    Es = trap(lambda t: (f(t) + g(t)) ** 2, 0, 1)
    print(f"  {name:10s} Ex = {Ef:.4f} Ey = {Eg:.4f} <x,y> = {z(Ec):7.4f} "
          f"E(x+y) = {z(Es):.4f}  Ex+Ey+2<x,y> = {z(Ef + Eg + 2 * Ec):.4f}")

# ---- 4. Product of two sinusoids ---------------------------------------
f1, f2 = 3.0, 5.0
worst = max(abs(math.cos(2 * math.pi * f1 * t) * math.cos(2 * math.pi * f2 * t)
                - 0.5 * (math.cos(2 * math.pi * (f2 - f1) * t)
                         + math.cos(2 * math.pi * (f1 + f2) * t)))
            for t in [i / 1000 for i in range(2001)])
print(f"\ncos(2 pi 3t) cos(2 pi 5t) vs (1/2)[cos(2 pi 2t) + cos(2 pi 8t)]: "
      f"largest difference {worst:.1e}")

# ---- 5. A gated sinusoid -----------------------------------------------
gate = lambda t: 1.0 if 0 <= t < 0.5 else 0.0
E_g = trap(lambda t: (gate(t) * math.cos(2 * math.pi * 5 * t)) ** 2, -0.5, 1.0, 300000)
print(f"gate (0 <= t < 0.5) times cos(2 pi 5t): E = {E_g:.4f}  (expected 0.25)")

# ---- 6. Difference and running sum -------------------------------------
xs = [1, 3, 2, 5, 4]
d = [xs[i] - (xs[i - 1] if i > 0 else 0) for i in range(len(xs))]
acc, run = [], 0
for v in d:
    run += v
    acc.append(run)
print(f"\nx[n]        = {xs}")
print(f"x[n]-x[n-1] = {d}")
print(f"running sum of that = {acc}")
h = 1e-6
t0 = 0.1
approx = (math.sin(2 * math.pi * (t0 + h)) - math.sin(2 * math.pi * (t0 - h))) / (2 * h)
print(f"d/dt sin(2 pi t) at t = 0.1: {approx:.5f};  2 pi cos(2 pi 0.1) = "
      f"{2 * math.pi * math.cos(2 * math.pi * t0):.5f}")

# ---- 7. Signal plus noise ----------------------------------------------
random.seed(8)
N = 20000
sig = [3 * math.cos(2 * math.pi * 5 * (i / 1000)) for i in range(N)]
noi = [random.gauss(0, 0.3) for _ in range(N)]
rec = [a + b for a, b in zip(sig, noi)]
P = lambda v: sum(a * a for a in v) / len(v)
print(f"\nPs = {P(sig):.4f}  Pn = {P(noi):.4f}  Pr = {P(rec):.4f}  Ps + Pn = {P(sig) + P(noi):.4f}")
print(f"SNR = {10 * math.log10(P(sig) / P(noi)):.2f} dB")
