"""Chapter 12 lab: testing systems for time invariance.

Run:  python3 ch12_time_invariance.py
Standard library only.
"""
import math
import random

# A DT signal is a function of an integer n, zero for |n| > 30.
random.seed(12)
table = {n: random.uniform(-2, 2) for n in range(-30, 31)}
x = lambda n: table.get(n, 0.0)
RANGE = range(-12, 13)

def gain(x):    return lambda n: 3 * x(n)
def delay2(x):  return lambda n: x(n - 2)
def diff(x):    return lambda n: x(n) - x(n - 1)
def avg3(x):    return lambda n: (x(n) + x(n - 1) + x(n - 2)) / 3
def accum(x):   return lambda n: sum(x(k) for k in range(-40, n + 1))
def square(x):  return lambda n: x(n) ** 2
def ramp_gain(x): return lambda n: n * x(n)
def down2(x):   return lambda n: x(2 * n)
def up2(x):     return lambda n: x(n // 2) if n % 2 == 0 else 0.0
def rev(x):     return lambda n: x(-n)
def mod(x):     return lambda n: x(n) * math.cos(0.3 * n)

def shift_error(h, k, x):
    """max over n of |y_k[n] - y[n - k]|, y_k = response to x[n - k]."""
    xk = lambda n: x(n - k)
    y, yk = h(x), h(xk)
    return max(abs(yk(n) - y(n - k)) for n in RANGE)

print("largest |response to shifted input - shifted response|, shifts k = 1, 2, 3:")
for name, h in (("gain 3", gain), ("delay 2", delay2), ("difference", diff),
                ("moving average (3)", avg3), ("accumulator", accum),
                ("squarer (not linear)", square), ("y[n] = n x[n]", ramp_gain),
                ("y[n] = x[2n]", down2), ("y[n] = x[n/2], n even", up2),
                ("y[n] = x[-n]", rev), ("y[n] = x[n] cos(0.3 n)", mod)):
    errs = [shift_error(h, k, x) for k in (1, 2, 3)]
    verdict = "time-invariant" if max(errs) < 1e-9 else "TIME-VARYING"
    print(f"  {name:24s}" + "".join(f"{e:10.4f}" for e in errs) + f"   {verdict}")

# ---- 2. Hand examples -------------------------------------------------
d0 = lambda n: 1 if n == 0 else 0
d1 = lambda n: 1 if n == 1 else 0
print("\ny[n] = n x[n]:")
print("  input delta[n]     -> output", [ramp_gain(d0)(n) for n in range(-1, 4)])
print("  input delta[n - 1] -> output", [ramp_gain(d1)(n) for n in range(-1, 4)])
print("y[n] = x[2n]:")
print("  input delta[n]     -> output", [down2(d0)(n) for n in range(-1, 4)])
print("  input delta[n - 1] -> output", [down2(d1)(n) for n in range(-1, 4)])

# ---- 3. A fading channel y(t) = g(t) x(t) -------------------------
g = lambda t: 1 + 0.5 * math.cos(2 * math.pi * 0.1 * t)
print("\nfading gain g(t) = 1 + 0.5 cos(2 pi 0.1 t) applied to a unit pulse:")
for t0 in (0.0, 2.5, 5.0, 7.5):
    print(f"  pulse at t = {t0:3.1f} s -> output peak {g(t0):.4f}")
