"""Chapter 11 lab: testing systems for linearity.

Run:  python3 ch11_linearity.py
Standard library only.
"""
import math
import random

N = 12                                   # length of the test signals

def z(v):
    return 0.0 if abs(v) < 1e-12 else v

# Systems act on lists of N numbers (the signal is 0 before n = 0).
def gain(x):    return [3 * v for v in x]
def delay(x):   return [0] + x[:-1]
def diff(x):    return [x[i] - (x[i - 1] if i else 0) for i in range(len(x))]
def accum(x):
    out, s = [], 0
    for v in x:
        s += v
        out.append(s)
    return out
def avg3(x):    return [(x[i] + (x[i - 1] if i > 0 else 0) + (x[i - 2] if i > 1 else 0)) / 3 for i in range(len(x))]
def square(x):  return [v * v for v in x]
def offset(x):  return [v + 1 for v in x]
def clip(x):    return [max(-1.0, min(1.0, v)) for v in x]
def absval(x):  return [abs(v) for v in x]
def rnd(x):     return [round(v) for v in x]
def cubic(x):   return [v + 0.1 * v ** 3 for v in x]
def modc(x):    return [v * math.cos(0.5 * i) for i, v in enumerate(x)]

random.seed(11)
def deviation(h, trials=2000):
    """Largest |H(a x1 + b x2) - a H(x1) - b H(x2)| over random tests."""
    worst = 0.0
    for _ in range(trials):
        x1 = [random.uniform(-3, 3) for _ in range(N)]
        x2 = [random.uniform(-3, 3) for _ in range(N)]
        a, b = random.uniform(-2, 2), random.uniform(-2, 2)
        lhs = h([a * p + b * q for p, q in zip(x1, x2)])
        rhs = [a * p + b * q for p, q in zip(h(x1), h(x2))]
        worst = max(worst, max(abs(u - v) for u, v in zip(lhs, rhs)))
    return worst

print("largest violation of superposition in 2000 random tests:")
for name, h in (("gain 3", gain), ("delay 1", delay), ("difference", diff),
                ("accumulator", accum), ("moving average (3)", avg3),
                ("squarer", square), ("offset x + 1", offset),
                ("clipper at +-1", clip), ("absolute value", absval),
                ("rounding to integer", rnd),
                ("cubic x + 0.1 x^3", cubic), ("times cos(0.5 n)", modc)):
    d = deviation(h)
    print(f"  {name:22s}{d:12.3e}   -> {'linear' if d < 1e-9 else 'NOT linear'}")

# ---- 2. Hand counterexamples -----------------------------------------
print("\nsquarer: x1 = x2 = [1]:  H(x1 + x2) =", square([2])[0],
      "  H(x1) + H(x2) =", square([1])[0] + square([1])[0])
print("offset:  H(0) =", offset([0])[0], "(a linear system gives 0)")

# ---- 3. A cubic amplifier makes a third harmonic ---------------------
a3 = 0.1
w = 2 * math.pi * 1.0
worst = max(abs((math.cos(w * t) + a3 * math.cos(w * t) ** 3)
                - ((1 + 3 * a3 / 4) * math.cos(w * t) + (a3 / 4) * math.cos(3 * w * t)))
            for t in [i / 500 for i in range(1001)])
print(f"\ny = x + 0.1 x^3 with x = cos(2 pi t):  y = {1 + 3 * a3 / 4:.4f} cos(2 pi t) "
      f"+ {a3 / 4:.4f} cos(2 pi 3t); largest difference {worst:.1e}")

# ---- 4. A quadratic term with two tones ------------------------------
A, B = 2 * math.pi * 3.0, 2 * math.pi * 5.0
worst = max(abs((math.cos(A * t) + math.cos(B * t)) ** 2
                - (1 + 0.5 * math.cos(2 * A * t) + 0.5 * math.cos(2 * B * t)
                   + math.cos((B - A) * t) + math.cos((A + B) * t)))
            for t in [i / 1000 for i in range(2001)])
print("two tones 3 Hz and 5 Hz through y = x^2: new frequencies 0, 6, 10, 2, 8 Hz;"
      f" largest difference {worst:.1e}")

# ---- 5. Superposition builds the response to any input ---------------
x = [2, -1, 3, 0, 0, 0]
imp = lambda k: [1 if i == k else 0 for i in range(len(x))]
parts = [[c * v for v in avg3(imp(k))] for k, c in enumerate(x) if c != 0]
total = [sum(p[i] for p in parts) for i in range(len(x))]
print("\nmoving average of [2, -1, 3, 0, 0, 0]:")
print("  direct          ", [round(v, 4) for v in avg3(x)])
print("  sum of pieces   ", [round(v, 4) for v in total])
print("  response to the unit impulse:", [round(v, 4) for v in avg3(imp(0))])
