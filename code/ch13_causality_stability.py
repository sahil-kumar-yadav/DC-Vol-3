"""Chapter 13 lab: causality and BIBO stability.

Run:  python3 ch13_causality_stability.py
Standard library only.
"""
import math
import random

def z(v):
    return 0.0 if abs(v) < 1e-12 else v

# DT signals are functions of an integer n; all are zero for |n| > 30.
random.seed(13)
tab = {n: random.uniform(-2, 2) for n in range(-30, 31)}
x = lambda n: tab.get(n, 0.0)

def gain(x):    return lambda n: 3 * x(n)
def delay(x):   return lambda n: x(n - 1)
def advance(x): return lambda n: x(n + 1)
def diff(x):    return lambda n: x(n) - x(n - 1)
def accum(x):   return lambda n: sum(x(k) for k in range(-40, n + 1))
def cavg(x):    return lambda n: (x(n - 1) + x(n) + x(n + 1)) / 3
def avg3(x):    return lambda n: (x(n) + x(n - 1) + x(n - 2)) / 3
def rev(x):     return lambda n: x(-n)
def down2(x):   return lambda n: x(2 * n)
def two(x):     return lambda n: x(n) + x(n + 2)

def first_violation(h):
    """Smallest n0 where changing x only AFTER n0 changes y[n0], else None."""
    for n0 in range(-10, 11):
        x2 = lambda n, n0=n0: x(n) + (5.0 if n > n0 else 0.0)
        if abs(h(x)(n0) - h(x2)(n0)) > 1e-9:
            return n0
    return None

print("Does changing the input after n0 change the output at n0?")
for name, h in (("gain 3", gain), ("delay 1", delay), ("advance 1", advance),
                ("difference", diff), ("accumulator", accum),
                ("centred average", cavg), ("causal average (3)", avg3),
                ("y[n] = x[-n]", rev), ("y[n] = x[2n]", down2),
                ("y[n] = x[n] + x[n+2]", two)):
    v = first_violation(h)
    print(f"  {name:22s}" + ("causal" if v is None else f"NOT causal (first seen at n0 = {v})"))

# ---- 2. Making a non-causal system causal by delaying ----------------
d = delay(cavg(x))
w = avg3(x)
print("\ncentred average delayed by 1 equals causal average:",
      max(abs(d(n) - w(n)) for n in range(-10, 11)) < 1e-12)
print("advance 1 followed by delay 1 equals identity:",
      max(abs(delay(advance(x))(n) - x(n)) for n in range(-10, 11)) < 1e-12)

# ---- 3. y[n] = a y[n-1] + x[n] with a step input ---------------------
def rec(a, xin, N):
    y, out = 0.0, []
    for n in range(N):
        y = a * y + xin(n)
        out.append(y)
    return out
step = lambda n: 1.0 if n >= 0 else 0.0
print("\ny[n] = a y[n-1] + u[n]:")
print("     a        y[10]       y[50]      y[100]   bound 1/(1-|a|)")
for a in (0.5, 0.9, 1.0, 1.2):
    y = rec(a, step, 101)
    bound = f"{1 / (1 - a):12.4f}" if a < 1 else "          none"
    print(f"  {a:4.1f}  {y[10]:10.4f}  {y[50]:10.4g}  {y[100]:10.4g}  {bound}")
print("closed form (1 - a^(n+1))/(1 - a) at a = 0.9, n = 10:", round((1 - 0.9 ** 11) / 0.1, 4))

# ---- 4. a = -1: bounded for a step, unbounded for another input ------
alt = lambda n: (-1.0) ** n if n >= 0 else 0.0
print("\na = -1, step input     :", [int(v) for v in rec(-1.0, step, 8)])
print("a = -1, input (-1)^n   :", [int(v) for v in rec(-1.0, alt, 8)])

# ---- 5. Accumulator: bounded input, unbounded output -----------------
print("\naccumulator with u[n]: y[n] = n + 1 ->", [int(accum(step)(n)) for n in (0, 1, 10, 100)])

# ---- 6. Bound for the moving average, and for y = exp(x) -------------
worst = 0.0
for _ in range(5000):
    t = {n: random.uniform(-1, 1) for n in range(-5, 30)}
    xin = lambda n, t=t: t.get(n, 0.0)
    worst = max(worst, max(abs(avg3(xin)(n)) for n in range(0, 25)))
print(f"\nmoving average, inputs with |x| <= 1: largest |y| seen {worst:.4f} (bound 1)")
B = 2.0
print(f"y = exp(x), |x| <= {B}: y lies in [{math.exp(-B):.4f}, {math.exp(B):.4f}]")

# ---- 7. A loop with delay D = 3: y[n] = x[n] + g y[n-3] --------------
def loop(g, N):
    y = []
    for n in range(N):
        y.append((1.0 if n == 0 else 0.0) + (g * y[n - 3] if n >= 3 else 0.0))
    return y
print("\nloop with delay 3, impulse input, y[30]:")
for g in (0.9, 1.0, 1.1):
    print(f"  g = {g}: y[30] = {loop(g, 31)[30]:.4f}")
