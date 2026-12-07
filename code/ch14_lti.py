"""Chapter 14 lab: linear time-invariant systems.

Run:  python3 ch14_lti.py
Standard library only.
"""
import random

random.seed(14)
tab = {n: random.uniform(-2, 2) for n in range(-30, 31)}
x = lambda n: tab.get(n, 0.0)
tab2 = {n: random.uniform(-2, 2) for n in range(-30, 31)}
x2 = lambda n: tab2.get(n, 0.0)
RANGE = range(-12, 13)

def gain(x):    return lambda n: 3 * x(n)
def delay(x):   return lambda n: x(n - 2)
def avg3(x):    return lambda n: (x(n) + x(n - 1) + x(n - 2)) / 3
def diff(x):    return lambda n: x(n) - x(n - 1)
def accum(x):   return lambda n: sum(x(k) for k in range(-40, n + 1))
def square(x):  return lambda n: x(n) ** 2
def offset(x):  return lambda n: x(n) + 1
def ramp_gain(x): return lambda n: n * x(n)
def echo(x):    return lambda n: x(n) + 0.5 * x(n - 3) + 0.25 * x(n - 7)

def lin_err(h):
    a, b = 1.7, -0.6
    comb = lambda n: a * x(n) + b * x2(n)
    return max(abs(h(comb)(n) - a * h(x)(n) - b * h(x2)(n)) for n in RANGE)
def ti_err(h):
    xs = lambda n: x(n - 3)
    return max(abs(h(xs)(n) - h(x)(n - 3)) for n in RANGE)

print("                         linearity error   shift error   verdict")
for name, h in (("gain 3", gain), ("delay 2", delay), ("moving average (3)", avg3),
                ("difference", diff), ("accumulator", accum), ("echo channel", echo),
                ("squarer", square), ("offset x + 1", offset), ("y[n] = n x[n]", ramp_gain)):
    le, te = lin_err(h), ti_err(h)
    v = "LTI" if le < 1e-9 and te < 1e-9 else "not LTI"
    print(f"  {name:22s}{le:12.3e}{te:14.3e}      {v}")

# ---- 2. First-order system: step response and pulse response ---------
a = 0.8
def first_order(xin, N=40):
    y, out = 0.0, []
    for n in range(N):
        y = a * y + (1 - a) * xin(n)
        out.append(y)
    return out
u = lambda n: 1.0 if n >= 0 else 0.0
s = first_order(u)
print(f"\nstep response s[n] = 1 - 0.8^(n+1):  s[0..5] = {[round(v, 4) for v in s[:6]]}")
print(f"   closed form                       {[round(1 - a ** (n + 1), 4) for n in range(6)]}")
pulse = lambda n: 1.0 if 0 <= n < 5 else 0.0
yp = first_order(pulse)
via = [s[n] - (s[n - 5] if n >= 5 else 0.0) for n in range(40)]
print("pulse of width 5, response y[0..9]:", [round(v, 4) for v in yp[:10]])
print("s[n] - s[n-5]                     :", [round(v, 4) for v in via[:10]])
print(f"largest difference {max(abs(p - q) for p, q in zip(yp, via)):.1e}")

# ---- 3. Any staircase input from steps (step-test prediction) --------
levels = [0, 2, 2, 5, 5, 5, 1, 1, 3, 3, 3, 3]
xin = lambda n: float(levels[n]) if 0 <= n < len(levels) else float(levels[-1]) if n >= len(levels) else 0.0
jumps = [levels[k] - (levels[k - 1] if k else 0) for k in range(len(levels))]
direct = first_order(xin)
pred = [sum(jumps[k] * s[n - k] for k in range(len(levels)) if n - k >= 0) for n in range(40)]
print("\nstaircase input levels:", levels, "then 3 forever")
print("jumps                 :", jumps)
print(f"direct vs sum of scaled, delayed step responses: largest difference "
      f"{max(abs(p - q) for p, q in zip(direct, pred)):.1e}")
print("  y[0..11] =", [round(v, 3) for v in direct[:12]])

# ---- 4. Multipath echo channel on a bit stream -----------------------
bits = [1, -1, 1, 1]
SPB = 4                                   # samples per bit
xb = lambda n: float(bits[n // SPB]) if 0 <= n < len(bits) * SPB else 0.0
ec = lambda n: xb(n) + 0.5 * xb(n - 2)
print("\nNRZ bits 1,-1,1,1 (4 samples each) through y[n] = x[n] + 0.5 x[n-2]:")
print("  x:", [int(xb(n)) for n in range(18)])
print("  y:", [ec(n) for n in range(18)])

# ---- 5. Cascade order does not matter for LTI ------------------------
c1 = lambda n: avg3(diff(x))(n)
c2 = lambda n: diff(avg3(x))(n)
print(f"\ndifference then average vs average then difference: "
      f"largest gap {max(abs(c1(n) - c2(n)) for n in RANGE):.1e}")
