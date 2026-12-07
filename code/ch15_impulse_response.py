"""Chapter 15 lab: the impulse response of LTI systems.

Run:  python3 ch15_impulse_response.py
Standard library only.
"""
import math
import random

def z(v):
    return 0.0 if abs(v) < 1e-12 else v

# DT signals are functions of an integer n; a system maps a signal to a signal.
def gain3(x):    return lambda n: 3 * x(n)
def delay2(x):   return lambda n: x(n - 2)
def diff(x):     return lambda n: x(n) - x(n - 1)
def accum(x):    return lambda n: sum(x(k) for k in range(-60, n + 1))
def avg3(x):     return lambda n: (x(n) + x(n - 1) + x(n - 2)) / 3
def advance(x):  return lambda n: x(n + 1)
def echo(x):     return lambda n: x(n) + 0.5 * x(n - 3) + 0.25 * x(n - 7)

def recursion(a, b=1.0):
    """y[n] = a y[n-1] + b x[n], at rest before n = -60."""
    def system(x):
        memo = {}
        def y(n):
            if n < -60:
                return 0.0
            if n not in memo:
                memo[n] = a * y(n - 1) + b * x(n)
            return memo[n]
        return y
    return system

delta = lambda n: 1.0 if n == 0 else 0.0
step = lambda n: 1.0 if n >= 0 else 0.0

# ---- 1. Impulse responses: feed delta[n] ------------------------------
print("h[n] for n = -2 ... 8:")
print("  n                      " + "".join(f"{n:7d}" for n in range(-2, 9)))
systems = (("gain 3", gain3), ("delay 2", delay2), ("difference", diff),
           ("accumulator", accum), ("moving average (3)", avg3),
           ("echo channel", echo), ("advance 1 (not causal)", advance),
           ("y=0.8y[n-1]+0.2x", recursion(0.8, 0.2)))
for name, h in systems:
    hh = h(delta)
    print(f"  {name:22s}" + "".join(f"{z(hh(n)):7.3f}".rstrip("0").rstrip(".").rjust(7) for n in range(-2, 9)))

# ---- 2. The output is x[k] h[n-k] summed over k ------------------------
random.seed(15)
tab = {n: random.uniform(-2, 2) for n in range(-40, 41)}
x = lambda n: tab.get(n, 0.0)
print("\nlargest |direct output - sum_k x[k] h[n-k]| over n = -10 ... 20:")
for name, h in (("moving average (3)", avg3), ("echo channel", echo),
                ("y=0.8y[n-1]+0.2x", recursion(0.8, 0.2)), ("accumulator", accum)):
    hh = h(delta)
    yd = h(x)
    worst = max(abs(yd(n) - sum(x(k) * hh(n - k) for k in range(-45, 46))) for n in range(-10, 21))
    print(f"  {name:22s}{worst:10.2e}")

# ---- 3. Causality: h[n] = 0 for n < 0 ----------------------------------
print("\nlargest |h[n]| for n < 0:")
for name, h in systems:
    hh = h(delta)
    print(f"  {name:24s}{max(abs(hh(n)) for n in range(-20, 0)):6.2f}")

# ---- 4. Stability: sum of |h| ------------------------------------------
print("\nsum of |h[n]| over n = 0..N for h[n] = a^n u[n]  (system y = a y[n-1] + x):")
print("      a    N = 20     N = 100   1/(1-|a|)")
for a in (0.5, 0.9, 1.0, -1.0, 1.2):
    s20 = sum(abs(a) ** n for n in range(21))
    s100 = sum(abs(a) ** n for n in range(101))
    lim = f"{1 / (1 - abs(a)):9.4f}" if abs(a) < 1 else "     none"
    print(f"  {a:5.1f}  {s20:9.4f}  {s100:10.4g}  {lim}")
print("moving average (3): sum |h| =", sum(abs(avg3(delta)(n)) for n in range(-5, 10)))

# ---- 5. Step response and impulse response -----------------------------
a = 0.8
sys1 = recursion(a, 1 - a)
s = sys1(step)
h = sys1(delta)
print("\nfirst-order system a = 0.8: s[n] - s[n-1] and h[n] for n = 0..5")
print("  s[n]-s[n-1]:", [round(s(n) - s(n - 1), 4) for n in range(6)])
print("  h[n]       :", [round(h(n), 4) for n in range(6)])
print("  0.2*0.8^n  :", [round(0.2 * 0.8 ** n, 4) for n in range(6)])
print("  running sum of h:", [round(sum(h(k) for k in range(0, n + 1)), 4) for n in range(6)],
      " step response:", [round(s(n), 4) for n in range(6)])

# ---- 6. Continuous time: RC / stirred tank, tau = 0.5 s ----------------
tau, dt = 0.5, 1e-5
n_end = int(3.0 / dt)
S = [0.0] * (n_end + 1)
y = 0.0
for i in range(1, n_end + 1):
    y += (dt / tau) * (1.0 - y)
    S[i] = y
eps = 1e-3
print("\ntau = 0.5 s: h(t) from the step response, (s(t+e/2) - s(t-e/2))/e with e = 1 ms")
print("    t     measured   (1/tau) exp(-t/tau)")
for t in (0.1, 0.25, 0.5, 1.0, 2.0):
    i0, i1 = round((t - eps / 2) / dt), round((t + eps / 2) / dt)
    print(f"  {t:5.2f}   {(S[i1] - S[i0]) / eps:8.4f}   {math.exp(-t / tau) / tau:8.4f}")
print(f"s(3) = {S[n_end]:.5f}  =  area under h up to t = 3  (1 - e^-6 = {1 - math.exp(-6):.5f})")
