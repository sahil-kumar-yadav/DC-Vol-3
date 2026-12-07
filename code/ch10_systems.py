"""Chapter 10 lab: systems as rules that turn signals into signals.

Run:  python3 ch10_systems.py
Standard library only.
"""
import math

# A DT signal is a Python function of an integer n that is zero for n < 0
# unless stated. A system takes a signal and returns a signal.
def sig(values):
    return lambda n: values[n] if 0 <= n < len(values) else 0

def show(name, s, lo=0, hi=7):
    print(f"  {name:22s}" + "".join(f"{s(n):8.3f}".rstrip("0").rstrip(".").rjust(8) for n in range(lo, hi + 1)))

def gain(a):
    return lambda x: (lambda n: a * x(n))
def delay(k):
    return lambda x: (lambda n: x(n - k))
def diff(x):
    return lambda n: x(n) - x(n - 1)
def accum(x):
    return lambda n: sum(x(k) for k in range(-50, n + 1))
def avg3(x):
    return lambda n: (x(n) + x(n - 1) + x(n - 2)) / 3
def square(x):
    return lambda n: x(n) ** 2
def series(h1, h2):
    return lambda x: h2(h1(x))

x = sig([1, 2, 3, 4, 5])
print("input x[n] = 1,2,3,4,5 then 0;  n = 0 ... 7")
print("  n                     " + "".join(f"{n:8d}" for n in range(8)))
show("x", x)
for name, h in (("gain 3", gain(3)), ("delay 2", delay(2)), ("difference", diff),
                ("accumulator", accum), ("moving average (3)", avg3), ("squarer", square)):
    show(name, h(x))

# ---- 2. Memory: does y[n] depend on x[n-1]? ----------------------------
print("\nDoes the output at n = 3 change when only x[2] is changed?")
x2 = sig([1, 2, 99, 4, 5])
for name, h in (("gain 3", gain(3)), ("delay 2", delay(2)), ("difference", diff),
                ("accumulator", accum), ("moving average (3)", avg3), ("squarer", square)):
    print(f"  {name:20s}" + ("yes (has memory)" if h(x)(3) != h(x2)(3) else "no"))

# ---- 3. Order of a cascade --------------------------------------------
xs = sig([1, 2, 3])
print("\ncascade of gain 3 and squarer, input 1,2,3:")
show("gain then square", series(gain(3), square)(xs), 0, 2)
show("square then gain", series(square, gain(3))(xs), 0, 2)
a1, a2 = series(gain(3), delay(2))(x), series(delay(2), gain(3))(x)
print("gain 3 and delay 2 in either order agree:", all(a1(n) == a2(n) for n in range(-3, 12)))

# ---- 4. A first-order system: stirred tank / RC circuit ---------------
tau = 0.5
print("\ntau dy/dt + y = x, unit step input, y(0) = 0")
print("  t (s)   exact 1-exp(-t/tau)   Euler dt=0.01   Euler dt=0.001")
def euler(dt, tmax):
    y, out = 0.0, {}
    n_end = round(tmax / dt)
    for n in range(1, n_end + 1):
        y = y + (dt / tau) * (1.0 - y)
        out[n] = y
    return out
e1, e2 = euler(0.01, 2.0), euler(0.001, 2.0)
for t in (0.25, 0.5, 1.0, 2.0):
    print(f"  {t:5.2f}   {1 - math.exp(-t / tau):12.5f}   {e1[round(t / 0.01)]:14.5f}  {e2[round(t / 0.001)]:12.5f}")

# ---- 5. Feedback: y[n] = x[n] + a y[n-1] ------------------------------
def feedback(a, x, N):
    y, out = 0.0, []
    for n in range(N):
        y = x(n) + a * y
        out.append(y)
    return out
imp = lambda n: 1 if n == 0 else 0
print("\nfeedback y[n] = x[n] + 0.5 y[n-1], input = unit impulse:")
print("  ", [round(v, 5) for v in feedback(0.5, imp, 7)])
print("   powers 0.5^n:           ", [round(0.5 ** n, 5) for n in range(7)])

# ---- 6. Parallel connection --------------------------------------------
par = lambda x: (lambda n: x(n) + delay(1)(x)(n))
show("x[n] + x[n-1]", par(x), 0, 6)
