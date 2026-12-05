"""Chapter 7 lab: step, impulse, pulses, sinc, exponentials.

Run:  python3 ch07_elementary.py
Standard library only.
"""
import math

def trap(f, a, b, n=200000):
    h = (b - a) / n
    return h * (0.5 * f(a) + sum(f(a + i * h) for i in range(1, n)) + 0.5 * f(b))

def z(v):
    return 0.0 if abs(v) < 1e-12 else v

# ---- 1. Discrete step and impulse --------------------------------------
ns = list(range(-3, 6))
u = lambda n: 1 if n >= 0 else 0
d = lambda n: 1 if n == 0 else 0
print("n         :", ns)
print("delta[n]  :", [d(n) for n in ns])
print("u[n]      :", [u(n) for n in ns])
print("u[n]-u[n-1]:", [u(n) - u(n - 1) for n in ns])
print("running sum of delta:", [sum(d(k) for k in range(-3, n + 1)) for n in ns])

# ---- 2. Any sequence is a sum of shifted impulses ----------------------
xv = {0: 2, 1: -1, 2: 3, 3: 0, 4: 1}
rebuilt = [sum(xv[k] * d(n - k) for k in xv) for n in range(0, 5)]
print("\nx[n] = 2, -1, 3, 0, 1 rebuilt as sum x[k] delta[n-k]:", rebuilt)

# ---- 3. A narrow pulse of unit area picks out a value ------------------
t0 = 0.3
print(f"\nsifting: x(t) = cos t, t0 = {t0}, target cos(t0) = {math.cos(t0):.6f}")
for eps in (1.0, 0.1, 0.01, 0.001):
    val = trap(lambda t: math.cos(t) / eps, t0 - eps / 2, t0 + eps / 2, 2000)
    area = trap(lambda t: 1 / eps, t0 - eps / 2, t0 + eps / 2, 2000)
    print(f"  width {eps:6.3f}, height {1 / eps:8.1f}, area {area:.4f}: integral = {val:.6f}")

# ---- 4. Scaling the argument of the impulse ----------------------------
eps = 0.01
p = lambda t: 1 / eps if abs(t) < eps / 2 else 0.0
print("\narea of the pulse p(t):", f"{trap(p, -1, 1, 400000):.4f}",
      "; area of p(2t):", f"{trap(lambda t: p(2 * t), -1, 1, 400000):.4f}",
      "(half)")

# ---- 5. A gate made from two steps -------------------------------------
uc = lambda t: 1.0 if t >= 0 else 0.0
g = lambda t: 5 * (uc(t) - uc(t - 0.002))
print("\ngate 5[u(t) - u(t - 2 ms)]: values at -1, 1, 3 ms:",
      [g(x * 1e-3) for x in (-1, 1, 3)],
      f"; energy {trap(lambda t: g(t) ** 2, -0.001, 0.004, 40000):.4f}")

# ---- 6. The sinc function ----------------------------------------------
def sinc(x):
    return 1.0 if x == 0 else math.sin(math.pi * x) / (math.pi * x)

print("\nsinc(x) = sin(pi x)/(pi x):")
for x in (0, 0.5, 1, 1.5, 2, 3):
    print(f"  sinc({x}) = {z(sinc(x)):9.6f}")
print("energy of sinc over [-L, L]  (quoted without proof: tends to 1):")
for L in (10, 50, 200):
    print(f"  L = {L:3d}: {trap(lambda x: sinc(x) ** 2, -L, L, 40000 * L // 10):.5f}")

# ---- 7. Pulses with no interference at the sampling instants -----------
a = [1, -1, 1, 1, -1]
T = 1e-3
def s(t):
    return sum(ak * sinc(t / T - k) for k, ak in enumerate(a))

print("\nsum a_k sinc(t/T - k), symbols", a)
print("  at t = m T       :", [round(z(s(m * T)), 6) for m in range(5)])
print("  at t = (m+0.5) T :", [round(s((m + 0.5) * T), 4) for m in range(4)])

# ---- 8. Sampling a decaying exponential gives a geometric sequence -----
tc, Ts = 1e-3, 0.2e-3
aa = math.exp(-Ts / tc)
print(f"\ne^(-t/tau), tau = 1 ms, Ts = 0.2 ms: a = e^(-Ts/tau) = {aa:.6f}")
print("  x(n Ts):", [round(math.exp(-n * Ts / tc), 6) for n in range(6)])
print("  a^n    :", [round(aa ** n, 6) for n in range(6)])

# ---- 9. Geometric sequences a^n u[n] -----------------------------------
for av in (0.5, -0.5, 1.2):
    print(f"a = {av:4.1f}: ", [round(av ** n, 4) for n in range(5)])

# ---- 10. Ramp as the integral of the step ------------------------------
print(f"\nint_-1^2 u(t) dt = {trap(uc, -1, 2, 300000):.4f}  (ramp(2) = 2)")

# ---- 11. Gated carrier -------------------------------------------------
fc, Tg = 10e3, 1e-3
x = lambda t: math.cos(2 * math.pi * fc * t) if 0 <= t < Tg else 0.0
print(f"\ngated carrier, fc = 10 kHz, 1 ms: {fc * Tg:.0f} cycles, "
      f"energy = {trap(lambda t: x(t) ** 2, 0, Tg, 400000):.5f}  (A^2 T/2 = {Tg / 2:.5f})")
