"""Chapter 5 lab: even and odd signals, decomposition, integrals.

Run:  python3 ch05_even_odd.py
Standard library only.
"""
import math

def trap(f, a, b, n=20000):
    h = (b - a) / n
    return h * (0.5 * f(a) + sum(f(a + i * h) for i in range(1, n)) + 0.5 * f(b))

# ---- 1. Even and odd parts of x(t) = (1 + t) exp(-t^2) -----------------
def x(t):
    return (1 + t) * math.exp(-t * t)

def ev(f):
    return lambda t: 0.5 * (f(t) + f(-t))

def od(f):
    return lambda t: 0.5 * (f(t) - f(-t))

xe, xo = ev(x), od(x)
print("x(t) = (1 + t) e^(-t^2):   x(t)      x(-t)     even      odd")
for t in (0.5, 1.0, 1.5):
    print(f"  t = {t:3.1f}              {x(t):8.5f}  {x(-t):8.5f}  {xe(t):8.5f}  {xo(t):8.5f}")
t = 0.5
print(f"  e^(-t^2) at 0.5 = {math.exp(-t * t):.5f};  t e^(-t^2) at 0.5 = {t * math.exp(-t * t):.5f}")
print(f"  even + odd - x at t = 0.5: {xe(t) + xo(t) - x(t):.1e}")

# ---- 2. A polynomial ---------------------------------------------------
def p(t):
    return 3 + 2 * t + t ** 2 + t ** 3

print(f"\np(t) = 3 + 2t + t^2 + t^3: p(2) = {p(2)}, p(-2) = {p(-2)},"
      f" even part {ev(p)(2)}, odd part {od(p)(2)}")

# ---- 3. Integrals over a symmetric interval ----------------------------
print("\nintegrals:")
print(f"  int_-1^1 t^3 dt       = {trap(lambda t: t ** 3, -1, 1):.6f}")
print(f"  int_-1^1 t^2 dt       = {trap(lambda t: t * t, -1, 1):.6f}"
      f"   2 int_0^1 t^2 = {2 * trap(lambda t: t * t, 0, 1):.6f}")
full = trap(x, -6, 6)
print(f"  int_-6^6 x(t) dt      = {full:.6f}   sqrt(pi) = {math.sqrt(math.pi):.6f}")
print(f"  int of odd part       = {trap(xo, -6, 6):.1e}")
print(f"  int of even part      = {trap(xe, -6, 6):.6f}")

# ---- 4. Energy splits into even energy plus odd energy -----------------
Ex = trap(lambda t: x(t) ** 2, -6, 6)
Ee = trap(lambda t: xe(t) ** 2, -6, 6)
Eo = trap(lambda t: xo(t) ** 2, -6, 6)
cross = trap(lambda t: xe(t) * xo(t), -6, 6)
print(f"\nenergies: E_x = {Ex:.6f}, E_even = {Ee:.6f}, E_odd = {Eo:.6f},"
      f" sum = {Ee + Eo:.6f}")
print(f"  cross term int x_e x_o = {cross:.1e}")
print(f"  closed forms: sqrt(pi/2) = {math.sqrt(math.pi / 2):.6f},"
      f" sqrt(pi/2)/4 = {math.sqrt(math.pi / 2) / 4:.6f}")

# ---- 5. A discrete-time example ----------------------------------------
xs = {-2: 4, -1: 1, 0: 3, 1: 2, 2: 5}
xe_d = {n: 0.5 * (xs[n] + xs[-n]) for n in xs}
xo_d = {n: 0.5 * (xs[n] - xs[-n]) for n in xs}
print("\nx[n], n = -2..2:", [xs[n] for n in xs])
print("  even part   :", [xe_d[n] for n in xs])
print("  odd part    :", [xo_d[n] for n in xs])
print("  sum         :", [xe_d[n] + xo_d[n] for n in xs])

# ---- 6. Cosine against sine on a symmetric window ----------------------
w = 2 * math.pi * 3
print("\nsymmetric window [-T/2, T/2], T = 0.37 s (not a whole number of periods):")
a = trap(lambda t: math.cos(w * t) * math.sin(w * t), -0.185, 0.185)
b = trap(lambda t: math.cos(w * t) * math.cos(2 * w * t), -0.185, 0.185)
c = trap(lambda t: math.cos(w * t) ** 2, -0.185, 0.185)
print(f"  int cos sin       = {a:.1e}   (even times odd)")
print(f"  int cos(wt)cos(2wt) = {b:.6f}   (even times even: no guarantee)")
print(f"  int cos^2         = {c:.6f}")

# ---- 7. Conjugate symmetry of a complex exponential --------------------
import cmath
t = 0.4
zf = lambda t: cmath.exp(1j * 3 * t)
print(f"\nz(t) = e^(j3t): z(-t) = {zf(-t):.6f}, conj z(t) = {zf(t).conjugate():.6f}")
