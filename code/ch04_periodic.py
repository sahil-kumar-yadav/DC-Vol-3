"""Chapter 4 lab: periodic and aperiodic signals, continuous and discrete.

Run:  python3 ch04_periodic.py
Standard library only.
"""
import math
from fractions import Fraction

TWO_PI = 2 * math.pi

def gap(x, T, t0=0.0, t1=4.0, n=4001):
    """Largest |x(t+T) - x(t)| on a grid: zero means T is a period."""
    return max(abs(x(t0 + (t1 - t0) * i / (n - 1) + T) - x(t0 + (t1 - t0) * i / (n - 1)))
               for i in range(n))

# ---- 1. Sum of two cosines, 3 Hz and 5 Hz ------------------------------
def x1(t):
    return math.cos(TWO_PI * 3 * t) + math.cos(TWO_PI * 5 * t)

print("x(t) = cos(2 pi 3t) + cos(2 pi 5t); trial periods T:")
for T in (1 / 3, 1 / 5, 0.5, 1.0, 2.0):
    print(f"  T = {T:.4f} s: max |x(t+T) - x(t)| = {gap(x1, T):.2e}")
print("  gcd(3, 5) =", math.gcd(3, 5), "Hz -> T0 =", 1 / math.gcd(3, 5), "s")
print("  gcd(6, 10) =", math.gcd(6, 10), "Hz -> T0 =", 1 / math.gcd(6, 10), "s")

# ---- 2. Two frequencies with an irrational ratio -----------------------
def x2(t):
    return math.cos(TWO_PI * t) + math.cos(TWO_PI * math.sqrt(2) * t)

print("\ny(t) = cos(2 pi t) + cos(2 pi sqrt2 t); trial periods:")
for T in (1.0, math.sqrt(2), 70.0, 169.0):
    print(f"  T = {T:8.4f} s: max gap = {gap(x2, T, 0.0, 4.0, 2001):.4f}")

# ---- 3. Harmonics add to a periodic signal -----------------------------
f0 = 100.0
def h(t):
    return (math.cos(TWO_PI * f0 * t) + 0.5 * math.cos(TWO_PI * 2 * f0 * t)
            + 0.25 * math.cos(TWO_PI * 3 * f0 * t))

print("\nfundamental 100 Hz plus 2nd and 3rd harmonics:")
for T in (0.005, 0.01, 0.02):
    print(f"  T = {T * 1e3:4.1f} ms: max gap = {gap(h, T, 0.0, 0.05, 2001):.2e}")

# ---- 4. Discrete time: when is cos(Omega n) periodic? ------------------
def smallest_period(Omega, nmax=2000):
    for N in range(1, nmax + 1):
        if all(abs(math.cos(Omega * (n + N)) - math.cos(Omega * n)) < 1e-9
               for n in range(0, 400)):
            return N
    return None

print("\ncos(Omega n): smallest N with x[n+N] = x[n]")
for name, Om in (("pi/4", math.pi / 4), ("3 pi/4", 3 * math.pi / 4),
                 ("2 pi 5/13", TWO_PI * 5 / 13), ("0.3", 0.3)):
    N = smallest_period(Om)
    print(f"  Omega = {name:>10}: N0 = {N if N else 'none found up to 2000'}")
for k, N in ((1, 8), (3, 8), (5, 13), (2, 6)):
    fr = Fraction(k, N)
    print(f"  Omega/(2 pi) = {k}/{N} in lowest terms {fr.numerator}/{fr.denominator}"
          f" -> N0 = {fr.denominator}")

# ---- 5. Sum of two discrete periodic sequences -------------------------
def s(n):
    return math.cos(TWO_PI * n / 4) + math.cos(TWO_PI * n / 6)

def per(f, nmax=60):
    for N in range(1, nmax):
        if all(abs(f(n + N) - f(n)) < 1e-9 for n in range(100)):
            return N

print("\ncos(2 pi n/4) + cos(2 pi n/6): N0 =", per(s),
      "; lcm(4, 6) =", 4 * 6 // math.gcd(4, 6))

# ---- 6. Frequencies 2 pi apart are the same ----------------------------
d = max(abs(math.cos(0.5 * n) - math.cos((0.5 + TWO_PI) * n)) for n in range(51))
print(f"\ncos(0.5 n) vs cos((0.5 + 2 pi) n), n = 0..50: max difference {d:.1e}")

# ---- 7. Sampling a periodic signal -------------------------------------
print("\n50 Hz cosine sampled at fs:")
for fs in (400, 130, 100):
    fr = Fraction(50, fs)
    print(f"  fs = {fs:3d} Hz: f0/fs = {fr} -> N0 = {fr.denominator} samples")

# ---- 8. A square wave and its period -----------------------------------
def sq(t, T0=2.0):
    return 1.0 if (t % T0) < T0 / 2 else -1.0

print("\nsquare wave T0 = 2 s, values at t = 0.5, 2.5, 4.5:",
      [sq(t) for t in (0.5, 2.5, 4.5)], "; f0 =", 1 / 2.0, "Hz")
