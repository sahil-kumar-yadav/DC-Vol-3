"""Chapter 18 lab: Fourier series of a square wave and a pulse train.

Run:  python3 ch18_fourier_series.py
Standard library only.
"""
import cmath
import math

def z(v):
    return 0.0 if abs(v) < 1e-9 else v

T0 = 1.0
w0 = 2 * math.pi / T0
N = 20000
dt = T0 / N

def coeff(x, k):
    """c_k = (1/T0) integral over one period of x(t) exp(-j k w0 t) dt (midpoint rule)."""
    return sum(x((i + 0.5) * dt) * cmath.exp(-1j * k * w0 * (i + 0.5) * dt) for i in range(N)) * dt / T0

square = lambda t: 1.0 if (t % T0) < 0.5 else -1.0

# ---- 1. Coefficients of the square wave --------------------------------
print("square wave (+1 on 0 < t < 0.5, -1 on 0.5 < t < 1), T0 = 1 s:")
print("   k      Re c_k      Im c_k     exact 2/(j pi k)")
for k in range(0, 8):
    c = coeff(square, k)
    ex = "0" if k % 2 == 0 else f"{(2 / (1j * math.pi * k)).imag:+.4f}j"
    print(f"  {k:2d}  {z(c.real):10.4f}  {z(c.imag):10.4f}     {ex}")

# ---- 2. Partial sums at t = 0.25, where the wave is +1 -----------------
def S(K, t):
    return 4 / math.pi * sum(math.sin(w0 * k * t) / k for k in range(1, K + 1, 2))
print("\npartial sums S_K(0.25) = (4/pi) sum over odd k <= K of sin(k w0 t)/k:")
for K in (1, 3, 5, 9, 49, 999):
    print(f"  K = {K:4d}: {S(K, 0.25):.4f}")

# ---- 3. The overshoot near the jump (Gibbs) ----------------------------
print("\nlargest value of S_K near the jump at t = 0 (the wave equals 1 there):")
for K in (9, 49, 199, 799):
    grid = [(0.2 + 2.8 * i / 3000) / K for i in range(3001)]      # around the first peak
    print(f"  K = {K:4d}: {max(S(K, t) for t in grid):.4f}")

# ---- 4. Parseval for the square wave -----------------------------------
print("\nsum of |c_k|^2 over |k| <= K (square wave power is 1):")
for K in (1, 3, 5, 99, 999):
    p = sum(2 * 4 / (math.pi * k) ** 2 for k in range(1, K + 1, 2))
    print(f"  K = {K:4d}: {p:.5f}")

# ---- 5. Pulse train: duty 0.2, height 1 --------------------------------
tau = 0.2
pulse = lambda t: 1.0 if (t % T0) < tau / 2 or (t % T0) >= T0 - tau / 2 else 0.0
sinc = lambda v: 1.0 if v == 0 else math.sin(math.pi * v) / (math.pi * v)
print("\npulse train (A = 1, width 0.2 s, T0 = 1 s): c_k and (A tau/T0) sinc(k tau/T0)")
for k in range(0, 8):
    c = coeff(pulse, k)
    print(f"  k = {k}: {z(c.real):8.4f}  (imag {z(c.imag):.4f})   formula {tau / T0 * sinc(k * tau / T0):8.4f}")
P = sum((tau / T0 * sinc(k * tau / T0)) ** 2 for k in range(-1000, 1001))
print(f"sum |c_k|^2 for |k| <= 1000 = {P:.5f};  A^2 tau/T0 = {tau / T0:.5f}")

# ---- 6. Symmetry: even signals have b_k = 0, odd ones a_k = 0 ----------
tri = lambda t: abs(((t + 0.5) % T0) - 0.5)       # even triangle wave, |t| on [-0.5, 0.5]
bk = max(abs(-2 * coeff(tri, k).imag) for k in range(1, 8))
ak = max(abs(2 * coeff(square, k).real) for k in range(1, 8))
print(f"\neven triangle wave: largest |b_k| (k = 1..7) = {bk:.1e};  a_0 = {coeff(tri, 0).real:.4f}")
print(f"odd square wave:     largest |a_k| (k = 1..7) = {ak:.1e}")
