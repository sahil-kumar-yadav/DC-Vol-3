"""Chapter 25 lab: the discrete-time Fourier transform (DTFT).

Run:  python3 ch25_dtft.py
Standard library only.
"""
import cmath
import math

def z(v):
    """Round a complex number and remove negative zeros for printing."""
    return complex(round(v.real, 9) + 0.0, round(v.imag, 9) + 0.0)

def dtft(x, n0, W):
    """X(W) = sum_n x[n] exp(-j W n) for a finite list starting at n0."""
    return sum(v * cmath.exp(-1j * W * (n0 + i)) for i, v in enumerate(x))

# ---- 1. Rectangular pulse: Dirichlet kernel ----------------------------
L = 5
x = [1.0] * L                       # x[n] = 1 for n = 0..4
def X_closed(W):
    return cmath.exp(-1j * W * (L - 1) / 2) * math.sin(W * L / 2) / math.sin(W / 2)
print("rectangular pulse of length 5: DTFT sum vs closed form")
print("      W         |X| sum   |X| closed    phase sum (deg)")
for W in (0.5, 1.0, 2.0, 3.0):
    a, b = dtft(x, 0, W), X_closed(W)
    print(f"   {W:6.3f}    {abs(a):8.4f}   {abs(b):8.4f}     "
          f"{math.degrees(cmath.phase(a)):8.2f}")
print("   X(0) = sum of x =", dtft(x, 0, 0.0).real,
      "; first zero at W = 2 pi / 5 =", round(2 * math.pi / 5, 4))
print("   |X| at the zero:", round(abs(dtft(x, 0, 2 * math.pi / 5)), 10))

# ---- 2. One-sided geometric sequence a^n u[n] --------------------------
a = 0.8
def Xg(W):
    return 1 / (1 - a * cmath.exp(-1j * W))
N = 400
xg = [a ** n for n in range(N)]
print("\nx[n] = 0.8^n u[n]: sum vs 1/(1 - 0.8 e^{-jW})")
for W in (0.0, math.pi / 2, math.pi):
    print(f"  W = {W:6.4f}:  {z(dtft(xg, 0, W)):.5f}   {z(Xg(W)):.5f}")

# ---- 3. Periodicity in W, and conjugate symmetry -----------------------
W = 0.7
print("\nX(W + 2 pi) = X(W):", f"{dtft(x, 0, W):.6f}",
      f"{dtft(x, 0, W + 2 * math.pi):.6f}")
print("X(-W) = conj X(W):  ", f"{dtft(x, 0, -W):.6f}",
      f"{dtft(x, 0, W).conjugate():.6f}")

# ---- 4. Inverse DTFT by a Riemann sum ----------------------------------
M = 4000
dW = 2 * math.pi / M
grid = [-math.pi + (i + 0.5) * dW for i in range(M)]
Xv = [dtft(xg[:200], 0, w) for w in grid]
print("\ninverse x[n] = (1/2pi) integral of X e^{jWn} over one period")
print("   n    recovered    true")
for n in (0, 1, 2, 5, -1):
    rec = sum(Xv[i] * cmath.exp(1j * grid[i] * n) for i in range(M)) * dW / (2 * math.pi)
    true = a ** n if n >= 0 else 0.0
    print(f"  {n:2d}   {rec.real:9.5f}  {true:9.5f}")

# ---- 5. Shift and Parseval ---------------------------------------------
W = 1.3
xs = [0.0, 0.0, 0.0] + x
print("\ndelay by 3: |X| unchanged, phase moves by -3 W")
print("  X delayed / X =", f"{dtft(xs, 0, W) / dtft(x, 0, W):.5f}",
      " e^{-j3W} =", f"{cmath.exp(-3j * W):.5f}")
en = sum(v * v for v in xg)
par = sum(abs(Xv[i]) ** 2 for i in range(M)) * dW / (2 * math.pi)
print(f"energy sum |x|^2 = {en:.5f}   (1/2pi) integral |X|^2 = {par:.5f}"
      f"   exact 1/(1-0.64) = {1 / 0.36:.5f}")

# ---- 6. Sampling link: Omega = 2 pi f / fs -----------------------------
fs = 8000.0
print("\nfs = 8 kHz: f = 1000 Hz is W =", round(2 * math.pi * 1000 / fs, 4),
      "rad/sample; W = pi is f =", round(math.pi * fs / (2 * math.pi), 1), "Hz")
