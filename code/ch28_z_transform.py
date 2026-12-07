"""Chapter 28 lab: the z-transform, poles and zeros, stability.

Run:  python3 ch28_z_transform.py
Standard library only.
"""
import cmath
import math

def z(v):
    return complex(round(v.real, 6) + 0.0, round(v.imag, 6) + 0.0)

# ---- 1. X(z) = sum x[n] z^-n for x[n] = a^n u[n] -----------------------
a = 0.8
def Xz(zv, N=600):
    return sum(a ** n * zv ** (-n) for n in range(N))
print("x[n] = 0.8^n u[n]: sum x[n] z^-n against 1/(1 - 0.8/z), |z| > 0.8")
for zv in (2.0, 1.0 + 0j, 0.5 + 1.0j, -1.2 + 0j):
    print(f"  z = {str(zv):10s} sum {z(Xz(zv))!s:22s} formula {z(1 / (1 - a / zv))}")
print("outside the ROC, z = 0.7 (|z| < 0.8): partial sums of the series")
for N in (10, 50, 100, 200):
    print(f"  N = {N:4d}: {Xz(0.7, N):.4e}")

# ---- 2. Left-sided sequence: same formula, different ROC ---------------
print("\nx[n] = -0.8^n u[-n-1] has the same X(z) but ROC |z| < 0.8; test z = 0.5")
s = sum(-(a ** n) * 0.5 ** (-n) for n in range(-1, -400, -1))
print(f"  sum {s:.5f}   formula {1 / (1 - a / 0.5):.5f}")

# ---- 3. Shift and convolution -----------------------------------------
x = [1.0, 2.0, 3.0]
h = [1.0, 0.5]
def P(c, zv):
    return sum(v * zv ** (-n) for n, v in enumerate(c))
y = [0.0] * 4
for i, u in enumerate(x):
    for j, v in enumerate(h):
        y[i + j] += u * v
zv = 1.7 - 0.4j
print("\nz = 1.7 - 0.4j: X H against Y (y = x * h):")
print("  X H =", z(P(x, zv) * P(h, zv)), "  Y =", z(P(y, zv)))
print("  delay by 2:", z(P([0.0, 0.0] + x, zv)), " z^-2 X =", z(zv ** -2 * P(x, zv)))

# ---- 4. Unit circle gives the DTFT ------------------------------------
print("\nmoving average (3): H(z) = (1 + z^-1 + z^-2)/3 on z = e^{jW}")
for W in (0.0, math.pi / 3, 2 * math.pi / 3, math.pi):
    Hz = P([1 / 3] * 3, cmath.exp(1j * W))
    print(f"  W = {W:6.4f}: |H| = {abs(Hz):.4f}   (1 + 2 cos W)/3 = "
          f"{abs(1 + 2 * math.cos(W)) / 3:.4f}")
print("  zeros: z^2 + z + 1 = 0 gives", z((-1 + cmath.sqrt(-3)) / 2),
      z((-1 - cmath.sqrt(-3)) / 2), "(angles +-120 degrees)")

# ---- 5. Poles and stability of y[n] = b1 y[n-1] + b2 y[n-2] + x[n] ----
def poles(b1, b2):
    d = cmath.sqrt(b1 * b1 + 4 * b2)
    return (b1 + d) / 2, (b1 - d) / 2
def impulse(b1, b2, N):
    h, y1, y2 = [], 0.0, 0.0
    for n in range(N):
        yn = (1.0 if n == 0 else 0.0) + b1 * y1 + b2 * y2
        h.append(yn)
        y2, y1 = y1, yn
    return h
print("\ny[n] = b1 y[n-1] + b2 y[n-2] + x[n]: poles are roots of p^2 - b1 p - b2")
print("    b1     b2     poles                       max|p|   max|h[n]| n=150..199  verdict")
for b1, b2 in ((1.0, -0.5), (0.5, 0.3), (1.2, -0.2), (1.0, 0.5), (0.0, 1.0)):
    p1, p2 = poles(b1, b2)
    tail = max(abs(v) for v in impulse(b1, b2, 200)[150:])
    m = max(abs(p1), abs(p2))
    ver = "stable" if m < 1 - 1e-9 else ("not stable (|p| = 1)" if m < 1 + 1e-9 else "unstable")
    print(f"  {b1:5.2f}  {b2:5.2f}   {z(p1)!s:12s} {z(p2)!s:12s}  {m:.4f}   {tail:12.4e}   {ver}")

# ---- 6. Inverse by long division and by partial fractions -------------
print("\nH(z) = 1/(1 - 1.0 z^-1 + 0.5 z^-2): power-series coefficients by recursion")
print("  h[0..7] =", [round(v, 4) + 0.0 for v in impulse(1.0, -0.5, 8)])
print("partial fractions for H(z) = 1/((1 - 0.5/z)(1 - 0.25/z)) = 2/(1-0.5/z) - 1/(1-0.25/z)")
hh = [2 * 0.5 ** n - 0.25 ** n for n in range(6)]
print("  h[n] = 2(0.5)^n - (0.25)^n:", [round(v, 5) for v in hh])
print("  recursion y[n] = 0.75 y[n-1] - 0.125 y[n-2] + x[n]:",
      [round(v, 5) for v in impulse(0.75, -0.125, 6)])
