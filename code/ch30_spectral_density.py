"""Chapter 30 lab: energy and power spectral density.

Run:  python3 ch30_spectral_density.py
Standard library only.
"""
import cmath
import math
import random

def fft(x):
    N = len(x)
    if N == 1:
        return [x[0]]
    E, O = fft(x[0::2]), fft(x[1::2])
    X = [0j] * N
    for k in range(N // 2):
        t = cmath.exp(-2j * math.pi * k / N) * O[k]
        X[k], X[k + N // 2] = E[k] + t, E[k] - t
    return X

def dtft(x, W):
    return sum(v * cmath.exp(-1j * W * n) for n, v in enumerate(x))

# ---- 1. ESD = DTFT of the autocorrelation ------------------------------
x = [1.0, 2.0, 3.0, -1.0]
r = {k: sum(x[n] * x[n + k] for n in range(len(x)) if 0 <= n + k < len(x))
     for k in range(-3, 4)}
print("x =", x, " r_xx[k], k = -3..3:", [r[k] for k in range(-3, 4)])
print("      W       |X|^2     sum r[k] e^{-jWk}")
for W in (0.0, 0.7, 1.5, 3.0):
    S = sum(r[k] * cmath.exp(-1j * W * k) for k in r)
    print(f"   {W:5.2f}  {abs(dtft(x, W)) ** 2:9.5f}   {S.real:9.5f} {S.imag:+.1e}j")

# ---- 2. Energy in a band for 0.8^n u[n] --------------------------------
M = 20000
dW = 2 * math.pi / M
esd = lambda W: 1 / (1.64 - 1.6 * math.cos(W))
tot = sum(esd(-math.pi + (i + 0.5) * dW) for i in range(M)) * dW / (2 * math.pi)
print(f"\n0.8^n u[n]: total energy (1/2pi) integral = {tot:.5f}, sum = {1 / 0.36:.5f}")
for edge in (math.pi / 8, math.pi / 4, math.pi / 2):
    part = sum(esd(-edge + (i + 0.5) * 2 * edge / M) for i in range(M)) * 2 * edge / M / (2 * math.pi)
    print(f"  |W| < {edge:6.4f}: {part:.5f} = {100 * part / tot:5.1f} % of the energy")

# ---- 3. Periodogram: one record against an average ---------------------
random.seed(30)
N = 256
def periodogram(sig):
    X = fft(sig)
    return [abs(v) ** 2 / len(sig) for v in X]
one = periodogram([random.gauss(0, 1) for _ in range(N)])
def stats(v):
    m = sum(v) / len(v)
    return m, math.sqrt(sum((a - m) ** 2 for a in v) / len(v))
m1, s1 = stats(one[1:N // 2])
K = 200
acc = [0.0] * N
for _ in range(K):
    p = periodogram([random.gauss(0, 1) for _ in range(N)])
    acc = [a + b / K for a, b in zip(acc, p)]
mK, sK = stats(acc[1:N // 2])
print("\nwhite Gaussian noise, variance 1, N = 256: periodogram over bins 1..127")
print(f"  one record      : mean {m1:.3f}, spread {s1:.3f}")
print(f"  average of {K}   : mean {mK:.3f}, spread {sK:.3f}  (1/sqrt(200) = {1 / math.sqrt(K):.3f})")

# ---- 4. Filtered noise: PSD = |H|^2 sigma^2 ----------------------------
h = [1 / 3] * 3
acc = [0.0] * N
K = 300
for _ in range(K):
    w = [random.gauss(0, 1) for _ in range(N + 2)]
    y = [sum(h[i] * w[n + 2 - i] for i in range(3)) for n in range(N)]
    p = periodogram(y)
    acc = [a + b / K for a, b in zip(acc, p)]
print("\nmoving average (3) of white noise: averaged periodogram against |H|^2")
print("   bin   W (rad)   measured   |H|^2")
for k in (0, 8, 21, 43, 64, 100, 128):
    W = 2 * math.pi * k / N
    Hm = abs(1 + 2 * math.cos(W)) / 3
    print(f"  {k:4d}   {W:6.4f}   {acc[k]:8.4f}   {Hm * Hm:8.4f}")

# ---- 5. Power of a cosine ------------------------------------------
A = 2.0
c = [A * math.cos(2 * math.pi * 20 * n / N + 0.4) for n in range(N)]
Xc = fft(c)
print(f"\ncos amplitude 2, 20 cycles in 256 samples: power {sum(v * v for v in c) / N:.4f}"
      f" = A^2/2 = {A * A / 2}")
print(f"  line powers |X[20]|^2/N^2 and |X[236]|^2/N^2: "
      f"{abs(Xc[20]) ** 2 / N ** 2:.4f}, {abs(Xc[236]) ** 2 / N ** 2:.4f} (A^2/4 each)")

# ---- 6. Random binary signal with rectangular pulses -------------------
sps, nb = 8, 64
Nn = sps * nb
K = 400
acc = [0.0] * Nn
for _ in range(K):
    bits = [random.choice((-1.0, 1.0)) for _ in range(nb)]
    sig = [b for b in bits for _ in range(sps)]
    p = periodogram(sig)
    acc = [a + v / K for a, v in zip(acc, p)]
print("\nrandom +-1 bits, 8 samples per bit: averaged periodogram vs sin^2(4W)/(8 sin^2(W/2))")
print("   bin    f*Tb     measured    theory")
for k in (1, 8, 16, 32, 48, 63, 64, 80):
    W = 2 * math.pi * k / Nn
    th = (math.sin(4 * W) / math.sin(W / 2)) ** 2 / 8
    print(f"  {k:4d}   {k / 64:6.3f}   {acc[k]:9.4f}  {th:9.4f}")
