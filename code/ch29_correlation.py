"""Chapter 29 lab: correlation and autocorrelation.

Run:  python3 ch29_correlation.py
Standard library only.
"""
import math
import random

def xcorr(x, y):
    """r_xy[k] = sum_n x[n] y[n+k], for k = -(Nx-1) .. (Ny-1)."""
    out = {}
    for k in range(-(len(x) - 1), len(y)):
        out[k] = sum(x[n] * y[n + k] for n in range(len(x)) if 0 <= n + k < len(y))
    return out

# ---- 1. A small example, and the link with convolution -----------------
x = [1.0, 2.0, 3.0]
y = [0.0, 1.0, 2.0, 3.0, 0.0]
rxy = xcorr(x, y)
print("x =", x, " y =", y)
print("r_xy[k], k = -2..4:", [rxy[k] for k in range(-2, 5)])
rev = x[::-1]
conv = [0.0] * (len(rev) + len(y) - 1)
for i, u in enumerate(rev):
    for j, v in enumerate(y):
        conv[i + j] += u * v
print("convolution of reversed x with y:", conv, "(same list, shifted by 2)")

# ---- 2. Autocorrelation: even, maximum at k = 0 = energy ---------------
r = xcorr(x, x)
print("\nr_xx[k], k = -2..2:", [r[k] for k in range(-2, 3)],
      " energy sum x^2 =", sum(v * v for v in x))
print("even:", all(r[k] == r[-k] for k in range(3)),
      "  max at 0:", all(abs(r[k]) <= r[0] for k in r))

# ---- 3. Barker sequence of length 13 -----------------------------------
b13 = [1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1]
rb = xcorr(b13, b13)
print("\nBarker-13 autocorrelation, k = 0..12:", [rb[k] for k in range(13)])
print("largest sidelobe magnitude:", max(abs(rb[k]) for k in range(1, 13)))
ramp = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
rr = xcorr(ramp, ramp)
print("all-ones length 13, k = 0..4:", [rr[k] for k in range(5)], "(poor)")

# ---- 4. Finding a delay in noise -----------------------------------
random.seed(29)
def trial(delay, sigma, N=200):
    rx = [random.gauss(0, sigma) for _ in range(N)]
    for i, v in enumerate(b13):
        rx[delay + i] += v
    best, kbest = -1e9, 0
    for k in range(0, N - 13):
        c = sum(b13[i] * rx[k + i] for i in range(13))
        if c > best:
            best, kbest = c, k
    return kbest
print("\ndelay estimate by correlating with Barker-13 (true delay 87), 200 trials")
for sigma in (0.5, 1.0, 2.0, 3.0):
    ok = sum(trial(87, sigma) == 87 for _ in range(200))
    print(f"  noise sigma = {sigma:3.1f}: correct {ok / 2:5.1f} %")

# ---- 5. Periodic signals: autocorrelation of a cosine ------------------
N = 1000
c = [math.cos(2 * math.pi * 0.05 * n + 0.7) for n in range(N)]
print("\ncos(2 pi 0.05 n + 0.7), N = 1000: (1/N) sum x[n] x[n+k]")
for k in (0, 5, 10, 20):
    ac = sum(c[n] * c[n + k] for n in range(N - k)) / (N - k)
    print(f"  k = {k:2d}: {ac:7.4f}   (1/2) cos(2 pi 0.05 k) = "
          f"{0.5 * math.cos(2 * math.pi * 0.05 * k):7.4f}")

# ---- 6. Matched filter: correlation with the known pulse ---------------
pulse = [0.0, 1.0, 2.0, 1.0, 0.0]
rx = [0.3, -0.2, 0.1, 0.0, 0.2, 0.9, 2.1, 0.9, 0.1, -0.1, 0.2, -0.3]
out = [sum(pulse[i] * rx[k + i] for i in range(5)) for k in range(len(rx) - 4)]
print("\nreceived list peaks at the pulse; correlation output:")
print("  ", [round(v, 2) for v in out])
print("   peak at k =", out.index(max(out)), "(pulse starts at 4); energy of pulse",
      sum(v * v for v in pulse))
