"""Chapter 21 lab: frequency-domain analysis of filters.

Run:  python3 ch21_frequency_domain.py
Standard library only.
"""
import cmath
import math
import random

# ---- 1. RC filter, exponential input: partial fractions ----------------
a, tau = 2.0, 0.2
b = 1 / tau
h = lambda t: b * math.exp(-b * t) if t >= 0 else 0.0
x = lambda t: math.exp(-a * t) if t >= 0 else 0.0
dt = 1e-4
def y_num(t):
    return sum(x(i * dt) * h(t - i * dt) for i in range(int(t / dt))) * dt
y_f = lambda t: b / (b - a) * (math.exp(-a * t) - math.exp(-b * t))
print("x = e^(-2t) u(t) through RC with tau = 0.2 s: y(t) by convolution and by (5/3)(e^-2t - e^-5t)")
for t in (0.1, 0.5, 1.0):
    print(f"  t = {t:3.1f}: {y_num(t):.4f}   {y_f(t):.4f}")

# ---- 2. A pulse through a first-order low-pass filter ------------------
tp = 1e-3
print("\npulse of width 1 ms through RC: peak output 1 - exp(-tp/RC)")
for fcut in (1000, 300, 100):
    RC = 1 / (2 * math.pi * fcut)
    n = 100000
    peak = sum(math.exp(-(tp - (i + 0.5) * tp / n) / RC) / RC for i in range(n)) * tp / n
    print(f"  fc = {fcut:5d} Hz: RC = {RC * 1e3:.3f} ms, peak {peak:.4f}  (formula {1 - math.exp(-tp / RC):.4f})")

# ---- 3. Square wave through RC: Fourier series against simulation ------
f0, RC = 100.0, 1e-3
w0 = 2 * math.pi * f0
Hk = lambda k: 1 / (1 + 1j * k * w0 * RC)
print("\nsquare wave, f0 = 100 Hz, RC = 1 ms (fc = 159.15 Hz):  harmonic gains |H(k f0)|")
print("  k = 1, 3, 5, 7:", [round(abs(Hk(k)), 4) for k in (1, 3, 5, 7)])
def series(t, K=2001):
    return sum(4 / (math.pi * k) * abs(Hk(k)) * math.sin(k * w0 * t + cmath.phase(Hk(k))) for k in range(1, K + 1, 2))
dts = 1e-6
alpha = math.exp(-dts / RC)
y, ys = 0.0, {}
want = {round(0.4 / dts) + int(f * 0.01 / dts) for f in (0.1, 0.25, 0.4, 0.75)}
for i in range(1, round(0.4 / dts) + 10001):
    t = (i - 0.5) * dts
    u = 1.0 if (t % 0.01) < 0.005 else -1.0
    y = y * alpha + u * (1 - alpha)
    if i in want:
        ys[i] = y
print("  t after 0.4 s       simulation   Fourier series")
for i in sorted(ys):
    t = i * dts
    print(f"  {t - 0.4:8.4f} s          {ys[i]:8.4f}      {series(t):8.4f}")

# ---- 4. Distortionless transmission: linear phase ----------------------
t0 = 0.1
f1, f2 = 1.0, 3.0
x2 = lambda t: math.cos(2 * math.pi * f1 * t) + math.cos(2 * math.pi * f2 * t)
ts = [i / 1000 for i in range(1000)]
def best_shift_error(y):
    best = 1e9
    for j in range(0, 501):
        s0 = j / 1000
        best = min(best, max(abs(y(t) - x2(t - s0)) for t in ts[::5]))
    return best
ya = lambda t: math.cos(2 * math.pi * f1 * (t - t0)) + math.cos(2 * math.pi * f2 * (t - t0))   # phases -w t0
yb = lambda t: math.cos(2 * math.pi * f1 * t - math.pi / 2) + math.cos(2 * math.pi * f2 * t - math.pi / 2)
print("\ntwo tones (1 Hz and 3 Hz) through an all-pass filter; smallest max |y(t) - x(t - s)| over shifts s:")
print(f"  phases -w t0 (linear):    {best_shift_error(ya):.4f}")
print(f"  phases -90 deg on both:   {best_shift_error(yb):.4f}")
print(f"  phase delays of the two tones in case (b): {0.25 / f1:.4f} s and {0.25 / f2:.4f} s")

# ---- 5. Channel and equaliser -----------------------------------------
Hc = lambda Om: 1 + 0.5 * cmath.exp(-1j * Om)
print("\nchannel H_c = 1 + 0.5 e^{-jW}: |H_c| at W = 0, pi/2, pi:", [round(abs(Hc(Om)), 4) for Om in (0, math.pi / 2, math.pi)])
he = [(-0.5) ** n for n in range(10)]
He = lambda Om: sum(c * cmath.exp(-1j * Om * n) for n, c in enumerate(he))
print(f"H_c H_e at W = 1 with 10 taps: {Hc(1.0) * He(1.0):.5f}   (should be 1)")
print(f"noise gain: sum of h_e^2 = {sum(c * c for c in he):.5f}   (1/(1 - 0.25) = {1 / 0.75:.5f})")
random.seed(21)
w = [random.gauss(0, 1) for _ in range(200000)]
out = [sum(he[k] * w[n - k] for k in range(10)) for n in range(10, len(w))]
print(f"white noise of variance 1 through the equaliser: output variance {sum(v * v for v in out) / len(out):.4f}")
