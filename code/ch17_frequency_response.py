"""Chapter 17 lab: frequency response of LTI systems.

Run:  python3 ch17_frequency_response.py
Standard library only.
"""
import cmath
import math

def z(v):
    return 0.0 if abs(v) < 1e-12 else v

deg = lambda a: math.degrees(a)

# ---- 1. RC filter: H(w) = integral of h(t) exp(-j w t) dt --------------
tau = 1e-3                           # RC = 1 ms, fc = 159.15 Hz
fc = 1 / (2 * math.pi * tau)
h = lambda t: math.exp(-t / tau) / tau
def H_num(w, T=30 * tau, n=300000):
    d = T / n
    s = 0.5 * (h(0) + h(T) * cmath.exp(-1j * w * T))
    s += sum(h(i * d) * cmath.exp(-1j * w * i * d) for i in range(1, n))
    return s * d
print(f"RC = 1 ms, fc = {fc:.2f} Hz: |H| and phase from the integral, and from 1/(1 + j w tau)")
print("      f        |H| num   |H| exact   phase num   phase exact")
for m in (0.1, 1, 10, 100):
    w = 2 * math.pi * m * fc
    Hn, He = H_num(w), 1 / (1 + 1j * w * tau)
    print(f"  {m:5g} fc  {abs(Hn):9.4f}  {abs(He):9.4f}  {deg(cmath.phase(Hn)):9.2f}   {deg(cmath.phase(He)):9.2f}")

# ---- 2. Discrete time: H(W) = sum_k h[k] exp(-j W k) -------------------
def Hd(hlist, W):
    return sum(c * cmath.exp(-1j * W * k) for k, c in enumerate(hlist))
avg3 = [1 / 3] * 3
print("\nmoving average (3):  H = e^{-jW}(1 + 2 cos W)/3")
print("      W        |H|     |1+2cosW|/3   phase (deg)")
for name, W in (("0", 0.0), ("pi/3", math.pi / 3), ("2pi/3", 2 * math.pi / 3), ("pi", math.pi)):
    Hv = Hd(avg3, W)
    ph = "undefined" if abs(Hv) < 1e-9 else f"{z(deg(cmath.phase(Hv))):9.2f}"
    print(f"  {name:6s}  {abs(Hv):9.4f}  {abs(1 + 2 * math.cos(W)) / 3:11.4f}  {ph:>9s}")
dif = [1, -1]
print("difference: |H| and 2|sin(W/2)| at W = pi/2:", round(abs(Hd(dif, math.pi / 2)), 4), round(2 * abs(math.sin(math.pi / 4)), 4))

# ---- 3. Drive the systems with a cosine and measure --------------------
def run_fir(hl, x):
    return [sum(hl[k] * x[n - k] for k in range(len(hl)) if n - k >= 0) for n in range(len(x))]
def run_rec(a, b, x):
    y, prev = [], 0.0
    for v in x:
        prev = a * prev + b * v
        y.append(prev)
    return y
def measure(y, W, N=120):
    """amplitude and phase of the cosine at frequency W over the last N samples (whole periods)."""
    n0 = len(y) - N
    c = 2 / N * sum(y[n0 + i] * math.cos(W * (n0 + i)) for i in range(N))
    s = 2 / N * sum(y[n0 + i] * math.sin(W * (n0 + i)) for i in range(N))
    return math.hypot(c, s), math.atan2(-s, c)
phi = 0.3
print("\ninput cos(W n + 0.3); measured output amplitude and phase, against |H| and 0.3 + arg H")
print("  system               W      A measured  A predicted  phase meas  phase pred (deg)")
for name, W, sim, Hv in (
        ("moving average", math.pi / 3, lambda x: run_fir(avg3, x), Hd(avg3, math.pi / 3)),
        ("moving average", math.pi / 2, lambda x: run_fir(avg3, x), Hd(avg3, math.pi / 2)),
        ("y=0.8y[n-1]+0.2x", math.pi / 2, lambda x: run_rec(0.8, 0.2, x), 0.2 / (1 - 0.8 * cmath.exp(-1j * math.pi / 2)))):
    x = [math.cos(W * n + phi) for n in range(600)]
    A, ph = measure(sim(x), W)
    print(f"  {name:17s}{W:7.4f}  {A:10.4f}  {abs(Hv):11.4f}  {deg(ph):10.2f}  {deg(phi + cmath.phase(Hv)):10.2f}")

# ---- 4. Delay: unit gain, linear phase ---------------------------------
k, W = 3, 0.4
Hv = cmath.exp(-1j * W * k)
print(f"\ndelay by {k}: |H| = {abs(Hv):.4f}, phase = {cmath.phase(Hv):.4f} rad = -W k = {-W * k:.4f}")

# ---- 5. Cascade multiplies, symmetry for real h ------------------------
W = 1.0
hc = [1 / 3, 0, 0, -1 / 3]          # moving average then difference
prod = Hd(avg3, W) * Hd(dif, W)
print(f"\ncascade at W = 1: H1 H2 = {prod:.5f}, H of h1*h2 = {Hd(hc, W):.5f}")
print(f"H(-0.7) = {Hd(avg3, -0.7):.5f}, conjugate of H(0.7) = {Hd(avg3, 0.7).conjugate():.5f}")

# ---- 6. First-order DT low-pass: H(W) = 0.2 / (1 - 0.8 e^{-jW}) --------
print("\nfirst-order DT low-pass (a = 0.8): |H| at W = 0, pi/2, pi:",
      [round(abs(0.2 / (1 - 0.8 * cmath.exp(-1j * W))), 4) for W in (0, math.pi / 2, math.pi)])
