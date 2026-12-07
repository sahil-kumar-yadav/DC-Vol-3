"""Chapter 32 lab: white noise, Gaussian noise, thermal noise.

Run:  python3 ch32_white_gaussian_noise.py
Standard library only.
"""
import math
import random

random.seed(32)
Q = lambda x: 0.5 * math.erfc(x / math.sqrt(2))

def mv(v):
    m = sum(v) / len(v)
    return m, sum((a - m) ** 2 for a in v) / len(v)

# ---- 1. White noise: autocorrelation is a spike ------------------------
N = 200000
sig = 1.5
w = [random.gauss(0, sig) for _ in range(N)]
print("Gaussian white noise, sigma = 1.5 (sigma^2 = 2.25), time-average autocorrelation")
for k in range(5):
    est = sum(w[n] * w[n + k] for n in range(N - k)) / (N - k)
    print(f"  k = {k}: {est:+.4f}")

# ---- 2. Central limit theorem: sums of uniform variables ---------------
print("\nstandardised sums of K uniform variables: fraction beyond 2 sigma and 3 sigma")
print("   K    P(|x|>2)  Gaussian    P(|x|>3)  Gaussian")
M = 200000
for K in (1, 2, 4, 12):
    s = [sum(random.random() for _ in range(K)) for _ in range(M)]
    m, v = mv(s)
    sd = math.sqrt(v)
    f2 = sum(abs(a - m) > 2 * sd for a in s) / M
    f3 = sum(abs(a - m) > 3 * sd for a in s) / M
    print(f"  {K:3d}   {f2:8.4f}  {2 * Q(2):8.4f}   {f3:9.5f} {2 * Q(3):9.5f}")

# ---- 3. Box-Muller: Gaussian from two uniform numbers ------------------
g = []
for _ in range(M // 2):
    u1, u2 = 1.0 - random.random(), random.random()
    r = math.sqrt(-2 * math.log(u1))
    g.append(r * math.cos(2 * math.pi * u2))
    g.append(r * math.sin(2 * math.pi * u2))
m, v = mv(g)
print(f"\nBox-Muller, {len(g)} values: mean {m:+.4f}, variance {v:.4f}")
print("  x    simulated P(x' > x)    Q(x)")
for x in (0.0, 1.0, 2.0, 3.0):
    print(f"  {x:3.1f}   {sum(a > x for a in g) / len(g):.5f}            {Q(x):.5f}")

# ---- 4. The Q function -------------------------------------------------
print("\nQ(x) = (1/2) erfc(x / sqrt 2):")
for x in (0, 1, 2, 3, 4, 5, 6):
    print(f"  Q({x}) = {Q(x):.3e}")

# ---- 5. Thermal noise power kTB ----------------------------------------
kB, T = 1.380649e-23, 290.0
print("\nthermal noise power k T B at T = 290 K")
for B in (1e3, 1e6, 20e6):
    P = kB * T * B
    print(f"  B = {B:10.0f} Hz: P = {P:.3e} W = {10 * math.log10(P / 1e-3):8.2f} dBm")
print(f"  per hertz: {10 * math.log10(kB * T / 1e-3):.2f} dBm/Hz")
print(f"  rms open-circuit voltage of 50 ohm, 1 MHz: "
      f"{math.sqrt(4 * kB * T * 50 * 1e6) * 1e6:.3f} microvolt")

# ---- 6. Band-limited white noise: samples 1/(2B) apart are uncorrela ---
B = 1.0
Kc = 2000
comps = [(random.uniform(0, B), random.uniform(0, 2 * math.pi)) for _ in range(Kc)]
amp = math.sqrt(2.0 / Kc)
def xb(t):
    return amp * sum(math.cos(2 * math.pi * f * t + p) for f, p in comps)
step = 1 / (4 * B)
S = [xb(i * step) for i in range(3000)]
print("\nband-limited noise (B = 1, variance 1): sample correlation at lag j*(1/(4B))")
print("  lag    estimate   sinc(2 B tau)")
for j in range(5):
    est = sum(S[i] * S[i + j] for i in range(len(S) - j)) / (len(S) - j)
    tau = j * step
    sc = 1.0 if tau == 0 else math.sin(2 * math.pi * B * tau) / (2 * math.pi * B * tau)
    print(f"  {j:3d}   {est:+9.4f}   {sc:+9.4f}")

# ---- 7. Gaussian noise through a filter stays Gaussian -----------------
y = [(w[n] + w[n + 1] + w[n + 2]) / 3 for n in range(N - 2)]
m, v = mv(y)
sd = math.sqrt(v)
print(f"\nmoving average (3) of the white noise: variance {v:.4f} (theory 2.25/3 = {2.25 / 3:.4f})")
for k in (1, 2, 3):
    print(f"  P(|y| < {k} sigma_y) = {sum(abs(a) < k * sd for a in y) / len(y):.4f}"
          f"   theory {math.erf(k / math.sqrt(2)):.4f}")
