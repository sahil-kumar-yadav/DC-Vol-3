"""Chapter 31 lab: random variables, random processes, stationarity, ergodicity.

Run:  python3 ch31_random_signals.py
Standard library only.
"""
import math
import random

random.seed(31)

# ---- 1. Mean and variance of two random variables ----------------------
N = 200000
def mv(v):
    m = sum(v) / len(v)
    return m, sum((a - m) ** 2 for a in v) / len(v)
u = [random.uniform(-1, 1) for _ in range(N)]
g = [random.gauss(0, 1) for _ in range(N)]
mu, vu = mv(u)
mg, vg = mv(g)
print("200000 samples of each")
print(f"  uniform on [-1,1]: mean {mu:+.4f}  variance {vu:.4f}  (theory 0, 1/3 = {1 / 3:.4f})")
print(f"  Gaussian N(0,1)  : mean {mg:+.4f}  variance {vg:.4f}  (theory 0, 1)")

# ---- 2. Gaussian probabilities -----------------------------------------
print("\nfraction of Gaussian samples with |x| < k sigma, against erf(k/sqrt 2)")
for k in (1, 2, 3):
    frac = sum(abs(v) < k for v in g) / N
    print(f"  k = {k}: {frac:.4f}   theory {math.erf(k / math.sqrt(2)):.4f}")

# ---- 3. Random-phase cosine: ensemble averages -------------------------
W0 = 0.9
R = 20000
phases = [random.uniform(0, 2 * math.pi) for _ in range(R)]
def x_(n, th):
    return math.cos(W0 * n + th)
print("\nx[n] = cos(0.9 n + Theta), Theta uniform; ensemble of 20000 realisations")
for n in (3, 40):
    vals = [x_(n, t) for t in phases]
    m, v = mv(vals)
    print(f"  n = {n:2d}: mean {m:+.4f}  variance {v:.4f}  (theory 0, 0.5)")
print("  ensemble E[x[n] x[n+k]] at n = 3 and n = 40, against (1/2) cos(0.9 k)")
for k in (0, 1, 3):
    e3 = sum(x_(3, t) * x_(3 + k, t) for t in phases) / R
    e40 = sum(x_(40, t) * x_(40 + k, t) for t in phases) / R
    print(f"    k = {k}: {e3:+.4f} {e40:+.4f}   theory {0.5 * math.cos(W0 * k):+.4f}")

# ---- 4. Ergodicity: one realisation, time averages ---------------------
th = phases[0]
T = 100000
one = [x_(n, th) for n in range(T)]
print("\none realisation, 100000 samples")
print(f"  time-average mean {sum(one) / T:+.4f}, power {sum(v * v for v in one) / T:.4f}")
for k in (0, 1, 3):
    ta = sum(one[n] * one[n + k] for n in range(T - k)) / (T - k)
    print(f"  time average of x[n]x[n+k], k = {k}: {ta:+.4f}   theory {0.5 * math.cos(W0 * k):+.4f}")

# ---- 5. A stationary-looking process that is not ergodic ---------------
print("\nx[n] = A for all n, A = +-1 at random: ensemble mean 0, but each record has time mean +-1")
means = []
for _ in range(6):
    A = random.choice((-1.0, 1.0))
    rec = [A] * 1000
    means.append(sum(rec) / 1000)
print("  time means of six records:", means)

# ---- 6. Non-stationary: variance grows with n --------------------------
R = 20000
print("\nrandom walk s[n] = w[1] + ... + w[n], w[i] Gaussian N(0,1): variance at n")
walks = []
for _ in range(R):
    s, path = 0.0, []
    for n in range(1, 41):
        s += random.gauss(0, 1)
        path.append(s)
    walks.append(path)
for n in (1, 10, 40):
    m, v = mv([p[n - 1] for p in walks])
    print(f"  n = {n:2d}: variance {v:7.3f}  (theory {n})")

# ---- 7. Filtered white noise: autocorrelation sigma^2 sum h[i] h[i+k] --
sigma = 2.0
w = [random.gauss(0, sigma) for _ in range(T + 2)]
y = [(w[n] + w[n + 1] + w[n + 2]) / 3 for n in range(T)]
print("\nmoving average (3) of white noise, sigma = 2 (sigma^2 = 4), one long record")
print("   k   estimate   theory sigma^2 * [3, 2, 1, 0]/9")
for k, th in zip(range(4), (3, 2, 1, 0)):
    est = sum(y[n] * y[n + k] for n in range(T - k)) / (T - k)
    print(f"  {k:2d}   {est:+8.4f}   {4 * th / 9:8.4f}")
