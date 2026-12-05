"""Chapter 3 lab: quantising, noise immunity of digital signals, PAM.

Run:  python3 ch03_analog_digital.py
Standard library only.
"""
import math
import random

# ---- 1. A uniform (mid-rise) quantiser ---------------------------------
xmax, b = 1.0, 3
L = 2 ** b
D = 2 * xmax / L                      # step size

def quantise(x):
    m = math.floor(x / D)             # which cell x lies in
    m = max(-L // 2, min(L // 2 - 1, m))
    return D * (m + 0.5), m + L // 2  # level, index 0..L-1

print(f"b = {b} bits, L = {L} levels, step D = {D}")
print("levels:", [D * (m + 0.5) for m in range(-L // 2, L // 2)])
for x in (0.3, -0.7, 0.99):
    q, k = quantise(x)
    print(f"  x = {x:5.2f} -> xhat = {q:6.3f}  index {k} = {k:0{b}b}  error {q - x:+.3f}")
print(f"  error bound D/2 = {D / 2}")

# ---- 2. Error of a quantised sine --------------------------------------
print("\nquantising 0.99 sin(2 pi t), 20000 points:")
for bits in (3, 4, 8):
    Lb = 2 ** bits
    Db = 2.0 / Lb
    mx, ms = 0.0, 0.0
    N = 20000
    for i in range(N):
        v = 0.99 * math.sin(2 * math.pi * i / N)
        m = math.floor(v / Db)
        e = Db * (m + 0.5) - v
        mx = max(mx, abs(e))
        ms += e * e
    print(f"  b = {bits}: max |e| = {mx:.5f} (D/2 = {Db / 2:.5f}),"
          f" mean square e = {ms / N:.3e}, D^2/12 = {Db * Db / 12:.3e}")

# ---- 3. Why digital resists noise --------------------------------------
def Qf(x):
    return 0.5 * math.erfc(x / math.sqrt(2))

A = 1.0
print("\nbinary +-1 decision at 0, Gaussian noise of standard deviation s:")
for s in (0.25, 0.5):
    print(f"  s = {s}: Q(A/s) = Q({A / s:.0f}) = {Qf(A / s):.4e}")
random.seed(7)
N, s = 200000, 0.5
errs = 0
for _ in range(N):
    bit = random.choice((-1.0, 1.0))
    rx = bit + random.gauss(0.0, s)
    if (rx > 0) != (bit > 0):
        errs += 1
print(f"  simulation, s = 0.5, {N} bits: {errs} errors, rate {errs / N:.4f}")

s = 0.25
p = Qf(A / s)
print("\nK hops of s = 0.25 (signal power 1):")
for K in (1, 5, 10):
    snr = 10 * math.log10(1.0 / (K * s * s))
    print(f"  K = {K:2d}: analog SNR = {snr:5.2f} dB, digital error rate <= K p = {K * p:.3e}")

# ---- 4. A four-level PAM waveform --------------------------------------
levels = {(0, 0): -3, (0, 1): -1, (1, 0): 1, (1, 1): 3}
bits = [1, 0, 0, 1, 1, 1, 0, 0]
pairs = list(zip(bits[0::2], bits[1::2]))
syms = [levels[p] for p in pairs]
T = 1e-3
M = 4
Rs = 1.0 / T
print(f"\nbits {bits} -> pairs {pairs} -> symbols {syms}")
print(f"  T = 1 ms: Rs = {Rs:.0f} baud, Rb = Rs log2(M) = {Rs * math.log2(M):.0f} bit/s")
print(f"  mean square of the four levels = {sum(v * v for v in levels.values()) / 4}")

# ---- 5. The 4-20 mA analog signal --------------------------------------
frac = 0.375
print(f"\n4-20 mA loop: {frac * 100:.1f} % of range = {4 + 16 * frac:.2f} mA")
for bits in (8, 10, 12):
    print(f"  a {bits}-bit converter: step = {16 / 2 ** bits:.6f} mA")

# ---- 6. The ten-point example used in the figure -----------------------
Dq = 0.5
vals = [0.9 * math.cos(2 * math.pi * 0.1 * n) for n in range(10)]
qs = [Dq * (math.floor(v / Dq) + 0.5) for v in vals]
print("\n0.9 cos(2 pi t) sampled every 0.1 s, then quantised with step 0.5:")
print("  samples  :", [round(v, 4) for v in vals])
print("  quantised:", qs)
