"""Chapter 33 lab: the additive white Gaussian noise (AWGN) channel.

Run:  python3 ch33_awgn_channel.py
Standard library only.
"""
import math
import random

random.seed(33)
Q = lambda x: 0.5 * math.erfc(x / math.sqrt(2))

# ---- 1. SNR of a +-A signal in noise of standard deviation sigma -------
N = 400000
A, sigma = 1.0, 0.5
bits = [random.choice((-1.0, 1.0)) for _ in range(N)]
noise = [random.gauss(0, sigma) for _ in range(N)]
rx = [A * b + n for b, n in zip(bits, noise)]
ps = sum((A * b) ** 2 for b in bits) / N
pn = sum(n * n for n in noise) / N
print("y = A b + w, A = 1, sigma = 0.5, 400000 symbols")
print(f"  signal power {ps:.4f}, noise power {pn:.4f} (theory 0.2500)")
print(f"  SNR = {10 * math.log10(ps / pn):.2f} dB (theory {10 * math.log10(A * A / sigma ** 2):.2f} dB)")
print(f"  received power {sum(v * v for v in rx) / N:.4f} = signal + noise")

# ---- 2. BPSK bit error rate against Q(sqrt(2 Eb/N0)) -------------------
# One real sample per bit: Eb = A^2, noise variance sigma^2 = N0/2.
print("\nBPSK, one sample per bit, decision by the sign of y; 1e6 bits per point")
print("  Eb/N0 (dB)   measured BER   Q(sqrt(2 Eb/N0))")
M = 1000000
for db in (0, 2, 4, 6, 8):
    g = 10 ** (db / 10)
    s = math.sqrt(1 / (2 * g))                   # A = 1: Eb/N0 = 1/(2 s^2)
    err = 0
    for _ in range(M):
        b = 1.0 if random.random() < 0.5 else -1.0
        y = b + random.gauss(0, s)
        err += (y > 0) != (b > 0)
    print(f"  {db:7d}      {err / M:10.6f}      {Q(math.sqrt(2 * g)):10.6f}")

# ---- 3. Correlation receiver: L samples per bit -----------------------
print("\nL samples per bit, pulse a = 1/sqrt(L) per sample so Eb = 1, Eb/N0 = 4 dB")
g = 10 ** 0.4
s = math.sqrt(1 / (2 * g))
M = 300000
print("   L    measured BER   Q(sqrt(2 Eb/N0))")
for L in (1, 4, 8):
    a = 1 / math.sqrt(L)
    err = 0
    for _ in range(M):
        b = 1.0 if random.random() < 0.5 else -1.0
        c = sum(a * (a * b + random.gauss(0, s)) for _ in range(L))   # correlate with pulse
        err += (c > 0) != (b > 0)
    print(f"  {L:2d}    {err / M:10.6f}      {Q(math.sqrt(2 * g)):10.6f}")

# ---- 4. Eb/N0 needed for a target error rate ---------------------------
def need(target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if Q(math.sqrt(2 * 10 ** (mid / 10))) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2
print("\nEb/N0 for BPSK to reach a bit error rate")
for t in (1e-2, 1e-3, 1e-5, 1e-6):
    print(f"  BER {t:7.0e}: {need(t):5.2f} dB")

# ---- 5. Capacity C = B log2(1 + SNR) -----------------------------------
B = 1e6
print("\ncapacity of a 1 MHz AWGN channel")
print("  SNR (dB)   C (Mbit/s)   bits per sample (1/2) log2(1+SNR)")
for db in (0, 10, 20, 30):
    snr = 10 ** (db / 10)
    print(f"  {db:7d}   {B * math.log2(1 + snr) / 1e6:9.4f}      {0.5 * math.log2(1 + snr):8.4f}")

# ---- 6. Minimum Eb/N0 at spectral efficiency eta = C/B ----------------
print("\nminimum Eb/N0 = (2^eta - 1)/eta for reliable communication")
for eta in (4.0, 2.0, 1.0, 0.5, 0.1, 0.01):
    v = (2 ** eta - 1) / eta
    print(f"  eta = {eta:5.2f} bit/s/Hz: {v:7.4f} = {10 * math.log10(v):6.2f} dB")
print(f"  limit eta -> 0: ln 2 = {math.log(2):.4f} = {10 * math.log10(math.log(2)):.2f} dB")

# ---- 7. Noise level for a given SNR over a bandwidth ------------------
kB, T = 1.380649e-23, 290.0
for Bw, name in ((1e6, "1 MHz"), (20e6, "20 MHz")):
    n_dbm = 10 * math.log10(kB * T * Bw / 1e-3)
    print(f"\nthermal noise in {name}: {n_dbm:.2f} dBm; "
          f"for SNR = 20 dB the signal power is {n_dbm + 20:.2f} dBm")
