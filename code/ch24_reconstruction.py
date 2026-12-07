"""Chapter 24 lab: reconstruction of signals from samples.

Run:  python3 ch24_reconstruction.py
Standard library only.
"""
import math

def sinc(x):
    return 1.0 if x == 0 else math.sin(math.pi * x) / (math.pi * x)

# ---- 1. Zero-order hold droop |sinc(f/fs)| -----------------------------
print("zero-order hold gain |sinc(f/fs)|")
print("    f/fs     gain    dB")
for r in (0.05, 0.1, 0.25, 0.4, 0.5, 0.9, 1.0):
    g = abs(sinc(r))
    db = "   -inf" if g < 1e-12 else f"{20 * math.log10(g):7.2f}"
    print(f"   {r:5.2f}   {g:7.4f}  {db}")

# ---- 2. Three reconstructions of a sampled sine ------------------------
f0 = 1.0
x = lambda t: math.sin(2 * math.pi * f0 * t + 0.5)
ts = [0.37 + 0.0413 * i for i in range(60)]          # test times
def zoh(t, fs):
    return x(math.floor(t * fs) / fs)
def lin(t, fs):
    n = math.floor(t * fs)
    a = t * fs - n
    return (1 - a) * x(n / fs) + a * x((n + 1) / fs)
def snc(t, fs, N=300):
    return sum(x(n / fs) * sinc(t * fs - n) for n in range(-N, N + 1))
print("\nmax error over 60 test times for x = sin(2 pi t + 0.5)")
print("    fs    f0/fs   zero-order   linear    sinc (601 terms)")
for fs in (5.0, 10.0, 20.0, 40.0):
    e1 = max(abs(x(t) - zoh(t, fs)) for t in ts)
    e2 = max(abs(x(t) - lin(t, fs)) for t in ts)
    e3 = max(abs(x(t) - snc(t, fs)) for t in ts)
    print(f"  {fs:5.1f}  {f0 / fs:6.3f}   {e1:9.4f}   {e2:8.4f}   {e3:8.4f}")

# ---- 3. Rule-of-thumb errors -------------------------------------------
print("\nbounds: ZOH 2 pi f0/fs, linear (1/8)(2 pi f0/fs)^2")
for fs in (10.0, 20.0, 40.0):
    w = 2 * math.pi * f0 / fs
    print(f"  fs = {fs:4.0f}: ZOH {w:.4f}   linear {w * w / 8:.4f}")

# ---- 4. Image rejection of the hold and a droop compensator ------------
fs = 8000.0
print("\nfs = 8 kHz, tone 1 kHz; its first image is at 7 kHz")
g1, g7 = abs(sinc(1000 / fs)), abs(sinc(7000 / fs))
print(f"  hold gain at 1 kHz {g1:.4f}, at 7 kHz {g7:.4f}, "
      f"image {20 * math.log10(g7 / g1):.2f} dB below the tone")
a = 0.0554
print("\n3-tap compensator [-a, 1+2a, -a], a = 0.0554: gain 1 + 2a - 2a cos(W)")
print("    f/fs    hold    comp    product")
for r in (0.05, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5):
    W = 2 * math.pi * r
    hold = abs(sinc(r))
    comp = 1 + 2 * a - 2 * a * math.cos(W)
    print(f"   {r:5.2f}  {hold:6.4f}  {comp:6.4f}  {hold * comp:7.4f}")
