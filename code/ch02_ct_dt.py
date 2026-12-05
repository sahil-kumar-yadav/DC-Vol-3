"""Chapter 2 lab: continuous-time and discrete-time signals; sampling.

Run:  python3 ch02_ct_dt.py
Standard library only.
"""
import math

# ---- 1. Sampling a cosine: x[n] = x(n Ts) ------------------------------
f0, fs = 50.0, 400.0
Ts = 1.0 / fs
print(f"f0 = {f0:.0f} Hz, fs = {fs:.0f} Hz, Ts = {Ts * 1e3:.2f} ms")
Omega = 2 * math.pi * f0 / fs
print(f"Omega = 2 pi f0/fs = {Omega:.6f} rad/sample  (pi/4 = {math.pi / 4:.6f})")
def z(v):
    return 0.0 if abs(v) < 1e-12 else v      # print -0.000000 as 0.000000

print("  n   t = n Ts (ms)   x(n Ts)    cos(pi n/4)")
for n in range(0, 9):
    a = z(math.cos(2 * math.pi * f0 * n * Ts))
    b = z(math.cos(math.pi * n / 4))
    print(f"  {n}   {n * Ts * 1e3:9.2f}   {a:9.6f}   {b:9.6f}")
worst = max(abs(math.cos(2 * math.pi * f0 * n * Ts) - math.cos(math.pi * n / 4))
            for n in range(201))
print(f"largest difference over n = 0..200: {worst:.1e}")

# ---- 2. A discrete-time signal exists only at integers -----------------
def xd(n):
    if n != int(n):
        return None            # undefined, NOT zero
    n = int(n)
    return 0.8 ** n if n >= 0 else 0.0

print("\nx[n] = 0.8^n for n >= 0, else 0:")
print("  n:    ", [n for n in range(-2, 6)])
print("  x[n]: ", [round(xd(n), 4) for n in range(-2, 6)])
print("  x[2.5] =", xd(2.5), "(undefined)")

# ---- 3. Telephone and CD audio -----------------------------------------
fs_tel = 8000.0
print(f"\ntelephone: Ts = {1e6 / fs_tel:.0f} us, {fs_tel:.0f} samples per second")
print(f"  8 bits per sample -> {fs_tel * 8:.0f} bit/s")
fs_cd, bits_cd, ch = 44100, 16, 2
n_samples = fs_cd * 60 * ch
print(f"CD audio, one minute, stereo: {n_samples} samples, "
      f"{n_samples * bits_cd} bits = {n_samples * bits_cd / 8e6:.3f} MB")

# ---- 4. A sequence with no time axis -----------------------------------
symbols = [1, -1, 3, 1, -3]
print("\nsymbol sequence s[k]:", {k: v for k, v in enumerate(symbols)})
