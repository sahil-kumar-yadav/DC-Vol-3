"""Chapter 26 lab: the discrete Fourier transform (DFT).

Run:  python3 ch26_dft.py
Standard library only.
"""
import cmath
import math

def z(v):
    return complex(round(v.real, 6) + 0.0, round(v.imag, 6) + 0.0)

def dft(x):
    N = len(x)
    return [sum(x[n] * cmath.exp(-2j * math.pi * k * n / N) for n in range(N))
            for k in range(N)]

def idft(X):
    N = len(X)
    return [sum(X[k] * cmath.exp(2j * math.pi * k * n / N) for k in range(N)) / N
            for n in range(N)]

# ---- 1. A four-point example and the inverse ---------------------------
x = [1.0, 2.0, 3.0, 4.0]
X = dft(x)
print("x =", x)
print("X[k] =", [z(v) for v in X])
print("max |idft(X) - x| =", f"{max(abs(a - b) for a, b in zip(idft(X), x)):.1e}")
print("real input: X[N-k] = conj X[k]:", z(X[3]) == z(X[1].conjugate()))

# ---- 2. DFT = samples of the DTFT --------------------------------------
x8 = [1.0, 2.0, 0.0, -1.0, 3.0, 0.5, -2.0, 1.0]
N = len(x8)
X8 = dft(x8)
def dtft(W):
    return sum(v * cmath.exp(-1j * W * n) for n, v in enumerate(x8))
print("\nN = 8: X[k] against the DTFT at W = 2 pi k / 8, largest difference:",
      f"{max(abs(X8[k] - dtft(2 * math.pi * k / N)) for k in range(N)):.1e}")

# ---- 3. A tone on a bin, and between two bins --------------------------
N = 16
def mags(f_bins, window=False):
    x = [math.cos(2 * math.pi * f_bins * n / N) for n in range(N)]
    if window:
        x = [v * 0.5 * (1 - math.cos(2 * math.pi * n / N)) for n, v in enumerate(x)]
    return [abs(v) for v in dft(x)]
on = mags(3.0)
print("\ncos with 3 cycles in N = 16 samples: |X[k]|, k = 0..8")
print("  ", [round(v, 4) + 0.0 for v in on[:9]])
off = mags(3.5)
print("3.5 cycles (between bins 3 and 4):")
print("  ", [round(v, 4) + 0.0 for v in off[:9]])
offh = mags(3.5, window=True)
print("same with a Hann window:")
print("  ", [round(v, 4) + 0.0 for v in offh[:9]])
print(f"bin 7 relative to the peak: rectangular "
      f"{20 * math.log10(off[7] / max(off)):.1f} dB, Hann "
      f"{20 * math.log10(offh[7] / max(offh)):.1f} dB")

# ---- 4. Zero padding gives more samples of the same DTFT ---------------
p = [1.0] * 5
P5, P20 = dft(p), dft(p + [0.0] * 15)
print("\npulse of length 5, N = 5 and N = 20 (zero padded): |X|")
print("  N = 5 :", [round(abs(v), 4) for v in P5])
print("  N = 20:", [round(abs(v), 4) for v in P20[:11]])
print("  every 4th value of the N = 20 list equals the N = 5 list:",
      all(abs(abs(P20[4 * k]) - abs(P5[k])) < 1e-9 for k in range(5)))

# ---- 5. Circular convolution -------------------------------------------
def conv(a, b):
    y = [0.0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            y[i + j] += u * v
    return y
a, b = [1.0, 2.0, 3.0, 4.0], [1.0, 1.0, 0.0, 0.0]
yc = idft([p * q for p, q in zip(dft(a), dft(b))])
print("\nx =", a, " h =", b[:2])
print("linear convolution :", conv(a, b[:2]))
print("DFT product (N = 4):", [round(v.real, 6) + 0.0 for v in yc])
ap, bp = a + [0.0] * 4, b + [0.0] * 4
yp = idft([p * q for p, q in zip(dft(ap), dft(bp))])
print("DFT product (N = 8):", [round(v.real, 6) + 0.0 for v in yp])

# ---- 6. Parseval and the frequency axis --------------------------------
e_t = sum(v * v for v in x8)
e_f = sum(abs(v) ** 2 for v in X8) / len(x8)
print(f"\nParseval: sum |x|^2 = {e_t:.6f}, (1/N) sum |X|^2 = {e_f:.6f}")
fs, N = 8000.0, 64
print(f"fs = 8 kHz, N = 64: bin spacing {fs / N:.1f} Hz; 1 kHz is bin "
      f"{1000 / (fs / N):.0f}; bin 32 is {32 * fs / N:.0f} Hz")
