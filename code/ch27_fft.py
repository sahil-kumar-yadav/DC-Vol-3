"""Chapter 27 lab: the fast Fourier transform (radix-2, decimation in time).

Run:  python3 ch27_fft.py
Standard library only.
"""
import cmath
import math
import random

def dft(x):
    N = len(x)
    return [sum(x[n] * cmath.exp(-2j * math.pi * k * n / N) for n in range(N))
            for k in range(N)]

count = {"mul": 0, "add": 0}

def fft(x):
    """Recursive radix-2 FFT; len(x) must be a power of two."""
    N = len(x)
    if N == 1:
        return [x[0]]
    E = fft(x[0::2])
    O = fft(x[1::2])
    X = [0j] * N
    for k in range(N // 2):
        t = cmath.exp(-2j * math.pi * k / N) * O[k]
        count["mul"] += 1
        X[k] = E[k] + t
        X[k + N // 2] = E[k] - t
        count["add"] += 2
    return X

def z(v):
    return complex(round(v.real, 6) + 0.0, round(v.imag, 6) + 0.0)

# ---- 1. N = 4 by hand: two 2-point transforms and one butterfly stage --
x = [1.0, 2.0, 3.0, 4.0]
E, O = fft(x[0::2]), fft(x[1::2])
print("x =", x, " even samples", x[0::2], " odd samples", x[1::2])
print("2-point transforms: E =", [z(v) for v in E], " O =", [z(v) for v in O])
print("twiddle W_4^1 = e^{-j pi/2} =", z(cmath.exp(-2j * math.pi / 4)))
print("X = E + W O, E - W O:", [z(v) for v in fft(x)])
print("matches the DFT of Chapter 26:", [z(v) for v in dft(x)])

# ---- 2. Agreement with the DFT on random data --------------------------
random.seed(27)
print("\nlargest |FFT - DFT| for random inputs")
for N in (8, 64, 256):
    r = [complex(random.uniform(-1, 1), random.uniform(-1, 1)) for _ in range(N)]
    d = max(abs(a - b) for a, b in zip(fft(r), dft(r)))
    print(f"  N = {N:4d}: {d:.1e}")

# ---- 3. Operation counts -----------------------------------------------
print("\ncomplex multiplications: direct N^2 against FFT (N/2) log2 N")
print("      N     direct N^2   FFT counted   (N/2)log2 N   speed-up")
for N in (8, 64, 1024, 4096):
    r = [random.uniform(-1, 1) for _ in range(N)]
    count["mul"] = 0
    fft(r)
    formula = N // 2 * int(math.log2(N))
    print(f"  {N:5d}   {N * N:10d}   {count['mul']:11d}   {formula:11d}"
          f"   {N * N / count['mul']:8.1f}")

# ---- 4. Fast convolution -----------------------------------------------
def conv(a, b):
    y = [0.0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            y[i + j] += u * v
    return y
def ifft(X):
    N = len(X)
    return [v.conjugate() / N for v in fft([w.conjugate() for w in X])]
a = [random.uniform(-1, 1) for _ in range(100)]
b = [random.uniform(-1, 1) for _ in range(29)]
L = 128                              # >= 100 + 29 - 1 = 128
A = fft(a + [0.0] * (L - len(a)))
B = fft(b + [0.0] * (L - len(b)))
y = [v.real for v in ifft([p * q for p, q in zip(A, B)])][:len(a) + len(b) - 1]
print("\nconvolution of lengths 100 and 29 through 128-point FFTs:")
print(f"  largest difference from direct convolution: "
      f"{max(abs(p - q) for p, q in zip(y, conv(a, b))):.1e}")
print(f"  direct multiplications {100 * 29}; FFT route "
      f"3 x {L // 2 * 7} + {L} = {3 * (L // 2 * 7) + L}")

# ---- 5. A spectrum with the FFT ----------------------------------------
fs, N = 8000.0, 256
tones = ((1000.0, 1.0), (2500.0, 0.5))
sig = [sum(A_ * math.sin(2 * math.pi * f * n / fs) for f, A_ in tones)
       for n in range(N)]
S = fft(sig)
peaks = sorted(range(N // 2), key=lambda k: -abs(S[k]))[:2]
print("\ntwo tones, 1 kHz (A = 1) and 2.5 kHz (A = 0.5), N = 256, fs = 8 kHz")
for k in sorted(peaks):
    print(f"  bin {k:3d} = {k * fs / N:7.1f} Hz, amplitude 2|X|/N = "
          f"{2 * abs(S[k]) / N:.4f}")
