"""Chapter 23 lab: aliasing and anti-alias filtering.

Run:  python3 ch23_aliasing.py
Standard library only.
"""
import cmath
import math

fs = 8000.0

def alias(f, fs):
    """Apparent frequency in [0, fs/2] of a tone f sampled at fs."""
    return abs(f - fs * round(f / fs))

# ---- 1. Apparent frequency, found by formula and by a DFT peak ---------
N = 64
def peak_hz(f):
    x = [math.cos(2 * math.pi * f * n / fs + 0.3) for n in range(N)]
    best, kbest = -1.0, 0
    for k in range(N // 2 + 1):
        c = abs(sum(x[n] * cmath.exp(-2j * math.pi * k * n / N)
                    for n in range(N)))
        if c > best:
            best, kbest = c, k
    return kbest * fs / N
print("tone f sampled at fs = 8000 Hz: apparent frequency")
print("    f (Hz)   formula   DFT peak (N = 64)")
for f in (1000, 3000, 3900, 5000, 7000, 8500, 9000, 12000):
    print(f"  {f:7d}  {alias(f, fs):8.1f}   {peak_hz(f):8.1f}")

# ---- 2. Phase reversal for a sine above fs/2 ---------------------------
s1 = [round(math.sin(2 * math.pi * 1000 * n / fs), 4) + 0.0 for n in range(5)]
s7 = [round(math.sin(2 * math.pi * 7000 * n / fs), 4) + 0.0 for n in range(5)]
s9 = [round(math.sin(2 * math.pi * 9000 * n / fs), 4) + 0.0 for n in range(5)]
print("\nsin samples, n = 0..4")
print("  1000 Hz:", s1)
print("  7000 Hz:", s7, " (= minus the 1000 Hz list)")
print("  9000 Hz:", s9, " (= the 1000 Hz list)")

# ---- 3. Butterworth anti-alias filter: attenuation of the interferer ---
def gain_db(f, fc, n):
    return -10 * math.log10(1 + (f / fc) ** (2 * n))
print("\nspeech fs = 8 kHz, band edge 3.4 kHz (fc = 3.4 kHz, the -3 dB point)")
print("  an interferer at 5 kHz aliases to 3 kHz")
print("  order n   gain at 5 kHz (dB)")
for n in (1, 2, 4, 8):
    print(f"  {n:5d}     {gain_db(5000, 3400, n):9.2f}")

# ---- 4. Order needed for 60 dB, with and without oversampling ----------
def order_needed(f_stop, fc, atten_db):
    n = 1
    while -gain_db(f_stop, fc, n) < atten_db:
        n += 1
    return n
print("\norder n of a Butterworth filter to reach 60 dB at the first alias")
print("  the first alias of the band edge 3.4 kHz is at fs - 3.4 kHz")
for fs_k in (8000.0, 16000.0, 48000.0):
    f_stop = fs_k - 3400.0
    print(f"  fs = {fs_k / 1000:5.1f} kHz: stop at {f_stop / 1000:5.1f} kHz, "
          f"n = {order_needed(f_stop, 3400.0, 60.0)}")

# ---- 5. Signal-to-alias ratio with a first-order RC filter -------------
fc_rc = 3400.0
print("\ntone 1 kHz (wanted) and tone 7 kHz (alias of 1 kHz), fs = 8 kHz")
g_want = 10 ** (gain_db(1000, fc_rc, 1) / 20)
g_alias = 10 ** (gain_db(7000, fc_rc, 1) / 20)
print(f"  RC gains: 1 kHz {g_want:.4f}, 7 kHz {g_alias:.4f}")
print(f"  interferer to signal after the filter: "
      f"{20 * math.log10(g_alias / g_want):.2f} dB")
