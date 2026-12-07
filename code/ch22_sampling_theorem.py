"""Chapter 22 lab: sampling and reconstruction by sinc interpolation.

Run:  python3 ch22_sampling_theorem.py
Standard library only.
"""
import math

def sinc(x):
    return 1.0 if x == 0 else math.sin(math.pi * x) / (math.pi * x)

# ---- 1. Spectrum replicas: samples of cos at fs give the same list -----
fs = 8000.0
print("samples of cos(2 pi f n / fs) at fs = 8000 Hz for three tones")
for f in (1000.0, 7000.0, 9000.0):
    xs = [round(math.cos(2 * math.pi * f * n / fs), 4) + 0.0
          for n in range(6)]
    print(f"  f = {f:6.0f} Hz: {xs}")
print("f = 1000, 7000 = fs - 1000, 9000 = fs + 1000 give identical samples")

# ---- 2. Sinc interpolation of a band-limited signal --------------------
f1, f2 = 3.0, 7.0                    # Hz; bandwidth B = 7 Hz
x = lambda t: math.sin(2 * math.pi * f1 * t) + 0.5 * math.cos(2 * math.pi * f2 * t + 0.4)
def recon(t, fs, N):
    Ts = 1.0 / fs
    return sum(x(n * Ts) * sinc((t - n * Ts) / Ts) for n in range(-N, N + 1))
ts = [0.013 + 0.0371 * i for i in range(40)]      # test times in (0, 1.5)
print("\nsinc reconstruction, B = 7 Hz: max error at 40 test times")
print("  fs (Hz)  terms (2N+1)   max |x - x_hat|")
for fsr, N in ((20.0, 100), (20.0, 400), (20.0, 1600), (14.5, 400),
               (16.0, 400), (40.0, 400), (10.0, 400)):
    err = max(abs(x(t) - recon(t, fsr, N)) for t in ts)
    print(f"  {fsr:6.1f}   {2 * N + 1:8d}        {err:.4f}")

# ---- 3. Nyquist rates of familiar systems ------------------------------
print("\nminimum rate 2B for some bandwidths (Hz):")
for name, B in (("telephone speech", 4000.0), ("CD audio", 20000.0),
                ("1 Mbit/s NRZ main lobe", 1.0e6)):
    print(f"  {name:24s} B = {B:10.0f}  2B = {2 * B:10.0f}")

# ---- 4. Impulse train: spectrum of the sampled signal ------------------
# X_s(f) = fs * sum_k X(f - k fs). Test with x(t) = exp(-a|t|),
# X(f) = 2a/(a^2 + (2 pi f)^2), using the DTFT sum of the samples.
a, fs4 = 20.0, 200.0
Ts = 1.0 / fs4
Xc = lambda f: 2 * a / (a * a + (2 * math.pi * f) ** 2)
def Xd(f, N=6000):
    return sum(math.exp(-a * abs(n * Ts)) * math.cos(2 * math.pi * f * n * Ts)
               for n in range(-N, N + 1))
print("\nsampled-signal spectrum vs fs * sum_k X(f - k fs), fs = 200 Hz")
print("     f      sum of samples   fs*sum_k X(f-k fs)")
for f in (0.0, 30.0, 80.0, 100.0):
    rep = fs4 * sum(Xc(f - k * fs4) for k in range(-3000, 3001))
    print(f"  {f:6.1f}    {Xd(f):10.4f}        {rep:10.4f}")
