"""Chapter 6 lab: energy and power of continuous- and discrete-time signals.

Run:  python3 ch06_energy_power.py
Standard library only.
"""
import cmath
import math

def trap(f, a, b, n=200000):
    h = (b - a) / n
    return h * (0.5 * f(a) + sum(f(a + i * h) for i in range(1, n)) + 0.5 * f(b))

# ---- 1. Energy of three pulses -----------------------------------------
A, tau = 3.0, 2e-3
E_rect = trap(lambda t: A * A if 0 <= t <= tau else 0.0, -1e-3, 3e-3, 40000)
print(f"rectangular pulse A = 3 V, width 2 ms: E = {E_rect:.5f} V^2 s  (A^2 tau = {A * A * tau:.5f})")
a = 2.0
E_exp = trap(lambda t: math.exp(-2 * a * t), 0.0, 20.0)
print(f"e^(-2t) u(t): E = {E_exp:.5f}   (1/(2a) = {1 / (2 * a):.5f})")
E_tri = trap(lambda t: (1 - abs(t)) ** 2, -1.0, 1.0)
print(f"triangle 1 - |t| on [-1, 1]: E = {E_tri:.6f}   (2/3 = {2 / 3:.6f})")

# ---- 2. Power of a sinusoid: window average ----------------------------
A, f = 3.0, 50.0
w = 2 * math.pi * f
print("\nP(T) = (1/2T) int_-T^T x^2 dt for x = 3 cos(2 pi 50 t):")
for T in (0.0137, 0.1037, 1.0037, 10.0037):
    P = trap(lambda t: (A * math.cos(w * t)) ** 2, -T, T, 400000) / (2 * T)
    formula = A * A / 2 + A * A * math.sin(2 * w * T) / (4 * w * T)
    print(f"  T = {T:8.4f} s: P(T) = {P:.5f}   formula {formula:.5f}   A^2/2 = {A * A / 2}")

# ---- 3. Complex exponential and a constant -----------------------------
z = lambda t: 2.0 * cmath.exp(1j * 7.0 * t)
Pz = trap(lambda t: abs(z(t)) ** 2, -5, 5, 20000) / 10
print(f"\n2 e^(j7t): |z|^2 = 4 for all t, power {Pz:.4f}")

# ---- 4. Discrete time --------------------------------------------------
E_d = sum(0.8 ** (2 * n) for n in range(0, 400))
print(f"\n0.8^n u[n]: E = {E_d:.6f}   (1/(1 - 0.64) = {1 / (1 - 0.64):.6f})")
print("unit step u[n]: P(N) = (N + 1)/(2N + 1):")
for N in (10, 100, 1000):
    print(f"  N = {N:4d}: {(N + 1) / (2 * N + 1):.5f}")

# ---- 5. A ramp is neither ----------------------------------------------
print("\nramp x(t) = t: E(T) and P(T) over [-T, T]:")
for T in (1, 10, 100):
    E = trap(lambda t: t * t, -T, T, 20000)
    print(f"  T = {T:3d}: E(T) = {E:12.2f}, P(T) = {E / (2 * T):10.4f}  (T^2/3 = {T * T / 3:.4f})")

# ---- 6. Finite energy means zero power ---------------------------------
print("\ne^(-2t) u(t): P(T) = E/(2T) -> 0:")
for T in (10, 100, 1000):
    E = trap(lambda t: math.exp(-4 * t), 0.0, 5.0, 100000)
    print(f"  T = {T:4d}: P(T) = {E / (2 * T):.5f}")

# ---- 7. Two sinusoids --------------------------------------------------
print("\npower of 3 cos(2 pi 50 t) + 4 cos(2 pi 70 t + phi) over one second:")
for phi in (0, 90, 180):
    ph = math.radians(phi)
    P = trap(lambda t: (3 * math.cos(2 * math.pi * 50 * t)
                        + 4 * math.cos(2 * math.pi * 70 * t + ph)) ** 2, 0, 1, 200000)
    print(f"  different frequencies, phi = {phi:3d}: P = {P:.4f}   (9+16)/2 = 12.5")
for phi in (0, 90, 180):
    ph = math.radians(phi)
    P = trap(lambda t: (3 * math.cos(2 * math.pi * 50 * t)
                        + 4 * math.cos(2 * math.pi * 50 * t + ph)) ** 2, 0, 1, 200000)
    ph_mag = abs(3 + 4 * cmath.exp(1j * ph))
    print(f"  same frequency,       phi = {phi:3d}: P = {P:.4f}   |3 + 4 e^(j phi)|^2/2 = {ph_mag ** 2 / 2:.4f}")

# ---- 8. A pulse train: duty cycle --------------------------------------
A, tau, T0 = 2.0, 0.1e-3, 1e-3
P1 = trap(lambda t: A * A if 0 <= t < tau else 0.0, 0.0, T0, 100000) / T0
print(f"\nrectangular pulses A = 2, tau = 0.1 ms, T0 = 1 ms: P = {P1:.4f}  (A^2 tau/T0 = {A * A * tau / T0:.4f})")

# ---- 9. Energy per bit -------------------------------------------------
A, Rb = 1.0, 1000.0
Tb = 1 / Rb
Eb = A * A * Tb
print(f"\nNRZ bit, A = 1 V, Rb = 1 kbit/s: Eb = {Eb:.3e} V^2 s, P = Eb/Tb = {Eb / Tb:.3f} V^2")
R = 50.0
print(f"  across 50 ohm: power {A * A / R * 1e3:.1f} mW, energy per bit {A * A / R * Tb * 1e6:.1f} uJ")

# ---- 10. Decibels ------------------------------------------------------
print(f"\npower ratio 4.5 / 0.045 = {10 * math.log10(4.5 / 0.045):.1f} dB")
