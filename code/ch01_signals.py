"""Chapter 1 lab: a signal is a function; signals as lists, vectors, sums.

Run:  python3 ch01_signals.py
Standard library only.
"""
import math

# ---- 1. A signal is a rule: time in, value out -------------------------
def z(v):
    return 0.0 if abs(v) < 1e-12 else v      # print -0.0000 as 0.0000

def x(t):
    return z(3.0 * math.cos(2 * math.pi * 5.0 * t))

print("x(t) = 3 cos(2 pi 5 t):")
for t in (0.0, 0.025, 0.05, 0.1, 0.15, 0.2):
    print(f"  t = {t:5.3f} s -> x = {x(t):7.4f} V")

# ---- 2. A short sampled signal is a vector -----------------------------
s1 = [1, -1, 1, 1]            # template for the bits 1 0 1 1 (as +1/-1)
s2 = [1, -1, -1, 1]           # template for the bits 1 0 0 1
r = [0.9, -1.2, 0.7, 1.1]     # what arrived (noisy)

def dot(a, b):
    return sum(p * q for p, q in zip(a, b))

def norm(a):
    return math.sqrt(dot(a, a))

def dist(a, b):
    return norm([p - q for p, q in zip(a, b)])

print("\nr =", r)
for name, s in (("s1", s1), ("s2", s2)):
    print(f"  <r,{name}> = {dot(r, s):.4f}   |{name}| = {norm(s):.4f}"
          f"   distance(r,{name}) = {dist(r, s):.4f}")
print(f"  |r|^2 = sum of squares = {dot(r, r):.4f}   |r| = {norm(r):.5f}")
c = dot(r, s1) / (norm(r) * norm(s1))
print(f"  cos(angle between r and s1) = {c:.5f}   (never above 1)")
print(f"  Cauchy-Schwarz: |<r,s1>| = {abs(dot(r, s1)):.4f} <= "
      f"|r||s1| = {norm(r) * norm(s1):.5f}")
best = min((("s1", s1), ("s2", s2)), key=lambda p: dist(r, p[1]))
print(f"  nearest template: {best[0]}")

# ---- 3. Adding signals -------------------------------------------------
def y(t):
    return 2 * math.cos(2 * math.pi * 1 * t) + math.cos(2 * math.pi * 3 * t)

print("\ny(t) = 2 cos(2 pi t) + cos(6 pi t):")
for t in (0.0, 0.125, 0.25, 0.5):
    a = z(2 * math.cos(2 * math.pi * t))
    b = z(math.cos(6 * math.pi * t))
    print(f"  t = {t:5.3f}: {a:7.4f} + {b:7.4f} = {z(y(t)):7.4f}")

# ---- 4. Bits to a waveform ---------------------------------------------
bits = [1, 0, 1, 1]
spb = 4                        # samples per bit
wave = [(1 if b else -1) for b in bits for _ in range(spb)]
print("\nbits", bits, "->", len(wave), "samples:", wave)

# ---- 5. Scaling a signal changes its energy by the square --------------
g = 2.0
ratio = g ** 2
print(f"\ndoubling the amplitude multiplies energy by {ratio:.0f}, "
      f"i.e. {10 * math.log10(ratio):.4f} dB")
