"""Chapter 9 lab: time shifting, scaling and reversal.

Run:  python3 ch09_shift_scale_reverse.py
Standard library only.
"""
import math

def z(v):
    return 0.0 if abs(v) < 1e-12 else v

def trap(f, a, b, n=200000):
    h = (b - a) / n
    return h * (0.5 * f(a) + sum(f(a + i * h) for i in range(1, n)) + 0.5 * f(b))

tri = lambda t: max(0.0, 1.0 - abs(t))          # triangle on [-1, 1], peak 1 at 0

# ---- 1. Shifting the triangle ------------------------------------------
print("x(t) = tri(t).  Values of x(t - 2) and x(t + 1):")
print("  t          " + "".join(f"{t:8.1f}" for t in (-2, -1, 0, 1, 1.5, 2, 2.5, 3)))
print("  x(t - 2)   " + "".join(f"{tri(t - 2):8.2f}" for t in (-2, -1, 0, 1, 1.5, 2, 2.5, 3)))
print("  x(t + 1)   " + "".join(f"{tri(t + 1):8.2f}" for t in (-2, -1, 0, 1, 1.5, 2, 2.5, 3)))

# ---- 2. Scaling and reversal: where is the peak, how much energy? ------
E0 = trap(lambda t: tri(t) ** 2, -1, 1)
print(f"\nEnergy of tri(t): {E0:.5f}  (2/3 = {2 / 3:.5f})")
cases = (("x(t)", lambda t: tri(t), -3, 3),
         ("x(t - 2)", lambda t: tri(t - 2), -3, 5),
         ("x(-t)", lambda t: tri(-t), -3, 3),
         ("x(2t)", lambda t: tri(2 * t), -3, 3),
         ("x(t/2)", lambda t: tri(t / 2), -4, 4))
for name, f, a, b in cases:
    E = trap(lambda t: f(t) ** 2, a, b)
    print(f"  {name:9s} E = {E:.5f}   ratio to E(x) = {E / E0:.4f}")

# ---- 3. The combined operation x(2t - 3) -------------------------------
grid = [i / 100 for i in range(-200, 601)]
m1 = lambda t: tri(2 * t - 3)                  # direct substitution
m2 = lambda t: tri(2 * (t - 1.5))              # scale by 2 then delay by 3/2
m3 = lambda t: (lambda v: v(2 * t))(lambda s: tri(s - 3))   # delay by 3, then scale
d12 = max(abs(m1(t) - m2(t)) for t in grid)
d13 = max(abs(m1(t) - m3(t)) for t in grid)
print(f"\ny(t) = x(2t - 3):  largest difference between the three routes {d12:.1e}, {d13:.1e}")
nz = [t for t in grid if m1(t) > 0]
peak = max(grid, key=m1)
print(f"  non-zero for {min(nz):.2f} < t < {max(nz):.2f}, peak {m1(peak):.2f} at t = {peak:.2f}")
wrong = max(grid, key=lambda t: tri(2 * (t - 3)))
print(f"  wrong order x(2(t - 3)) has its peak at t = {wrong:.2f}")

# ---- 3b. Another combination: x(1 - 2t) ----------------------------
m4 = lambda t: tri(1 - 2 * t)
nz = [t for t in grid if m4(t) > 0]
peak = max(grid, key=m4)
print(f"\ny(t) = x(1 - 2t): non-zero on the grid for {min(nz):.2f} < t < {max(nz):.2f}, "
      f"peak {m4(peak):.2f} at t = {peak:.2f}; y(0.25) = {m4(0.25):.2f}, y(0.75) = {m4(0.75):.2f}")

# ---- 4. Discrete time -------------------------------------------------
x = {n: n + 1 for n in range(0, 8)}            # 1, 2, ..., 8 for n = 0..7
get = lambda s, n: s.get(n, 0)
show = lambda name, s, lo, hi: print(f"  {name:12s}" + " ".join(f"{get(s, n):3d}" for n in range(lo, hi + 1)))
print("\nx[n], n = -3 ... 9:")
print("  n           " + " ".join(f"{n:3d}" for n in range(-3, 10)))
show("x[n]", x, -3, 9)
show("x[n - 2]", {n + 2: v for n, v in x.items()}, -3, 9)
show("x[n + 3]", {n - 3: v for n, v in x.items()}, -3, 9)
show("x[-n]", {-n: v for n, v in x.items()}, -3, 9)
down = {n: get(x, 2 * n) for n in range(-3, 9) if get(x, 2 * n) != 0}
up = {2 * n: v for n, v in x.items()}
print("downsample y[n] = x[2n]  (n = 0..3):", [get(down, n) for n in range(0, 4)])
print("upsample   y[n] = x[n/2] (n = 0..15):", [get(up, n) for n in range(0, 16)])
back = {n: get(up, 2 * n) for n in range(0, 8)}
print("down(up(x)) = x ?", back == x)
dd = {2 * n: get(down, n) for n in range(0, 4)}
print("up(down(x)) =", [get(dd, n) for n in range(0, 8)], " (not x)")

# ---- 5. Periods under scaling -----------------------------------------
f0 = 3.0
T0 = 1 / f0
for a in (2, 0.5):
    Tn = T0 / a
    gap = max(abs(math.cos(2 * math.pi * f0 * a * (t + Tn)) - math.cos(2 * math.pi * f0 * a * t))
              for t in [i / 997 for i in range(3000)])
    print(f"cos(2 pi 3 (a t)) with a = {a}: period {Tn:.5f} = T0/a, gap {gap:.1e}")

# ---- 6. Communication numbers -----------------------------------------
c_air, v_fibre = 3.0e8, 2.0e8
d = 3000.0
print(f"\ndelay over 3 km: air {d / c_air * 1e6:.1f} us, fibre {d / v_fibre * 1e6:.1f} us")
Ts = 1e-6
print(f"at 1 Mbaud (Ts = 1 us) the fibre delay is {d / v_fibre / Ts:.1f} symbol intervals")
A, Tb = 2.0, 1e-3
for k in (1, 2):
    Tk = Tb / k
    print(f"pulse of width {Tk * 1e3:.1f} ms: rate {1 / Tk:.0f} bit/s, Eb = {A * A * Tk:.4f} V^2 s")
