"""Chapter 16 lab: convolution in discrete and continuous time.

Run:  python3 ch16_convolution.py
Standard library only.
"""
import math
import random

def conv(x, h):
    """Full convolution of two finite lists (both start at n = 0)."""
    y = [0.0] * (len(x) + len(h) - 1)
    for k, xk in enumerate(x):
        for m, hm in enumerate(h):
            y[k + m] += xk * hm
    return y

def r(v, nd=4):
    return [round(a, nd) + 0.0 for a in v]

# ---- 1. A small example, flip-and-slide --------------------------------
x, h = [1, 2, 3], [1, 1]
print("x =", x, " h =", h)
print("y[n] = sum_k x[k] h[n-k]; the products for each n:")
for n in range(len(x) + len(h) - 1):
    terms = [(k, x[k] * h[n - k]) for k in range(len(x)) if 0 <= n - k < len(h)]
    print(f"  n = {n}: " + " + ".join(f"x[{k}]h[{n - k}]={t}" for k, t in terms) + f" = {sum(t for _, t in terms)}")
print("conv:", conv(x, h), " length", len(conv(x, h)), "= 3 + 2 - 1")
print("sum x =", sum(x), " sum h =", sum(h), " sum y =", sum(conv(x, h)))
print("number of multiplications:", len(x) * len(h))

# ---- 2. The moving average again (Chapter 11) --------------------------
print("\nmoving average (3) of [2, -1, 3]:", r(conv([2, -1, 3], [1 / 3] * 3)))

# ---- 3. Polynomial multiplication --------------------------------------
print("(1 + 2z + 3z^2)(1 + z) has coefficients", conv([1, 2, 3], [1, 1]))

# ---- 4. Properties on random lists -------------------------------------
random.seed(16)
a = [random.uniform(-2, 2) for _ in range(6)]
b = [random.uniform(-2, 2) for _ in range(4)]
c = [random.uniform(-2, 2) for _ in range(5)]
mx = lambda u, v: max(abs(p - q) for p, q in zip(u, v))
print("\nlargest differences on random lists (lengths 6, 4, 5):")
print(f"  commutative  x*h vs h*x          {mx(conv(a, b), conv(b, a)):.1e}")
print(f"  associative  (x*h)*g vs x*(h*g)  {mx(conv(conv(a, b), c), conv(a, conv(b, c))):.1e}")
bc = [p + q for p, q in zip(b, c[:4])]
print(f"  distributive x*(h+g) vs x*h+x*g  {mx(conv(a, bc), [p + q for p, q in zip(conv(a, b), conv(a, c[:4]))]):.1e}")
print("  identity     x*delta =", r(conv(a, [1.0])) == r(a))
print("  shift        x*delta[n-2]:", r(conv([1, 2, 3], [0, 0, 1])))

# ---- 5. Cascade of two systems = one convolution -----------------------
h1, h2 = [1 / 3] * 3, [1, -1]
xx = [random.uniform(-2, 2) for _ in range(8)]
two_steps = conv(conv(xx, h1), h2)
one_step = conv(xx, conv(h1, h2))
print("\nmoving average then difference: h = h1 * h2 =", r(conv(h1, h2)))
print(f"  two steps vs one combined step, largest difference {mx(two_steps, one_step):.1e}")

# ---- 6. Bits through an echo channel and a truncated inverse -----------
bits = [1, -1, 1, 1]
ch = [1, 0.5]
rx = conv(bits, ch)
print("\nbits", bits, "through h = [1, 0.5]:", rx)
eq = [(-0.5) ** n for n in range(6)]
print("equaliser e[n] = (-0.5)^n, n = 0..5:", eq)
print("h * e =", r(conv(ch, eq), 6))
print("received * e, first four values:", r(conv(rx, eq)[:4]))

# ---- 7. Continuous time, by a Riemann sum ------------------------------
dt = 1e-3
def cconv(f, g, t, lo=-1.0, hi=6.0):
    n = int((hi - lo) / dt)
    return sum(f(lo + i * dt) * g(t - (lo + i * dt)) for i in range(n)) * dt
rect = lambda t: 1.0 if 0 <= t < 1 else 0.0
print("\nrect(0..1) * rect(0..1):  t = 0.5, 1, 1.5, 2.5")
print("  Riemann sum:", [round(cconv(rect, rect, t), 3) for t in (0.5, 1.0, 1.5, 2.5)])
print("  triangle   :", [0.5, 1.0, 0.5, 0.0])
tau = 0.5
h_rc = lambda t: math.exp(-t / tau) / tau if t >= 0 else 0.0
u = lambda t: 1.0 if t >= 0 else 0.0
print("u * h (RC, tau = 0.5) at t = 0.25, 0.5, 1, 2:", [round(cconv(u, h_rc, t, -1, 3), 4) for t in (0.25, 0.5, 1.0, 2.0)])
print("  1 - exp(-t/tau)                           :", [round(1 - math.exp(-t / tau), 4) for t in (0.25, 0.5, 1.0, 2.0)])
print("u * u at t = 1, 2:", [round(cconv(u, u, t, -1, 3), 3) for t in (1.0, 2.0)], "(ramp t u(t))")
tri = lambda t: cconv(rect, rect, t, -1, 3)
print("area of rect*rect:", round(sum(tri(i * 0.01) for i in range(-50, 300)) * 0.01, 3), " = (area rect)^2 = 1")
