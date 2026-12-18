"""Algebra and normalization tests independent of the interval decisions."""

from sympy import (
    Matrix,
    symbols,
    sin,
    cos,
    diff,
    integrate,
    simplify,
    expand,
    pi,
    legendre,
    binomial,
)

t, h, a, b, c, da, db, dc = symbols("t h a b c da db dc", real=True)
# Evaluate at longitude zero, using Cartesian coordinates for both derivatives.
p = Matrix([b * cos(t) + c * sin(t), a, c * cos(t) - b * sin(t)])
dt = diff(p, t) + p.jacobian((a, b, c)) * Matrix([da, db, dc])
dp = Matrix([-p[1], p[0], 0])
actual = dt.dot(dt) * sin(t) + dp.dot(dp) / sin(t)
local = (
    (da**2 + db**2 + dc**2 + 2 * c * c + 4 * c * db) * sin(t)
    + (a * a + b * b) / sin(t)
    + 4 * c * b * cos(t)
)
boundary = -2 * ((db * c + b * dc) * sin(t) + b * c * cos(t))
assert simplify(expand(actual - local - boundary)) == 0
print("Cartesian derivatives agree with (3), including the polar boundary term")
# A uniform vector along the axis has zero exchange.
density = local.subs({a: 0, da: 0, b: -sin(t), db: -cos(t), c: cos(t), dc: -sin(t)})
assert integrate(density, (t, 0, pi)) == 0
print("constant Cartesian field: integrated exchange zero")
# Endpoint dilation identity and derivative of the primitive in (7).
r, eps = symbols("r eps", positive=True)
k = 1 / (1 + (eps * r / 2) ** 2)
assert simplify((eps * r * k) ** 2 + (2 * k - 1) ** 2 - 1) == 0
assert simplify(diff(eps * r * k, r) - eps * k * (2 * k - 1)) == 0
assert simplify(diff((pi / 2 - t + sin(t) * cos(t)) / 2, t) + sin(t) ** 2) == 0
print("conformal radial factors and torque derivative agree")
# Integrate the Legendre polynomials directly against the arcsine moments.
x = symbols("x")
for n in range(65):
    poly = (x * legendre(n, x)).as_poly(x)
    v = sum(m * binomial(j, j // 2) / 2**j for (j,), m in poly.terms() if j % 2 == 0)
    idx = n // 2
    u = binomial(2 * idx, idx) / 4**idx
    assert v == (u * u * n / (n + 1) if n % 2 else 0)
print("zonal charge moments through n=64 agree")
n = symbols("n", positive=True)
assert (
    simplify(
        (1 / (2 * n + 3) + 1 / (2 * n - 1)) / (2 * n + 1)
        - 2 / ((2 * n - 1) * (2 * n + 3))
    )
    == 0
)
print("Coulomb test loss agrees")
