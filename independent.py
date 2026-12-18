"""Numerical diagnostics only. No profile barriers, Legendre series or Bessel functions."""

from math import pi
import numpy as np
from scipy.integrate import solve_bvp
from scipy.special import roots_legendre


def nodes(n):
    x, w = roots_legendre(n)
    return (1 + x) / 2, w / 2


def real_space(n):
    # Integrate the two colatitudes and azimuthal difference.
    # Use midpoint m and half-difference t*m. phi=pi*u; split the (t,u)
    # square into triangles using their larger coordinate as radius.
    x, w = nodes(n)
    r = x[:, None]
    s = x[None, :]
    total = 0.0
    for t, u in [(r, s * r), (s * r, r)]:
        sin2 = np.sin(pi * u / 2) ** 2
        for m, wm in zip(pi * x / 2, w):
            a = np.sin(m * t) ** 2
            d = 2 * np.sqrt(a + (np.sin(m) ** 2 - a) * sin2)
            total += (
                2
                * pi
                * pi
                * wm
                * m
                * np.sum(
                    w[:, None] * w[None, :] * r * (np.cos(m) ** 2 - a) * np.exp(-d) / d
                )
            )
    return total


def profile(n, cut):
    # Solve in log radius, matching a linear rise at the left endpoint.
    def ode(t, y):
        f, df = y
        return np.array([df, (1 - np.exp(2 * t)) * np.sin(f) * np.cos(f)])

    grid = np.linspace(-cut, np.log(cut), 300)
    r = np.exp(grid)
    x0 = np.array([np.arctan(r), r / (1 + r * r)])
    sol = solve_bvp(
        ode,
        lambda left, right: np.array([left[0] - left[1], right[0] - pi / 2]),
        grid,
        x0,
        tol=1e-9,
        max_nodes=50000,
    )
    assert sol.success
    x, w = nodes(n)
    dt = np.diff(sol.x)
    t = sol.x[:-1, None] + x * dt[:, None]
    f, df = sol.sol(t)
    c = np.cos(f)
    a = np.sin(f)
    torque = np.sum(dt[:, None] * w * c * np.exp(t) * (df * c + a))
    mass = np.sum(dt[:, None] * w * c * c * np.exp(2 * t))
    return 8 * pi * torque, mass


if __name__ == "__main__":
    for n, cut in [(20, 10), (30, 16), (50, 24)]:
        A, mass = profile(n, cut)
        B = real_space(n)
        print(
            "order",
            n,
            "cut",
            cut,
            "virial",
            f"{mass:.12g}",
            "A",
            f"{A:.13g}",
            "B",
            f"{B:.13g}",
            "ratio",
            f"{A / (2 * B):.12g}",
        )
    assert abs(mass - 0.5) < 1e-8 and 30.383 < A < 30.483 and 4.35975 < B < 4.35977
    assert 3.484 < A / (2 * B) < 3.496
