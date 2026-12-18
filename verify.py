"""Enclose the axial threshold; see Sections 8-9 for analytic justifications."""

import json
import sys
from pathlib import Path

from flint import arb, ctx

ctx.prec = 160
pi = arb.pi()


def require(ok, why):
    if not ok:
        raise ValueError(why)


class Curve:
    def __init__(self, d, e, f, g):
        self.d, self.e, self.f, self.g = [arb(x) / 1000 for x in [d, e, f, g]]
        require(self.d > 0 and self.e > self.g > 0 and self.f < 0, "parameters")
        # (1+e*r^2)^.5/(1+g*r^2) <= sqrt(e/g)
        require(self.d + self.f * (self.e / self.g).sqrt() > 0, "slope")

    def z(self, r):
        E = self.e.sqrt()
        G = self.g.sqrt()
        return r + self.d / E * (r * E).asinh() + self.f / G * (r * G).atan()

    def ph(self, r):
        u = (1 + self.e * r * r).sqrt()
        v = 1 + self.g * r * r
        return (
            1 + self.d / u + self.f / v,
            self.d * self.e / u** 3 + 2 * self.f * self.g / v** 2,
        )

    def origin(self):
        # Bound R/r up to r=1/64 including the one-sided limit.
        r = arb(1, 1) / 128
        p, h = self.ph(r)
        # z(r)/r is an average of p; use the same interval.
        return (
            (p * p - 1) * (p + arb(0, 1) * r * r * p**3 / 3)
            + h
            + h / 3
            - p**3 / 3
            + arb(0, 1) * 2 * r * r * p**5 / 15
        )

    def inner(self, r):
        # Evaluate tanh z - r*z' at center and enclose increments by its derivative.
        mid = r.mid()
        dif = self.z(mid).tanh() - mid * self.ph(mid)[0]
        p, h = self.ph(r)
        t = self.z(r).tanh()
        dif += (r - mid) * (r * r * h - t * t * p)
        return (p * p - 1) * t / r + h + dif / (r**3)

    def outer(self, x, at_zero):
        # x=1/r: r*R, including infinity.
        u = (x * x + self.e).sqrt()
        v = x * x + self.g
        w = self.d / u + self.f * x / v
        hh = self.d * self.e * x / u**3 + 2 * self.f * self.g * x * x / v**2
        if at_zero:
            t = 1 - arb(1, 1) * (-2 / x.upper()).exp()
        else:
            t = self.z(1 / x).tanh()
        return (2 * w + x * w * w + x) * t + hh - 1 - x * w

    def residual(self, sign):
        require(sign * self.origin() > 0, "origin")
        stack = [(1, 64, 64, False), (0, 1, 1, True)]
        count = 1
        while stack:
            require(count < 100000, "interval budget")
            a, b, D, inv = stack.pop()
            r = arb(a + b, b - a) / (2 * D)
            val = sign * (self.outer(r, a == 0) if inv else self.inner(r))
            if val > 0:
                count += 1
                continue
            require(D < 2**42 and not val < 0, "residual")
            stack.extend([(2 * a, a + b, 2 * D, inv), (a + b, 2 * b, 2 * D, inv)])
        return count

    def torque(self):
        D = 4096
        s = arb(0)
        for j in range(1, 16 * D + 1):
            z = self.z(arb(j) / D)
            s += (-z).exp().atan() + z.tanh() / (2 * z.cosh())
        lower = s / D
        upper = lower + pi / (4 * D) + 2 * arb(-16).exp()
        return 8 * pi * lower, 8 * pi * upper


def charge():
    c = arb(1)
    total = arb(0)
    K = 512
    for k in range(K):
        n = 2 * k + 1
        order = arb(n) + arb(1) / 2
        c_n = pi * c * c * n / (n + 1)
        total += c_n**2 * (2 * n + 1) * arb(1).bessel_i(order) * arb(1).bessel_k(order)
        c = c * n / (n + 1)
    factor = 1 - arb(2) / ((4 * K + 1) * (4 * K + 5))
    return pi / 2 * (total + factor / (K + 1)), pi / 2 * (total + arb(1) / (K - 1))


def validate(data):
    require(type(data) is dict and set(data) == {"sub", "super", "e", "f", "g"}, "keys")
    require(all(type(x) is int and abs(x) <= 1000 for x in data.values()), "encoding")
    require(data["sub"] < data["super"], "order")
    args = [data[k] for k in ("e", "f", "g")]
    lo = Curve(data["sub"], *args)
    hi = Curve(data["super"], *args)
    counts = (lo.residual(-1), hi.residual(1))
    return counts, lo, hi


def negative(data):
    edits = [
        {"sub": True},
        {"extra": 0},
        {"e": 0},
        {"f": 0},
        {"sub": 238, "super": 234},
        {"super": 237},
        {"sub": 235},
        {"sub": 232, "super": 235},
        {"e": 300},
        {"g": 50},
    ]
    for edit in edits:
        try:
            validate({**data, **edit})
        except ValueError:
            continue
        raise AssertionError(edit)
    print("rejected", len(edits), "modified certificates")


if __name__ == "__main__":
    data = json.loads(
        Path(sys.argv[1] if len(sys.argv) > 1 else "barriers.json").read_text()
    )
    counts, lo, hi = validate(data)
    print("intervals", counts)
    a0, a1 = hi.torque()[0], lo.torque()[1]
    b0, b1 = charge()
    t0, t1 = a0 / (2 * b1), a1 / (2 * b0)
    for name, x, y, u, v in [
        ("A", a0, a1, "30.383", "30.483"),
        ("B", b0, b1, "4.35975", "4.35977"),
        ("threshold", t0, t1, "3.484", "3.496"),
    ]:
        require(arb(u) < x < y < arb(v), name)
        print(name, x.str(14), y.str(14))
    if len(sys.argv) == 1:
        negative(data)
