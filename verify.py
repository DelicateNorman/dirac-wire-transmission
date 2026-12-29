"""Ball arithmetic verification for the Dirac example."""

import json
from pathlib import Path

from flint import arb, ctx

ctx.prec = 224
scale = 10**25


def require(ok):
    if not ok:
        raise ValueError("uncertified integer bound")


def interval(x, v):
    require(type(v) is int and v < scale * x < v + 1)


def constants():
    n = 40
    one = arb(1)
    H = one
    deriv = arb(0)
    mass = one
    for k in range(1, n + 1):
        term = 2 * (-1) ** k * arb(-k * k / 2).exp()
        H += term
        deriv -= k * k * term
        mass += 2 / arb(2 * k).cosh() ** 2
    # Alternating tails decrease here. For the mass sum use sech² x <= 4 exp(-2x).
    tail = 2 * arb(-((n + 1) ** 2) / 2).exp()
    H += arb(0, tail)
    deriv += arb(0, (n + 1) ** 2 * tail)
    mass += arb(0, 8 * arb(-4 * (n + 1)).exp() / (1 - arb(-4).exp()))
    factor = (2 / arb.pi()).sqrt() * mass
    return factor * H, 2 * factor * deriv


def transmission(m):
    E = arb(-2 * m).exp()
    k = (1 - E**2).sqrt()
    c = k.cosh()
    s = k.sinh() / k
    hi, lo, v = c + s, c - s, E * s
    n = 4 * m * m
    count = 0
    total = arb(0)

    def visit(j, a, b, d, e):
        nonlocal count, total
        if j == n:
            require((a * e - b * d - 1).contains(0))
            total += 4 / (2 + a * a + b * b + d * d + e * e)
            count += 1
            return
        for x, y in [(hi, lo), (lo, hi)]:
            visit(j + 1, x * a - v * d, x * b - v * e, v * a + y * d, v * b + y * e)

    visit(0, arb(1), arb(0), arb(0), arb(1))
    require(count == 2**n)
    return total / count


def main():
    raw = json.loads(Path(__file__).with_name("bounds.json").read_text())
    C, wall = constants()
    checks = {"C": C, "wall": wall, "T4": transmission(1), "T16": transmission(2)}
    require(raw.keys() == checks.keys())
    bad = 0
    for key, x in checks.items():
        v = raw[key]
        interval(x, v)
        print(key, "in", (v, v + 1), "/", scale)
        for wrong in [v - 1, v + 1, float(v)]:
            try:
                interval(x, wrong)
            except ValueError:
                bad += 1
            else:
                raise RuntimeError("invalid input accepted")
    print("rejected", bad)


if __name__ == "__main__":
    main()
