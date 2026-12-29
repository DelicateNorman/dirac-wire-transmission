"""Independent finite tests for a random mass Dirac wire."""

import json
from itertools import pairwise, product
from math import comb
from pathlib import Path

from mpmath import mp

mp.dps = 54


def require(test):
    if not test:
        raise ArithmeticError("test failed")


def in_record(x, lower):
    require(lower < 10**25 * x < lower + 1)


def scatter(m):
    # In the circular basis integrate by the matrix exponential
    # and compose all half-samples pairwise via the complex amplitude.
    E = mp.exp(-2 * m)
    steps = [mp.expm(mp.matrix([[mp.j * E, z], [z, -mp.j * E]])) for z in [-1, 1]]
    matrices = [mp.eye(2)]
    for _ in range(2 * m * m):
        matrices = [step * A for step in steps for A in matrices]

    def power(A, B):
        alpha = A[0, 0] * B[0, 0] + A[0, 1] * B[1, 0]
        return 1 / (mp.re(alpha) ** 2 + mp.im(alpha) ** 2)

    return mp.fsum(power(A, B) for A in matrices for B in matrices) / len(matrices) ** 2


def constants():
    # Poisson summation for the alternating Gaussian.
    def H(x):
        return (
            2
            * mp.sqrt(2 * mp.pi)
            / x
            * mp.fsum(
                mp.exp(-(mp.pi**2) * k * k / (2 * x * x)) for k in range(1, 19, 2)
            )
        )

    mass = 1 + 2 * mp.fsum(mp.sech(2 * j) ** 2 for j in range(1, 48))
    return mp.sqrt(2 / mp.pi) * mass * H(1), 2 * mp.sqrt(2 / mp.pi) * mass * mp.diff(
        H, 1
    )


def paths():
    tested = 0
    for n in range(1, 9):
        # The cost is twice the reflection radius. Time-stationary controls
        # on each unit cell suffice since the drive is linear there.
        controls = list(product([-1, 1], repeat=n))
        data = [(z, sum(a != b for a, b in pairwise(z))) for z in controls]
        for signs in controls:
            values = [(sum(x * y for x, y in zip(signs, z)), k) for z, k in data]
            for radius in [1, 2, 3]:
                optimum = max(v - 2 * radius * k for v, k in values)
                level = push = 0
                for x in signs:
                    proposed = level + x
                    level = max(-radius, min(radius, proposed))
                    push += abs(proposed - level)
                require(optimum == abs(level) + push)
                tested += 1
    print("switch/reflection tests", tested)


def bridges():
    cases = 0
    for N in [4, 9, 16, 25, 64, 121, 256, 1024, 4096]:
        # Exact integer propagation in the absorbing interval.
        for K in {2, 3, 5, int(N**0.5 / 2), int(N**0.5 / 2) + 1}:
            row = {0: 1}
            for _ in range(N):
                row = {
                    j: row.get(j - 1, 0) + row.get(j + 1, 0) for j in range(-K + 1, K)
                }
            # The unrestricted walk row, then a signed sum over images.
            values = [1]
            for k in range(1, N + 1):
                values.append(values[-1] * (N + 1 - k) // k)
            require(values[N // 2] == comb(N, N // 2))
            images = {j: 0 for j in row}
            for k, v in enumerate(values):
                off = 2 * k - N
                r = (off + K) // (2 * K)
                j = off - 2 * K * r
                if j in images:
                    images[j] += v * (-1 if r % 2 else 1)
            require(images == row)
            cases += len(row)
    print("bridge endpoint tests", cases)


if __name__ == "__main__":
    record = json.loads(Path(__file__).with_name("bounds.json").read_text())
    C, wall = constants()
    in_record(C, record["C"])
    in_record(wall, record["wall"])
    print("dual Gaussian", mp.nstr(C, 20), mp.nstr(wall, 20))
    for m in [1, 2]:
        total = scatter(m)
        n = 4 * m * m
        in_record(total, record["T" + str(n)])
        print("complex amplitudes N", n, "samples", 2**n, mp.nstr(total, 20))
    paths()
    bridges()
