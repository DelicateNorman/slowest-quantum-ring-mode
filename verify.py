"""Integer certificate for spectral widths of five rational ring examples."""

import itertools
import json
from pathlib import Path

S = 10**14
D = S * S
CONFIG = [
    (63, [0, 1, 4, 7], 1285610),
    (127, [0, 1, 7, 15], 489980),
    (129, [0, 2, 8, 16], 191221),
    (181, [0, 2, 10, 22], 112285),
    (255, [0, 2, 14, 31], 173729),
]


def continuant(y, diag, derivative):
    """Gaussian integer value and optional derivative with respect to integer y."""
    a, b, c, d = 1, 0, 0, 0
    e, f, g, h = 0, 0, 0, 0
    for v in diag:
        if derivative:
            g, h, e, f = e, f, y * e - v * f - D * g + a, y * f + v * e - D * h + b
        c, d, a, b = a, b, y * a - v * b - D * c, y * b + v * a - D * d
    return a, b, e, f


def evaluate(n, x, t, y, derivative=False):
    imag = [t * 10**4] * n
    for i, r in zip(x, (1, 1, 16, 64)):
        imag[i] -= S // r
    a, b, c, d = continuant(y, imag, derivative)
    e, f, g, h = continuant(y, imag[1:-1], derivative)
    return a - D * e + 2 * S**n, b - D * f, c - D * g, d - D * h


def check(cond):
    if not cond:
        raise ValueError("invalid certificate")


def certify(row, target):
    n, x, t, w, samples = row
    check((n, x, t) == target)
    check(len(samples) == 2 * n)
    check(all(type(a) == int for a in [n, *x, t, w, *samples]))
    check(all(a < b for a, b in itertools.pairwise(samples)))
    for j, y in enumerate(samples):
        a, b, _, _ = evaluate(n, x, t, y)
        u, v = [(-1, -1), (1, -1), (1, 1), (-1, 1)][j % 4]
        check(a * u > 0 and b * v > 0)
    a, b, c, d = evaluate(n, x, t + 1, w, True)
    check(a * d - b * c < 0)


def run():
    data = json.loads(Path(__file__).with_name("certificates.json").read_text())
    check(len(data) == len(CONFIG))
    negatives = 0
    for row, target in zip(data, CONFIG):
        certify(row, target)
        n, x, t, w, ys = row
        print(f"N={n}, x={x}, {t} < 10^10 * width < {t + 1}")
        for copy in [
            [n, x, t + 1, w, ys],
            [n, x, t, w, ys[1:]],
            [n, x, t, 0, ys],
            [n, x, t, w, [-S * 1000, -S * 999] + ys[2:]],
        ]:
            try:
                certify(copy, target)
            except ValueError:
                negatives += 1
            else:
                raise ValueError("invalid alteration accepted")
    print(f"Exact sign samples: {sum(2 * r[0] for r in CONFIG)}")
    print(f"Altered records rejected: {negatives}")


if __name__ == "__main__":
    run()
