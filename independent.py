"""Full dense spectral checks and independent finite field determinant derivatives."""

import numpy as np
import scipy.linalg as la
from flint import nmod_mat
from verify import CONFIG, S, evaluate

p = 1000000009
root = next(
    r for r in [pow(i, (p - 1) // 4, p) for i in range(2, 100)] if r * r % p == p - 1
)


def require(test):
    if not test:
        raise RuntimeError("diagnostic check failed")


def audit(n, x, t):
    adjacency = np.eye(n, k=1)
    adjacency += adjacency.T
    adjacency[0, n - 1] = adjacency[n - 1, 0] = 1
    loss = np.zeros(n)
    loss[x] = [1, 1, 1 / 16, 1 / 64]
    H = adjacency - 1j * np.diag(loss)
    vals = la.eigvals(H)
    d = -vals.imag.max() * 1e10
    require(t < d < t + 1)
    print(f"Direct N={n} scaled width {d:.3f}")
    for y in (0, S // 3, -2 * S + 513):
        a, b, c, e = evaluate(n, x, t, y, True)
        C = nmod_mat(n, n, p)
        for j in range(n):
            C[j, j] = (y + root * (t * 10**4 - int(S * loss[j]))) % p
            C[j, (j - 1) % n] = S % p
            C[j, (j + 1) % n] = S % p
        det = int(C.det())
        require(det and det == (a + root * b) % p)
        inv = C.inv()
        require(det * sum(int(inv[j, j]) for j in range(n)) % p == (c + root * e) % p)


if __name__ == "__main__":
    for row in CONFIG:
        audit(*row)
    print("Full finite-field determinants and derivatives checked: 15")
