"""Numerical reconnaissance of the cyclic-monomial slice.

Quadruple ansatz: {I, B, U B, U^2 B} with U = diag(d) * P monomial unitary
and B = H/sqrt(6), H Hadamard.  Necessary and sufficient conditions:

    (i)   H is Hadamard (unimodular entries; H H^dag = 6 I),
    (ii)  M1 = B^dag U B   has all |entries|^2 = 1/6,
    (iii) M2 = B^dag U^2 B has all |entries|^2 = 1/6.

We parametrize H by 36 phases (unimodularity automatic), d by 6 phases, and
minimize the squared defect of (i)-(iii).  A global minimum of 0 would give a
four-MUB quadruple (then to be lifted to exact algebra).
"""

import numpy as np
from scipy.optimize import minimize

D = 6

PERM_REPS = {
    "1^6": [0, 1, 2, 3, 4, 5],
    "2.1^4": [1, 0, 2, 3, 4, 5],
    "2^2.1^2": [1, 0, 3, 2, 4, 5],
    "2^3": [1, 0, 3, 2, 5, 4],
    "3.1^3": [1, 2, 0, 3, 4, 5],
    "3.2.1": [1, 2, 0, 4, 3, 5],
    "3^2": [1, 2, 0, 4, 5, 3],
    "4.1^2": [1, 2, 3, 0, 4, 5],
    "4.2": [1, 2, 3, 0, 5, 4],
    "5.1": [1, 2, 3, 4, 0, 5],
    "6": [1, 2, 3, 4, 5, 0],
}


def build(params, perm):
    hphases = params[:36].reshape(6, 6)
    dphases = params[36:42]
    H = np.exp(1j * hphases)
    d = np.exp(1j * dphases)
    P = np.eye(6)[perm]  # row permutation matrix: (P x)_i = x_{perm[i]}
    U = np.diag(d) @ P
    return H, U


def loss(params, perm):
    H, U = build(params, perm)
    B = H / np.sqrt(6)
    G = B.conj().T @ B - np.eye(6)
    l1 = np.abs(G) ** 2
    M1 = B.conj().T @ U @ B
    M2 = B.conj().T @ U @ U @ B
    l2 = (np.abs(M1) ** 2 - 1.0 / 6) ** 2
    l3 = (np.abs(M2) ** 2 - 1.0 / 6) ** 2
    return float(l1.sum() + l2.sum() + l3.sum())


def run_starts(perm_name, n_starts=60, seed=0, maxiter=3000):
    perm = PERM_REPS[perm_name]
    rng = np.random.default_rng(seed)
    best = np.inf
    best_x = None
    for s in range(n_starts):
        x0 = rng.uniform(0, 2 * np.pi, size=42)
        res = minimize(loss, x0, args=(perm,), method="L-BFGS-B",
                       options={"maxiter": maxiter, "maxfun": 200000,
                                "ftol": 1e-18, "gtol": 1e-14})
        if res.fun < best:
            best = res.fun
            best_x = res.x
    return best, best_x


def polish(x, perm_name, rounds=6):
    """Extra polishing with Nelder-Mead/L-BFGS alternation."""
    perm = PERM_REPS[perm_name]
    for _ in range(rounds):
        res = minimize(loss, x, args=(perm,), method="L-BFGS-B",
                       options={"maxiter": 20000, "maxfun": 500000,
                                "ftol": 1e-20, "gtol": 1e-16})
        x = res.x
        res = minimize(loss, x, args=(perm,), method="Nelder-Mead",
                       options={"maxiter": 20000, "fatol": 1e-24,
                                "xatol": 1e-14})
        x = res.x
    return loss(x, perm), x
