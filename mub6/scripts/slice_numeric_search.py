"""Multi-start numerical search over the cyclic-monomial slice
{I, B, UB, U^2B}, for each permutation conjugacy class of the monomial U.

Reports the best defect found per class.  A defect of numerical zero
(< 1e-20) would indicate a four-MUB candidate to be lifted to exact algebra.
As a control, the same optimizer is run on the MUB-*triple* sub-problem
{I, B, UB} (drop M2), which is known to be solvable (loss -> 0 expected).
"""

import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from scipy.optimize import minimize

from mub6.numsearch import PERM_REPS, loss, run_starts, polish, build


def triple_control(perm_name, n_starts=20, seed=1):
    """Same ansatz but only require {I, B, UB} to be an MU triple."""
    perm = PERM_REPS[perm_name]

    def loss3(params):
        H, U = build(params, perm)
        B = H / np.sqrt(6)
        G = B.conj().T @ B - np.eye(6)
        M1 = B.conj().T @ U @ B
        return float((np.abs(G) ** 2).sum()
                     + ((np.abs(M1) ** 2 - 1 / 6) ** 2).sum())

    rng = np.random.default_rng(seed)
    best = np.inf
    for _ in range(n_starts):
        x0 = rng.uniform(0, 2 * np.pi, 42)
        res = minimize(loss3, x0, method="L-BFGS-B",
                       options={"maxiter": 3000, "maxfun": 200000,
                                "ftol": 1e-18, "gtol": 1e-14})
        best = min(best, res.fun)
    return best


def main():
    n_starts = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    out = {}
    for name in PERM_REPS:
        t0 = time.time()
        b3 = triple_control(name)
        best, x = run_starts(name, n_starts=n_starts, seed=hash(name) % 2**31)
        if best < 1e-8:
            best, x = polish(x, name)
        out[name] = {"triple_control": b3, "quad_best": best,
                     "time_s": time.time() - t0}
        print(f"{name:>8}: triple control best = {b3:.3e}   "
              f"QUAD best = {best:.6e}  ({time.time()-t0:.0f}s)", flush=True)
        if best < 1e-20:
            np.save(f"HIT_{name}.npy", x)
            print("  !!! numerical quadruple candidate found", flush=True)
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        "slice_numeric_search.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
