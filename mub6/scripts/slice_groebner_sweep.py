"""Rigorous char-0 Groebner sweep of the cyclic-monomial slice over all
permutations sigma in S6 (up to sigma ~ sigma^{-1}), for a given family
(semi-)point system.

Usage: slice_groebner_sweep.py <family> <pinspec> <char> <timeout_s> <tag> [--m1only]
  pinspec: e.g. "b6:y=zeta3", "none", "x6:abc=1,zeta6,zeta6c", "m6:x=zeta3"
"""

import sys, os, json, time
from itertools import permutations
from multiprocessing import Pool

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import sympy
from mub6.family_slice import family_slice_script, run_singular
from mub6.families import w, im

ZETA6 = 1 + w
PINS = {
    "none": None,
    "b6:y=zeta3": {"y": (w, -1 - w)},
    "b6:y=zeta12^5": {"y": (-im * (-1 - w), im * w)},  # zeta12^5 = -im*w^2, conj = im*w
    "m6:x=zeta3": {"x": (w, -1 - w)},
    "x6:abc=1,zeta6,zeta6c": {"a": (sympy.Integer(1), sympy.Integer(1)),
                              "b": (ZETA6, -w), "c": (-w, ZETA6)},
}


def canonical_sigma_set():
    """All sigma in S6 modulo sigma ~ sigma^{-1}."""
    seen = set()
    out = []
    for p in permutations(range(6)):
        inv = tuple(sorted(range(6), key=lambda i: p[i]))
        # inverse permutation: inv[p[i]] = i
        invp = [0] * 6
        for i, v in enumerate(p):
            invp[v] = i
        key = min(p, tuple(invp))
        if key not in seen:
            seen.add(key)
            out.append(list(p))
    return out


def work(args):
    fam, pin, sigma, char, timeout, m2 = args
    t0 = time.time()
    script = family_slice_script(fam, sigma, include_M2=m2, char=char, pin=pin)
    out = run_singular(script, timeout=timeout)
    head = out.splitlines()[0] if out else "EMPTY"
    return sigma, head, time.time() - t0


def main():
    fam = sys.argv[1]
    pinspec = sys.argv[2]
    char = int(sys.argv[3])
    timeout = int(sys.argv[4])
    tag = sys.argv[5]
    m2 = "--m1only" not in sys.argv
    pin = PINS[pinspec]
    sigmas = canonical_sigma_set()
    print(f"{fam} pin={pinspec} char={char}: {len(sigmas)} sigma classes "
          f"(sigma ~ sigma^-1)", flush=True)
    results = {}
    tasks = [(fam, pin, s, char, timeout, m2) for s in sigmas]
    t0 = time.time()
    with Pool(4) as pool:
        for i, (sigma, head, dt) in enumerate(pool.imap_unordered(work, tasks)):
            results["".join(map(str, sigma))] = head
            if head != "INFEASIBLE":
                print(f"  [{i}] sigma={sigma}: {head} ({dt:.0f}s)", flush=True)
            if (i + 1) % 50 == 0:
                n_inf = sum(1 for v in results.values() if v == "INFEASIBLE")
                print(f"  progress {i+1}/{len(tasks)}: {n_inf} INFEASIBLE "
                      f"({time.time()-t0:.0f}s)", flush=True)
    n_inf = sum(1 for v in results.values() if v == "INFEASIBLE")
    n_to = sum(1 for v in results.values() if v == "TIMEOUT")
    print(f"DONE: {n_inf}/{len(tasks)} INFEASIBLE, {n_to} TIMEOUT", flush=True)
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        f"groebner_sweep_{tag}.json")
    with open(path, "w") as fh:
        json.dump({"family": fam, "pin": pinspec, "char": char,
                   "m2": m2, "results": results}, fh, indent=1)


if __name__ == "__main__":
    main()
