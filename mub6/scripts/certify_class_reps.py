"""Char-0 shrink-then-certify for the 11 permutation conjugacy-class
representatives, for a given family semi-point.  Runs 2 workers to limit
memory/CPU contention.

Usage: certify_class_reps.py <family> <pinspec> <tag> [char0_timeout_s]
"""

import sys, os, json, time, random
from multiprocessing import Pool

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import sympy
from mub6.family_slice import family_slice_script, run_singular
from mub6.families import w, im
from mub6.numsearch import PERM_REPS

ZETA6 = 1 + w
PINS = {
    "none": None,
    "b6:y=zeta3": {"y": (w, -1 - w)},
    "m6:x=zeta3": {"x": (w, -1 - w)},
    "x6:abc=1,zeta6,zeta6c": {"a": (sympy.Integer(1), sympy.Integer(1)),
                              "b": (ZETA6, -w), "c": (-w, ZETA6)},
}


def split_gens(script):
    head, gens, foot = [], [], []
    for ln in script.splitlines():
        if ln.startswith("I = I,"):
            gens.append(ln)
        elif ln.startswith("ring") or ln.startswith("ideal I;"):
            head.append(ln)
        else:
            foot.append(ln)
    return head, gens, foot


def status(head, gens, foot, char, timeout):
    script = "\n".join([head[0].replace("ring R = 0,", f"ring R = {char},")]
                       + head[1:] + gens + foot)
    out = run_singular(script, timeout=timeout)
    return out.splitlines()[0] if out else "EMPTY"


def work(args):
    fam, pin, name, sigma, char0_timeout = args
    t0 = time.time()
    script = family_slice_script(fam, sigma, include_M2=True, char=0, pin=pin)
    head, gens, foot = split_gens(script)
    n_flat = 72
    base, flat = gens[:-n_flat], gens[-n_flat:]
    if status(head, base + flat, foot, 32003, 900) != "INFEASIBLE":
        return name, "CHARP-NOT-INFEASIBLE", time.time() - t0
    # quick plain char-0 attempt first
    st0 = status(head, base + flat, foot, 0, 600)
    if st0 == "INFEASIBLE":
        return name, "CHAR0-INFEASIBLE(full)", time.time() - t0
    # shrink with char-p oracle (coarse chunks only), then certify
    rng = random.Random(99)
    keep = list(range(n_flat))
    for chunk in (24, 12, 6):
        improved = True
        while improved and len(keep) > chunk:
            improved = False
            order = keep[:]
            rng.shuffle(order)
            for start in range(0, len(order), chunk):
                drop = set(order[start:start + chunk])
                cand = [i for i in keep if i not in drop]
                if not cand:
                    continue
                if status(head, base + [flat[i] for i in cand], foot,
                          32003, 300) == "INFEASIBLE":
                    keep = cand
                    improved = True
                    break
    st0 = status(head, base + [flat[i] for i in keep], foot, 0, char0_timeout)
    return name, f"CHAR0-{st0}(sub{len(keep)})", time.time() - t0


def main():
    fam, pinspec, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    char0_timeout = int(sys.argv[4]) if len(sys.argv) > 4 else 7200
    pin = PINS[pinspec]
    tasks = [(fam, pin, name, sigma, char0_timeout)
             for name, sigma in PERM_REPS.items()]
    results = {}
    with Pool(2) as pool:
        for name, st, dt in pool.imap_unordered(work, tasks):
            results[name] = st
            print(f"  {name}: {st} ({dt:.0f}s)", flush=True)
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        f"certify_reps_{tag}.json")
    with open(path, "w") as fh:
        json.dump({"family": fam, "pin": pinspec, "results": results},
                  fh, indent=1)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
