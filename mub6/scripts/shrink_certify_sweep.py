"""Per-sigma shrink-then-certify sweep: for each sigma class (sigma ~
sigma^{-1}), greedily shrink the 72 flatness generators using the char-p
Groebner oracle, then certify the shrunken system at char 0.

A char-0 'INFEASIBLE' on a generator subset rigorously implies infeasibility
of the full system (more generators can only enlarge the ideal).

Usage: shrink_certify_sweep.py <family> <pinspec> <tag> [char0_timeout]
"""

import sys, os, json, time, random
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
    "b6:y=zeta12^5": {"y": (-im * (-1 - w), im * w)},
    "m6:x=zeta3": {"x": (w, -1 - w)},
    "x6:abc=1,zeta6,zeta6c": {"a": (sympy.Integer(1), sympy.Integer(1)),
                              "b": (ZETA6, -w), "c": (-w, ZETA6)},
    "dita:z1=zeta5": {"z1": (sympy.Symbol("z5"), None)},  # placeholder
}


def canonical_sigma_set():
    seen = set()
    out = []
    for p in permutations(range(6)):
        invp = [0] * 6
        for i, v in enumerate(p):
            invp[v] = i
        key = min(p, tuple(invp))
        if key not in seen:
            seen.add(key)
            out.append(list(p))
    return out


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
    script = "\n".join([head[0].replace("ring R = 0,", f"ring R = {char},")
                        .replace("ring R = 32003,", f"ring R = {char},")]
                       + head[1:] + gens + foot)
    out = run_singular(script, timeout=timeout)
    return out.splitlines()[0] if out else "EMPTY"


def work(args):
    fam, pin, sigma, char0_timeout = args
    t0 = time.time()
    script = family_slice_script(fam, sigma, include_M2=True, char=0, pin=pin)
    head, gens, foot = split_gens(script)
    n_flat = 72
    base, flat = gens[:-n_flat], gens[-n_flat:]
    st = status(head, base + flat, foot, 32003, 600)
    if st != "INFEASIBLE":
        return sigma, f"CHARP-{st}", time.time() - t0
    rng = random.Random(1234 + sum(sigma[i] * 6**i for i in range(6)))
    keep = list(range(n_flat))
    for chunk in (24, 12, 6, 3, 1):
        improved = True
        while improved and len(keep) > 1:
            improved = False
            order = keep[:]
            rng.shuffle(order)
            for start in range(0, len(order), chunk):
                drop = set(order[start:start + chunk])
                cand = [i for i in keep if i not in drop]
                if not cand:
                    continue
                if status(head, base + [flat[i] for i in cand], foot,
                          32003, 120) == "INFEASIBLE":
                    keep = cand
                    improved = True
                    break
    st0 = status(head, base + [flat[i] for i in keep], foot, 0, char0_timeout)
    return sigma, f"CHAR0-{st0}(sub{len(keep)})", time.time() - t0


def main():
    fam, pinspec, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    char0_timeout = int(sys.argv[4]) if len(sys.argv) > 4 else 3600
    pin = PINS[pinspec]
    sigmas = canonical_sigma_set()
    print(f"{fam} pin={pinspec}: shrink+certify over {len(sigmas)} sigma",
          flush=True)
    results = {}
    tasks = [(fam, pin, s, char0_timeout) for s in sigmas]
    t0 = time.time()
    ok = 0
    with Pool(4) as pool:
        for i, (sigma, st, dt) in enumerate(pool.imap_unordered(work, tasks)):
            results["".join(map(str, sigma))] = st
            if st.startswith("CHAR0-INFEASIBLE"):
                ok += 1
            else:
                print(f"  [{i}] sigma={sigma}: {st} ({dt:.0f}s)", flush=True)
            if (i + 1) % 25 == 0:
                print(f"  progress {i+1}/{len(tasks)}: {ok} certified "
                      f"({time.time()-t0:.0f}s)", flush=True)
    print(f"DONE: {ok}/{len(tasks)} certified INFEASIBLE at char 0", flush=True)
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        f"shrink_certify_{tag}.json")
    with open(path, "w") as fh:
        json.dump({"family": fam, "pin": pinspec, "results": results},
                  fh, indent=1)


if __name__ == "__main__":
    main()
