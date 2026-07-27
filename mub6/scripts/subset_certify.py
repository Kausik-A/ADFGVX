"""Shrink-then-certify: find a small subset of the quad-system generators
that is already infeasible (using char-p Groebner as a fast oracle), then
certify that subset at char 0.  Since a subset of an ideal's generators
generating the unit ideal implies the full system is infeasible, this yields
a rigorous char-0 proof at much lower cost.

Usage: subset_certify.py <family> <pinspec> <sigma-as-6-digits> <tag>
"""

import sys, os, time, random
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import sympy
from mub6.family_slice import family_slice_script, run_singular
from mub6.families import w, im

ZETA6 = 1 + w
PINS = {
    "none": None,
    "b6:y=zeta3": {"y": (w, -1 - w)},
    "m6:x=zeta3": {"x": (w, -1 - w)},
    "x6:abc=1,zeta6,zeta6c": {"a": (sympy.Integer(1), sympy.Integer(1)),
                              "b": (ZETA6, -w), "c": (-w, ZETA6)},
}


def split_script(script):
    """Split generated script into (header lines, generator lines, footer)."""
    lines = script.splitlines()
    head, gens, foot = [], [], []
    for ln in lines:
        if ln.startswith("I = I,"):
            gens.append(ln)
        elif ln.startswith("ring") or ln.startswith("ideal I;"):
            head.append(ln)
        else:
            foot.append(ln)
    return head, gens, foot


def assemble(head, gens, foot, char):
    h = list(head)
    h[0] = h[0].replace("ring R = 0,", f"ring R = {char},").replace(
        "ring R = 32003,", f"ring R = {char},")
    return "\n".join(h + gens + foot)


def is_infeasible(head, gens, foot, char, timeout):
    out = run_singular(assemble(head, gens, foot, char), timeout=timeout)
    return out.splitlines()[0] if out else "EMPTY"


def main():
    fam = sys.argv[1]
    pinspec = sys.argv[2]
    sigma = [int(c) for c in sys.argv[3]]
    tag = sys.argv[4]
    pin = PINS[pinspec]
    script0 = family_slice_script(fam, sigma, include_M2=True, char=0, pin=pin)
    head, gens, foot = split_script(script0)
    # structural generators (relations, unimodularity, hadamard) come first;
    # keep them always; shrink only the 72 flatness generators (last 72).
    n_flat = 72
    base = gens[:-n_flat]
    flat = gens[-n_flat:]
    rng = random.Random(0)
    keep = list(range(n_flat))
    t0 = time.time()
    # confirm full system infeasible at char p
    st = is_infeasible(head, base + [flat[i] for i in keep], foot, 32003, 900)
    print(f"full char-p: {st} ({time.time()-t0:.0f}s)", flush=True)
    if st != "INFEASIBLE":
        print("full system not char-p infeasible; aborting")
        return
    # greedy random removal in chunks
    chunk = 16
    while chunk >= 1:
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
                st = is_infeasible(head, base + [flat[i] for i in cand],
                                   foot, 32003, 300)
                if st == "INFEASIBLE":
                    keep = cand
                    improved = True
                    print(f"  shrunk to {len(keep)} flatness gens "
                          f"({time.time()-t0:.0f}s)", flush=True)
                    break
        chunk //= 2
    print(f"final subset: {len(keep)} flatness generators: {sorted(keep)}",
          flush=True)
    # certify at char 0
    t1 = time.time()
    st0 = is_infeasible(head, base + [flat[i] for i in keep], foot, 0, 14400)
    print(f"char-0 on subset: {st0} ({time.time()-t1:.0f}s)", flush=True)
    outp = os.path.join(os.path.dirname(__file__), "..", "results",
                        f"subset_certify_{tag}.txt")
    with open(outp, "w") as fh:
        fh.write(f"family={fam} pin={pinspec} sigma={sigma}\n"
                 f"subset={sorted(keep)}\nchar0={st0}\n")


if __name__ == "__main__":
    main()
