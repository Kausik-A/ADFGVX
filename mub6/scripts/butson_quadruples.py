"""All-Butson MU-quadruple exclusion for BH(6,k), for the k values where the
Theorem-A norm obstruction does not apply (N6(k) nonempty).

For each k: exhaustively construct all dephased BH(6,k) (complete search),
reduce to equivalence classes, and for each class representative H decide
whether ANY quadruple {I, H/sqrt6, B2, B3} with B2, B3 Butson-type BH(6,k)
exists (complete search over mu_k vectors).  All tests are exact (integer
cyclotomic arithmetic).
"""

import sys, os, time, json
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from mub6 import butson


def run_k(k):
    t0 = time.time()
    print(f"=== k = {k} ===", flush=True)
    mats, V = butson.dephased_bh6(k, verbose=True)
    print(f"  dephased BH(6,{k}) matrices: {len(mats)} "
          f"(from {V.shape[0]} vanishing rows; {time.time()-t0:.1f}s)", flush=True)
    if not mats:
        return {"k": k, "n_rows": int(V.shape[0]), "n_dephased": 0,
                "n_classes": 0, "results": []}
    t1 = time.time()
    reps = butson.classes_of(mats, k)
    print(f"  equivalence classes: {len(reps)} ({time.time()-t1:.1f}s)", flush=True)
    results = []
    for idx, H in enumerate(reps):
        t2 = time.time()
        nU, nb, nq, ex = butson.quadruple_search_for(H, k)
        print(f"  class {idx}: |U|={nU} bases={nb} quadruples={nq} "
              f"({time.time()-t2:.1f}s)", flush=True)
        results.append({"class": idx, "n_unbiased_vectors": int(nU),
                        "n_bases": int(nb), "n_quadruples": int(nq)})
        if nq:
            print("  !!! QUADRUPLE FOUND -- dumping data", flush=True)
            np.save(f"quadruple_k{k}_class{idx}_H.npy", H)
            U, pair = ex
            np.save(f"quadruple_k{k}_class{idx}_U.npy", U)
            with open(f"quadruple_k{k}_class{idx}_pair.json", "w") as fh:
                json.dump({"basis2": list(map(int, pair[0])),
                           "basis3": list(map(int, pair[1]))}, fh)
    return {"k": k, "n_rows": int(V.shape[0]), "n_dephased": len(mats),
            "n_classes": len(reps), "results": results}


def main():
    ks = [int(x) for x in sys.argv[1:]] or [8, 12]
    out = []
    for k in ks:
        out.append(run_k(k))
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        f"butson_quadruples_{'_'.join(map(str, ks))}.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("done.", flush=True)


if __name__ == "__main__":
    main()
