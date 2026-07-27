"""Generate Singular scripts for the cyclic-monomial-slice systems at the
family level, and a runner."""

import os
import subprocess
import tempfile

import sympy

from .families import FAMILIES, CONST_RELS, conj_expr, w, im


def _sing(expr):
    s = str(sympy.expand(expr))
    return s.replace("**", "^")


def family_slice_script(family: str, sigma, include_M2=True, char=0,
                        command="groebner", pin=None):
    """pin: optional dict {symbol_name: (expr, conj_expr)} substituting some
    unimodular family symbols by exact cyclotomic constants (as sympy
    expressions in w, im).  This gives 'semi-point' systems."""
    B, conj_map, consts = FAMILIES[family]()
    if pin:
        subs = {}
        pinned = set()
        for name, (val, valc) in pin.items():
            x = sympy.Symbol(name)
            xc = sympy.Symbol(name + "C")
            subs[x] = val
            subs[xc] = valc
            pinned.add(name)
        B = B.applyfunc(lambda e: e.xreplace(subs))
        conj_map = {x: xc for x, xc in conj_map.items()
                    if str(x).rstrip("C") not in pinned}
        # ensure needed constants present
        need = set()
        for v, vc in pin.values():
            need |= (v.free_symbols | vc.free_symbols)
        for c in (w, im):
            if c in need and c not in consts:
                consts = consts + [c]
    # unimodular symbol pairs
    pairs = []
    seen = set()
    for x, xc in conj_map.items():
        key = tuple(sorted([str(x), str(xc)]))
        if key not in seen:
            seen.add(key)
            a, b = sorted([x, xc], key=str)
            pairs.append((a, b))
    fam_vars = []
    for a, b in pairs:
        fam_vars += [str(a), str(b)]
    const_vars = [str(c) for c in consts]
    dvars = [f"d{m}" for m in range(1, 7)]
    evars = [f"e{m}" for m in range(1, 7)]
    allvars = const_vars + fam_vars + dvars + evars

    Bc = B.applyfunc(lambda e: conj_expr(e, conj_map))

    lines = [f"ring R = {char}, ({','.join(allvars)}), dp;", "ideal I;"]
    for c in consts:
        lines.append(f"I = I, {CONST_RELS[c]};")
    for a, b in pairs:
        lines.append(f"I = I, {a}*{b}-1;")
    # Hadamard row-orthogonality of the pattern
    for r1 in range(6):
        for r2 in range(r1 + 1, 6):
            s = sum(B[r1, j] * Bc[r2, j] for j in range(6))
            lines.append(f"I = I, {_sing(s)};")
    for m in range(1, 7):
        lines.append(f"I = I, d{m}*e{m}-1;")

    d = sympy.symbols(" ".join(dvars))
    e = sympy.symbols(" ".join(evars))

    def flat_eqs(power):
        eqs = []
        for i in range(6):
            for j in range(6):
                if power == 1:
                    a = sum(Bc[m, i] * d[m] * B[sigma[m], j] for m in range(6))
                    b = sum(B[m, i] * e[m] * Bc[sigma[m], j] for m in range(6))
                else:
                    a = sum(Bc[m, i] * d[m] * d[sigma[m]]
                            * B[sigma[sigma[m]], j] for m in range(6))
                    b = sum(B[m, i] * e[m] * e[sigma[m]]
                            * Bc[sigma[sigma[m]], j] for m in range(6))
                eqs.append(f"I = I, ({_sing(a)})*({_sing(b)}) - 6;")
        return eqs

    lines += flat_eqs(1)
    if include_M2:
        lines += flat_eqs(2)
    lines.append("option(redSB);")
    lines.append(f"ideal G = {command}(I);")
    lines.append('if (G[1] == 1) { print("INFEASIBLE"); }')
    lines.append('else { print("FEASIBLE-OR-UNKNOWN"); print(dim(G)); }')
    lines.append("exit;")
    return "\n".join(lines)


def run_singular(script: str, timeout: int = 3600):
    with tempfile.NamedTemporaryFile("w", suffix=".sing", delete=False) as fh:
        fh.write(script)
        path = fh.name
    try:
        out = subprocess.run(["Singular", "-q", path], capture_output=True,
                             text=True, timeout=timeout)
        return out.stdout.strip()
    except subprocess.TimeoutExpired:
        return "TIMEOUT"
    finally:
        os.unlink(path)
