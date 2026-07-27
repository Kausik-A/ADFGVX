"""Generation of Singular scripts for the cyclic-monomial slice systems.

System: given an exact Hadamard matrix B (entries expressed as polynomials in
auxiliary algebraic generators g_i with defining relations), a permutation
sigma, unknowns d_1..d_6 (diagonal of U = D * P_sigma) with conjugates
e_1..e_6, decide feasibility of:

    (T)  |M1_{ij}|^2 = 6   where  M1 = B^dag (D P) B      (triple system)
    (Q)  (T) plus |M2_{ij}|^2 = 6 where M2 = B^dag (D P)^2 B

Conventions: B is unnormalized (unimodular entries, B B^dag = 6 I), so the
flatness targets are |.|^2 = 6.

(D P)_{m,l} = d_m [sigma(m) = ... ]: we use (P x)_i = x_{sigma(i)}, i.e.
P e_j = e_{sigma^{-1}(j)}; then (D P)_{i, sigma(i)} = d_i, and
M1_{ij} = sum_m conj(B[m,i]) d_m B[sigma(m), j].
(D P)^2 = D (P D P^-1) P^2 with (P D P^-1) = diag(d_{sigma(m)}), so
M2_{ij} = sum_m conj(B[m,i]) d_m d_{sigma(m)} B[sigma^2(m), j].

Feasibility over C (with |d_m| = 1 imposed as d_m e_m = 1 and e represents
the conjugate) is exactly solvability of the polynomial system; the MUB
interpretation additionally requires e_m = conj(d_m), but any complex
solution of the FULL system that we exhibit must be checked for that; for
INFEASIBILITY (our main goal) the larger variety suffices: if even the
complexified system has no solution, no unimodular solution exists.
"""

import numpy as np


class AlgebraicContext:
    """Entries of B are strings: polynomials in ring generators.
    gens: list of (name, defining_polynomial_string).
    conj_map: dict name -> string expressing the complex conjugate."""

    def __init__(self, gens, conj_map):
        self.gens = gens
        self.conj_map = conj_map


def singular_script(Bmat, Bconj, ctx: AlgebraicContext, sigma,
                    include_M2=True, char=0, extra_relations=(),
                    order="dp"):
    """Bmat/Bconj: 6x6 arrays of strings (entry and conjugate entry).
    sigma: permutation as list (image of index).  Returns Singular code that
    prints 'INFEASIBLE' if 1 is in the ideal, else dim/mult information."""
    dvars = [f"d{m+1}" for m in range(6)]
    evars = [f"e{m+1}" for m in range(6)]
    gvars = [g for g, _ in ctx.gens]
    allvars = gvars + dvars + evars
    lines = []
    lines.append(f"ring R = {char}, ({','.join(allvars)}), {order};")
    lines.append("ideal I;")
    for g, poly in ctx.gens:
        lines.append(f"I = I, {poly};")
    for rel in extra_relations:
        lines.append(f"I = I, {rel};")
    for m in range(6):
        lines.append(f"I = I, {dvars[m]}*{evars[m]}-1;")

    def m1(i, j):
        terms = []
        for m in range(6):
            terms.append(f"({Bconj[m][i]})*d{m+1}*({Bmat[sigma[m]][j]})")
        return "+".join(terms)

    def m1c(i, j):
        terms = []
        for m in range(6):
            terms.append(f"({Bmat[m][i]})*e{m+1}*({Bconj[sigma[m]][j]})")
        return "+".join(terms)

    def m2(i, j):
        terms = []
        for m in range(6):
            terms.append(
                f"({Bconj[m][i]})*d{m+1}*d{sigma[m]+1}*({Bmat[sigma[sigma[m]]][j]})")
        return "+".join(terms)

    def m2c(i, j):
        terms = []
        for m in range(6):
            terms.append(
                f"({Bmat[m][i]})*e{m+1}*e{sigma[m]+1}*({Bconj[sigma[sigma[m]]][j]})")
        return "+".join(terms)

    for i in range(6):
        for j in range(6):
            lines.append(f"I = I, ({m1(i,j)})*({m1c(i,j)}) - 6;")
    if include_M2:
        for i in range(6):
            for j in range(6):
                lines.append(f"I = I, ({m2(i,j)})*({m2c(i,j)}) - 6;")
    lines.append('option(redSB);')
    lines.append("ideal G = groebner(I);")
    lines.append('if (G[1] == 1) { print("INFEASIBLE"); }')
    lines.append('else { print("FEASIBLE-OR-UNKNOWN"); print(dim(G)); print(vdim(G)); }')
    lines.append("exit;")
    return "\n".join(lines)


# ------------------------------------------------ contexts for catalogue Bs

def f6_context():
    """F6 over Q(w), w primitive cube root: w^2 + w + 1 = 0.
    zeta6 = -w^2 = 1 + w; F6[j][k] = zeta6^{jk}."""
    gens = [("w", "w^2+w+1")]
    # entry strings for zeta6^t, t mod 6: zeta6 = -(w^2) since w = zeta3,
    # -1 = zeta6^3, zeta6 = 1 + w.  Powers: zeta6^t in {1, 1+w, w, -1, -1-w, -w}.
    pow6 = {0: "1", 1: "(1+w)", 2: "(w)", 3: "(-1)", 4: "(-1-w)", 5: "(-w)"}
    B = [[pow6[(j * k) % 6] for k in range(6)] for j in range(6)]
    Bc = [[pow6[(-j * k) % 6] for k in range(6)] for j in range(6)]
    ctx = AlgebraicContext(gens, {"w": "w2"})
    return B, Bc, ctx
