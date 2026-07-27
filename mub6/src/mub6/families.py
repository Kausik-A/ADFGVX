"""Family-level polynomial models of the known 6x6 Hadamard families.

Each family is given as a 6x6 sympy matrix whose entries are monomials in
unimodular symbols (with designated conjugate symbols) times constants in
{+-1, +-w, +-w^2, +-im, ...} where w is a primitive cube root of unity and
im is the imaginary unit.  The defining ideal consists of:

  * unimodularity: x * xc = 1 for each unimodular symbol pair,
  * constant relations: w^2 + w + 1 = 0, im^2 + 1 = 0,
  * Hadamard row-orthogonality of the pattern (15 pairs).

The variety of this ideal *contains* the corresponding catalogue family
(it is exactly the set of all Hadamard matrices with the given pattern);
proving slice-infeasibility over this larger variety is therefore stronger
than doing so for the parametrized family.
"""

import sympy

# constants
w = sympy.Symbol("w")     # primitive cube root of unity
im = sympy.Symbol("im")   # imaginary unit

CONST_RELS = {
    w: "w^2+w+1",
    im: "im^2+1",
}
CONST_CONJ = {
    w: -1 - w,      # conj(w) = w^2 = -1-w
    im: -im,
}


def _mk(names):
    syms = {}
    conj = {}
    for n in names:
        x = sympy.Symbol(n)
        xc = sympy.Symbol(n + "C")
        syms[n] = x
        conj[x] = xc
        conj[xc] = x
    return syms, conj


def conj_expr(expr, conj_map):
    """Conjugate of a +-(monomial) expression in unimodular symbols/constants."""
    e = expr
    subs = {}
    for s in e.free_symbols:
        if s in conj_map:
            subs[s] = conj_map[s]
        elif s in CONST_CONJ:
            subs[s] = CONST_CONJ[s]
        else:
            raise ValueError(f"unknown symbol {s}")
    return e.xreplace(subs)


def fourier_family():
    """F6(a,b) pattern (review Eq. 7.15): unimodular symbols x, y."""
    syms, conj = _mk(["x", "y"])
    x, y = syms["x"], syms["y"]
    rows = [
        [1, 1, 1, 1, 1, 1],
        [1, -w**2 * x, w, -x, w**2, -w * x],
        [1, w * y, w**2, y, w, w**2 * y],
        [1, -1, 1, -1, 1, -1],
        [1, w**2 * x, w, x, w**2, w * x],
        [1, -w * y, w**2, -y, w, -w**2 * y],
    ]
    return sympy.Matrix(rows), conj, [w]


def dita_family():
    """Dita pattern [[F3, Z F3], [F3, -Z F3]], Z = diag(1, z1, z2)."""
    syms, conj = _mk(["z1", "z2"])
    z1, z2 = syms["z1"], syms["z2"]
    F3 = sympy.Matrix([[1, 1, 1], [1, w, w**2], [1, w**2, w]])
    Z = sympy.diag(1, z1, z2)
    top = F3.row_join(Z * F3)
    bot = F3.row_join(-Z * F3)
    return top.col_join(bot), conj, [w]


def b6_family():
    """Self-adjoint pattern (Beauchamp-Nicoara Thm 2.1) with free unimodular
    x, y, z, t.  The Hadamard relations then carve out exactly B6(theta)."""
    syms, conj = _mk(["x", "y", "z", "t"])
    x, y, z, t = (syms[k] for k in "xyzt")
    xc, yc, zc, tc = conj[x], conj[y], conj[z], conj[t]
    rows = [
        [1, 1, 1, 1, 1, 1],
        [1, -1, xc, -y, -xc, y],
        [1, x, -1, t, -t, -x],
        [1, -yc, tc, -1, yc, -tc],
        [1, -x, -tc, y, 1, zc],
        [1, yc, -xc, -t, z, 1],
    ]
    return sympy.Matrix(rows), conj, []


def m6_family():
    """Symmetric pattern of arXiv:math/0702043 Eq. (61); symbols renamed to
    avoid clashing with the diagonal unknowns: x, ma..mq."""
    syms, conj = _mk(["x", "ma", "mb", "mc", "md", "mp", "mq"])
    x = syms["x"]
    a, b, c, d, p, q = (syms[k] for k in ["ma", "mb", "mc", "md", "mp", "mq"])
    rows = [
        [1, 1, 1, 1, 1, 1],
        [1, -1, x, x, -x, -x],
        [1, x, d, a, b, c],
        [1, x, a, d, c, b],
        [1, -x, b, c, p, q],
        [1, -x, c, b, q, p],
    ]
    return sympy.Matrix(rows), conj, []


def x6_family():
    """Two-circulant pattern [[A, B], [B^dag, -A^dag]] (Szollosi X6)."""
    syms, conj = _mk(["a", "b", "c", "f", "g", "h"])
    a, b, c, f, g, h = (syms[k] for k in "abcfgh")

    def circ(u, v, s):
        return sympy.Matrix([[u, v, s], [s, u, v], [v, s, u]])

    A = circ(a, b, c)
    B = circ(f, g, h)
    Adag = A.T.applyfunc(lambda e: conj_expr(e, conj))
    Bdag = B.T.applyfunc(lambda e: conj_expr(e, conj))
    top = A.row_join(B)
    bot = Bdag.row_join(-Adag)
    return top.col_join(bot), conj, []


FAMILIES = {
    "fourier": fourier_family,
    "dita": dita_family,
    "b6": b6_family,
    "m6": m6_family,
    "x6": x6_family,
}
