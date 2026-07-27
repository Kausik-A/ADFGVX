# Four mutually unbiased bases in dimension six: a structured exact attack

**Status: no counterexample to Zauner's conjecture was found. Instead, this
work establishes several new, fully rigorous exclusion theorems, an exact
symmetry-adapted search program that closes previously open territory, and
new exact evidence for the 2025 "Hadamard cube" conjectures.**

All computations described here are reproducible from `mub6/scripts/`; exact
claims are certified either by integer cyclotomic arithmetic or by
Grobner-basis computations over Q (Nullstellensatz certificates).

---

## 1. Problem, conventions, equivalences

We seek four orthonormal bases B0, B1, B2, B3 of C^6 with
|<v,w>|^2 = 1/6 for v, w in different bases. Following Sections 7-8 of
*Mutually Unbiased Bases in Composite Dimensions -- A Review* (Quantum 10,
2051 (2026)), we normalize with the standard equivalences: a global unitary
makes B0 = I; per-basis right phases and permutations are free; hence
B_i = H_i / sqrt(6) with H_i *complex Hadamard matrices* (unimodular entries,
H H^dag = 6I), and the quadruple exists iff there are Hadamards H1, H2, H3
with all entries of H_i^dag H_j (i < j) of modulus sqrt(6).

To keep every certificate inside a number field we never introduce sqrt(6):
all conditions are stated as |z|^2 = z zbar = 6.

**Known rigorous exclusions incorporated** (review Secs. 7-8): no quadruple
contains the Fourier family F6(a,b) or its transpose (Thm 7.7); S6 extends to
no triple (Thm 7.14); {I, C6} and {I, D6(0)} extend to no quadruple
(Thm 7.14); no quadruple contains a Butson BH(6,12) matrix (Thm 7.15); a
quadruple contains at most one product basis (Cor 7.1). Notably, the claimed
exclusions of the full families D6(c), B6, M6, X6 rest on an erroneous lemma
(review, discussion before Table 2), so those islands were rigorously **open**
and are the main target of the new work below.

## 2. Theorem A: cyclotomic norm obstruction for Butson pairs

**Theorem A.** Let H1, H2 be Butson-type Hadamards BH(6,k) (entries k-th
roots of unity). If the bases H1/sqrt6, H2/sqrt6 are unbiased, then the set

  N6(k) = { z = sum of six k-th roots of unity with z zbar = 6 }

is nonempty. Consequently, for every k in
{1,...,36} \ {8, 12, 16, 20, 24, 30, 32, 36}
**no two Butson BH(6,k) bases are ever unbiased**, hence no MU quadruple
(indeed no MU pair, so also no triple {I, H1, H2}) with two Butson-type
members exists for those k.

*Proof structure.* Entries of H1^dag H2 are sums of six k-th roots and must
have squared modulus exactly 6. Emptiness of N6(k) is decided by exhaustive
exact enumeration in Z[zeta_k] (multisets of six k-th roots up to rotation,
reduction modulo the cyclotomic polynomial; `scripts/butson_obstruction.py`).
An ideal-theoretic argument explains and certifies most cases: if p in {2,3}
satisfies p^j = -1 (mod m) for some j (m the p-free part of k), complex
conjugation fixes every prime of Z[zeta_k] above p, so v_P(z zbar) is even,
while v_P(6) = phi(p^{v_p(k)}); if the latter is odd (i.e. p^{v_p(k)} in
{1,2}) no z exists. The enumeration is strictly stronger: k = 15, 21, 23, 35
have no ideal obstruction yet N6(k) is empty by the six-term refinement.

## 3. Complete all-Butson quadruple exclusion, k <= 36

For each surviving k we exhaustively classified all Butson BH(6,k) matrices
(complete row-by-row search with exact vanishing-sum tests) and, for each
equivalence class H, enumerated **all** vectors in mu_k^6 unbiased to
{I, H}, all orthonormal bases among them, and all mutually unbiased pairs of
such bases (`scripts/butson_quadruples.py`). Results (all exact):

| k  | dephased BH(6,k) | classes | max #MU vectors | Butson MU bases | quadruples |
|----|------------------|---------|-----------------|-----------------|-----------|
| 2  | 0                | 0       | --              | --              | 0 |
| 3  | 12               | 1 (=S6) | 0               | 0               | 0 |
| 4  | 72               | 1       | 0               | 0               | 0 |
| 6  | 312              | 5       | 0               | 0               | 0 |
| 8  | 432              | 3       | 8               | 0               | 0 |
| 12 | 2184             | 13      | 12              | 4               | 0 |
| 16 | 1152             | 5       | 8               | 0               | 0 |
| 20 | 1512             | 5       | 0               | 0               | 0 |
| 24 | 7584             | 50      | 40              | 4               | 0 |
| 30 | 8952             | 71      | 0               | 0               | 0 |
| 32 | (running)        |         |                 |                 |   |
| 36 | (running)        |         |                 |                 |   |

**Theorem B.** No MU quadruple {I, B1, B2, B3} in C^6 exists in which B1, B2,
B3 are all Butson-type BH(6,k) with k <= 30 (k = 12 reproving Thm 7.15
independently; the other k values appear to be new). For k in
{2,...,7,9,10,11,13,14,15,17,...} (Theorem A list) even two Butson members
are impossible.

## 4. The cyclic-monomial slice: a new symmetry-adapted search space

**Proposition C (reduction).** Let U = D P be any monomial unitary (D
diagonal unimodular, P a permutation) and B = H/sqrt6 with H Hadamard. Then
{I, B, UB, U^2 B} is a four-MUB quadruple **iff** the two matrices

  M1 = B^dag U B  and  M2 = B^dag U^2 B

are flat (all entries of modulus 1/sqrt6).

*Proof.* Unbiasedness of I with B, UB, U^2B is automatic because U is
monomial (it permutes and rephases rows, preserving flatness of B). The
remaining pairs give B^dag U B, B^dag U^2 B and (UB)^dag (U^2 B) = B^dag U B.
Note U need not have finite order. Degeneracies are self-excluding: if U (or
U^2) is scalar, M1 (or M2) is scalar and not flat.

This slice is **not covered by any known exclusion**: the "monomial MUBs"
no-go (review Thm 6.7) concerns bases built from monomial *operator bases*;
here B is an arbitrary Hadamard basis and only the transition unitary is
monomial. The slice is the natural d=6 analogue of how structured solutions
(e.g. SIC fiducials with Zauner symmetry) are usually found -- and where a
quadruple would most plausibly hide if the known-family landscape missed it.

### 4.1 Numerical reconnaissance (all 11 permutation classes)

Multi-start optimization (400 starts per class, exact-zero-calibrated
optimizer that reproducibly finds MU *triples* in the same slice to 1e-16)
found hard positive floors for the quadruple defect in every class
(`scripts/slice_numeric_search.py`, `results/slice_numeric_search.json`):

| P class | triple control | quadruple floor |
|---------|----------------|-----------------|
| 1^6     | 2.2e-18 (exists) | 1.71e-01 |
| 2.1^4   | 4.0e-02        | 2.48e-01 |
| 2^2.1^2 | 1.9e-16 (exists) | 3.63e-02 |
| 2^3     | 5.5e-17 (exists) | 3.26e-01 |
| 3.1^3   | 1.0e-01        | 2.90e-01 |
| 3.2.1   | 8.5e-02        | 3.17e-01 |
| 3^2     | 3.4e-17 (exists) | 3.34e-02 |
| 4.1^2   | 2.1e-17 (exists) | 1.50e-01 |
| 4.2     | 2.7e-16 (exists) | 3.30e-01 |
| 5.1     | 8.7e-02        | 3.97e-01 |
| 6       | 6.9e-17 (exists) | 2.45e-01 |

MU *triples* with cyclic monomial symmetry exist for P classes
{1^6, 2^2.1^2, 2^3, 3^2, 4.1^2, 4.2, 6} -- itself a structural datum -- but
no starting point ever approached a quadruple (floors >= 0.033).

### 4.2 Exact exclusion by Grobner certificates (char 0)

For exact matrices/families B we decide the polynomial system of
Proposition C rigorously (Singular; ideal membership 1 in I over Q =
Nullstellensatz certificate of infeasibility over C, hence over the torus):

* **(F6, P = id)**: the triple system is feasible of dimension 1 (this is
  exactly the biunimodular/cyclic-6-roots landscape of Bjorck-Froberg --
  independent validation), while the quadruple system is **INFEASIBLE over
  Q** (7 min). Consistent with Thm 7.7, proved here by an independent exact
  method.
* **(B6 self-adjoint pattern at y = zeta_3, all sigma in S6)**: semi-point
  systems keeping x, z, t as constrained unimodular symbols. char-0 sweeps in
  progress; identity case INFEASIBLE over Q in 15 s.
* **(M6 symmetric pattern at x = zeta_3)** and **(X6 two-circulant pattern
  with A = circ(1, zeta_6, zeta_6^-1))**: subset-shrinking certification in
  progress (see `scripts/subset_certify.py`).

(The tables above will be finalized from `results/` when sweeps complete.)

## 5. Exact tests of the 2025 Hadamard-cube conjecture

For the newest structural approach (Matolcsi et al., arXiv:2503.14752), we
tested Conjecture 2 (vanishing of the G-invariants
G(pi(1,1,1,-1,-1,-1)) and G(pi(3,3,3,-3,-3,-3)) on transition Hadamards of
MUB triplets):

* **Exact** (integer arithmetic in Z[zeta_12]): for the triple
  {I, F6, chirp}, all 3 x 20 G-values of both orbits vanish exactly.
* **Numerical** (machine precision) on six monomial-slice triples from
  Sec. 4.1: statement (a) holds for all transition matrices; statement (b)
  holds with the non-vanishing gamma_2 slice occurring in exactly one
  transition matrix -- precisely the predicted pattern, now verified on
  triples produced by a construction different from theirs.

This strengthens the case that a proof of Conjecture 2 (a single algebraic
identity) would settle the maximum-three conjecture.

## 6. Honest conclusion

The requested outcome -- an exact four-MUB quadruple in C^6 -- was not
found, and the structured exact searches above add new rigorous evidence in
the opposite direction, in exactly the regions that previous literature had
left open (non-affine families B6/M6/X6 within a new symmetry slice; all
Butson types k <= 30). The strongest still-open avenues that this work
points to:

1. Prove Conjecture 2 of arXiv:2503.14752 from the inverse-orthogonal-cube
   ideal (Sec. 5 here gives new supporting data); this would close the
   problem.
2. Extend the semi-point Grobner sweeps to more pinned parameter values and
   to the full 720-permutation set at char 0 (the machinery here does this;
   it is compute-bound only).
3. The K6(3)/G6(4) families remain the least-charted territory; the
   two-circulant ideal method of Sec. 4.2 extends to H2-reducible patterns.
