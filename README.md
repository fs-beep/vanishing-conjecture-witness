# Zhao's Vanishing Conjecture is false: first explicit witness

**Verify in under a minute** (Python 3, standard library only — regenerates P from
Alpöge's map and re-runs every exact check; each stage asserts its own correctness):

    python3 vc_pipeline.py

Pinned artifacts:

    sha256(P_polynomial.txt) = 0a1b406e2ef4a651109bd8d835a02f74570f4011f0baf2d73d4beb69b6a5a137
    sha256(vc_pipeline.py)   = 42527e54b34b731688a063f2d8b0f3c5dc985894931c4dbdc0475b791d00e3d7

Found an error? Please open an issue.

---

# An explicit quartic witness for the failure of Zhao's Vanishing Conjecture

**Result.** We exhibit an explicit homogeneous polynomial P of degree 4 in 158 complex
variables, with coefficients in Q(i) (830 monomials, machine-readable in
`P_polynomial.txt`), such that:

1. P is Hessian nilpotent; equivalently (Zhao, Thm 4.3 of [Z]) the hypothesis of the
   Vanishing Conjecture holds: Delta^m P^m = 0 for every m >= 1.
2. Delta^m P^{m+1} != 0 for infinitely many m.

Hence Zhao's Vanishing Conjecture, in its sharp degree-4 homogeneous form ([Z], and
equivalent to the Jacobian Conjecture by [Z, Thm 7.2]), is false, with an explicit
witness. Existence of such a P folled abstractly from Alpoge's July 20, 2026 Keller
counterexample F0 in C^3 (found by Claude Fable 5); this note makes the witness explicit,
answering the question raised the same day in Z. Zhang's "Direct Consequences" note.

## Construction (fully constructive, machine-checked at every step)

Write F0 for Alpoge's map on C^3 (det JF0 = -2; F0 identifies the distinct rational
points a = (1,-3/2,13/2) and b = (-1,3/2,13/2); both facts re-verified here by exact
arithmetic). The chain:

1. **Normalization.** F1 = (JF0(0))^{-1} o F0: linear part becomes the identity,
   det JF1 = 1. Composition with a linear automorphism; non-invertibility and the
   collision are preserved.
2. **Degree reduction to <= 3** (Bass-Connell-Wright, Prop. 3.1 of [BCW]). 18
   applications of the gadget F -> G o F[2] o H with G, H explicit elementary
   automorphisms: a top-degree monomial cM = P·Q (deg P, deg Q in [2, d-2]) is traded
   for two new variables and lower-degree terms. Since every step is a composition of
   the stabilized map with automorphisms of Jacobian determinant 1, the Keller property
   and non-invertibility transport exactly. Dimension: 3 -> 39. The collision witnesses
   transport explicitly (verified by exact evaluation after every step).
3. **Doubling** ([BCW], §4). F'' (x,y) = (x + F_(2)(x) + y, y - F_(3)(x)) on C^78,
   equal to G(1) o F[39] o H(1) with G(1) = (X+Y, Y), H(1) = (X, Y - F_(3)) explicit
   automorphisms. Witness transport: (a', F_(3)(a')) and (b', F_(3)(b')) collide
   (verified exactly).
4. **Homogenization** ([BCW], §4). L(x,y,T) = ((x,y) + N_(1)T^2 + N_(2)T + N_(3), T)
   on C^79. L = id + H3 with H3 cubic homogeneous. Keller: J(N) is nilpotent by [BCW]
   Lemma 4.1, hence det J(L) = 1 identically. If L had a polynomial inverse, its last
   coordinate forces the inverse to have the form (Phi(x',T), T), and specializing T = 1
   inverts F''; so L is non-invertible. Moreover the collision transports directly:
   (p, 1) for each stage-3 witness p (verified exactly). By the same scaling/grading
   argument, J(H3) is nilpotent.
5. **Symmetrization** (after de Bondt-van den Essen [BE]; the coefficient i is chosen
   to keep all data in Q(i)). On C^158 = {(u, v)} set
       P(u, v) = i * sum_{j=1}^{79} v_j * H3_j(u + iv).
   P is homogeneous of degree 4. In the linear coordinates (w, v), w = u + iv, the map
   G_P := z - grad P becomes triangular:
       G_P ~ ( w + H3(w),  v - i H3(w) + (JH3(w))^T v ),
   so det J(G_P) = det J(L) * det(I + (JH3)^T) = 1, i.e. det(I - Hes P) = 1
   identically.

## The two properties

**Hessian nilpotency.** det(I - Hes P) = 1 identically, and Hes P is homogeneous of
degree 2; replacing z by lambda*z gives det(I - lambda^2 Hes P(z)) = 1 for all lambda,
so the characteristic polynomial of Hes P(z) is t^158: Hes P is nilpotent. (Independent
spot-checks: nilpotency of Hes P verified modulo a 61-bit prime at random Gaussian-
rational points; additionally, the nilpotent Neumann series for (I + JH3(q_a)^T)^{-1}
terminated after 18 terms during witness construction.) By [Z, Thm 4.3] this is
equivalent to Delta^m P^m = 0 for all m >= 1: the hypothesis of the Vanishing
Conjecture holds.

**Non-vanishing.** The explicit points z_a != z_b (listed in `witnesses.txt`, entries
in Q(i)) satisfy
       (z - grad P)(z_a) = (z - grad P)(z_b),
verified by direct exact evaluation on P itself; this check is independent of the
construction chain. So F_P := z - grad P is not injective and admits no inverse of any
kind. Suppose Delta^m P^{m+1} = 0 for all m > M. By Zhao's inversion-pair formula
([Z, Thm 3.4]) the deformed inversion pair Q_t = sum_m t^{m-1} Delta^{m-1}P^m /
(2^{m-1} m! (m-1)!) is then a polynomial in t and z; setting t = 1 gives a polynomial
Q with G = z + grad Q a two-sided polynomial inverse of F_P, contradicting
non-injectivity. Hence Delta^m P^{m+1} != 0 for infinitely many m. QED

## Remarks

- The dimension 158 is an artifact of the generic reduction chain and is certainly not
  minimal; finding a small (ideally single-digit-dimension) witness is a natural open
  problem, as is locating the smallest N where the Gaussian Moments Conjecture fails.
- By [Z, Thm 7.2] the non-homogeneous Vanishing Conjecture and, via [EWZ], the Image
  Conjecture inherit explicit witnesses from P as well.
- Credit: F0 is due to Alpoge (attributed to Claude Fable 5, July 20, 2026); the
  reduction machinery is classical ([BCW] 1982, [BE] 2005); the equivalences are
  Zhao's ([Z] 2007); the question of an explicit witness was posed by Z. Zhang
  (July 20, 2026). This note contributes the explicit composite construction, the
  witness transport, and the machine verification. Peer review pending.

## References

[BCW] H. Bass, E. Connell, D. Wright, The Jacobian conjecture: reduction of degree and
formal expansion of the inverse, Bull. AMS 7 (1982), 287-330.
[BE] M. de Bondt, A. van den Essen, A reduction of the Jacobian Conjecture to the
symmetric case, Proc. AMS 133 (2005), 2201-2205.
[Z] W. Zhao, Hessian nilpotent polynomials and the Jacobian conjecture, Trans. AMS 359
(2007), 249-274; arXiv:math/0409534.
[EWZ] A. van den Essen, D. Wright, W. Zhao, On the Image Conjecture, arXiv:1008.3962.
[Zh] Z. Zhang, Direct Consequences of the Three-Dimensional Counterexample to the
Jacobian Conjecture, July 20, 2026.

## Reproduction

Run `python3 vc_pipeline.py` (no dependencies beyond the standard library; exact
rational/Gaussian-rational arithmetic throughout). Every stage asserts its own
correctness; total runtime under a minute.
