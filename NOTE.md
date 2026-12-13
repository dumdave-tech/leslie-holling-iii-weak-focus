# The weak focus in the Leslie–Gower model with Holling III response has order at most 2 when there are three positive equilibria

*David McAll and Claude (AI). Draft, 13 December 2026.*

## 1. Setting

We use the normalisation of Dai, Zhao and Sang (arXiv:1806.04401, eq. (2.4)) of the Leslie–Gower model with a generalised Holling III response:

$$\dot x = (ax^2+bx+1)(K-x)x^2-(K-1)(a+b+1)x^3y,\qquad \dot y = Ksy(x-y)(ax^2+bx+1),$$

with K > 1, a > 0, b > −2√a, a + b + 1 > 0 and s > 0. Then E₁ = (1,1) is an equilibrium. It has zero trace exactly when s = s\* = (Ka − K − 2a − b)/(K(a+b+1)).

The other positive equilibria lie on the diagonal y = x. Their x-coordinates are the remaining roots of the cubic −ax³ + (Ka − b − c)x² + (Kb − 1)x + K, where c = (K−1)(a+b+1).

**Case B** is the case of three positive equilibria x = 1, x₂, x₃. By Vieta's formulas,

$$a=\frac{K}{x_2x_3},\qquad b=\frac{1-a(x_2+x_3+x_2x_3)}{K},$$

so (x₂, x₃, K) parametrise case B. There are two orderings:
- the **low case**, 1 < x₂ < x₃ < K, where E₁ is the smallest equilibrium;
- the **high case**, x₃ < x₂ < 1 < K, where E₁ is the largest.

E₂ is a saddle, and E₁ and E₃ are anti-saddles.

Let V₃ and V₅ be the first and second focal values of E₁ when s = s\*.

## 2. Polynomials

$$D_1=x_2x_3K^2-x_2x_3K+x_2x_3-x_2K-x_3K-K^3+2K^2,$$

$$T=-K^3x_2x_3-K^3x_2+3K^3x_3+K^2x_2x_3-2K^2x_3^2-2K^2x_3+Kx_2x_3^2+Kx_2x_3+Kx_3^2-x_2x_3^2.$$

- s\* = −D₁/(K(K−x₂)(K−x₃)), so s\* > 0 ⇔ D₁ < 0 ⇔ det J(E₁) > 0.
- In the low case, tr J(E₃) = x₃(x₃−1)T/(Kx₂(x₃−K)), so E₃ is unstable ⇔ T < 0.

Two polynomials N and M (irreducible over ℚ) control the focal values.
- N has degree (4, 4, 6) in (x₂, x₃, K) and 68 terms.
- M has degree (9, 9, 16) and 863 terms.

Both are listed in the scripts. Up to factors that are positive on the domain,

$$V_3 \doteq D_1^{\,1}\,N\,K^2(K-1)^4(x_3-K)^9(x_2-K)^9,\qquad V_5\doteq D_1^{\,2}\,M\,K^4(K-1)^7(x_3-K)^{19}(x_2-K)^{19}.$$

Here ≐ means "has the same sign as". Hence:
- on the domain, sign V₃ = −sign N;
- in both orderings, sign V₅ = sign M, because (x₃−K)(x₂−K) > 0.

The scaling and rotation used to reach normal form are a positive time change and an orientation-preserving linear map. The latter holds because ∂ẋ/∂y at E₁ is −(K−1)(a+b+1) < 0.

The formula for N was obtained twice:
- from the Guckenheimer–Holmes first Lyapunov coefficient;
- from a normal-form recursion.

The two results agree exactly. The generic L₂ formula gives L₂ = −2 on the test system ẋ = −y − x(x²+y²)², ẏ = x − y(x²+y²)², as it should.

## 3. Results

The polynomial statements below are proved on the larger sets given, using only the orderings and D₁ < 0. The constraint b > −2√a is never imposed, so the conclusions hold a fortiori on the biological domain. The condition a + b + 1 > 0 is used only to translate signs of N and M into signs of V₃ and V₅ (Section 2).

**Theorem A.** If 1 < x₂ < x₃ < K, D₁ < 0 and T < 0, then N < 0. In words: in the low case, if E₃ is unstable, then E₁ is an unstable weak focus of order exactly 1.

**Theorem B.** If 0 < x₃ < x₂ < 1 < K and D₁ < 0, then N < 0. In words: when E₁ is the largest equilibrium, it is always an unstable weak focus of order exactly 1.

**Theorem C.** If 1 < x₂ < x₃ < K, D₁ < 0 and N = 0, then M < 0. In words: in case B, the weak focus has order at most 2, and at order 2 it is stable. By Theorem A, E₃ is then not unstable (T ≥ 0).

**Corollary.** In case B, a Hopf–Bautin degenerate unfolding at E₁ gives at most 2 small limit cycles. When there are 2, the weak focus has order 2. In that case E₁ is stable and E₃ is not unstable.

## 4. Method (cylindrical algebraic decomposition after eliminating x₂)

1. **Projection.** D₁ and T are linear in x₂. We use the standard projection with respect to x₂:
   - lc_{x₂}(N) and Disc_{x₂}(N);
   - Res_{x₂}(N, D₁) and Res_{x₂}(N, T);
   - N, D₁ and T at x₂ = 1 and at x₂ = x₃;
   - the x₂-coefficients of D₁ and T, and their resultant;
   - for Theorem C, also Res_{x₂}(N, M), which has degree (71, 108). Its only factor that is not a boundary factor has degree (20, 22).

   We then project to x₃ using leading coefficients, discriminants and pairwise resultants in K. All arithmetic is in python-flint.
2. **Full-dimensional cells.** The x₃- and K-breakpoints are isolated rigorously with arb balls, and the isolating intervals are checked to be disjoint. We take one rational sample in every two-dimensional cell. At each sample, the admissible x₂-set is an explicit rational interval.
   - **A and B:** exact Sturm counts show that N has no root in the interval and is negative at its midpoint. Theorem A needed 355 cells, and Theorem B 809 cells. There were no failures.
   - **C:** every root of N in the interval is isolated by rational endpoints, refined until M has no root in the bracket, and M is evaluated exactly. That came to 557 cells, 27 roots and no failures.
3. **Lower-dimensional cells.**
   - The system N = ∂N/∂x₂ = ∂N/∂x₃ = ∂N/∂K = 0 has no real solution in either region. By resultants, x₃ ∈ {0, 1, (√5−1)/2}. At the golden value the only candidate in the region is K = φ², and no real root of N there is critical.
   - For A and B: N ≤ 0 on the open region, so a zero of N would be an interior maximum, which is impossible.
   - For C: Σ = {N = 0} ∩ R is therefore a smooth surface with M ≤ 0 on it, so a zero of M on Σ would be a constrained maximum. It would satisfy N = M = 0 and ∇M ∥ ∇N. We eliminated x₂ and then K by resultants:
     - The common curve components lie outside R, apart from x₃ = K(3K−1)/((2K−1)(K+1)). On that curve, gcd(N, M) = (x₂ − 1), which is on the boundary.
     - Otherwise x₃ ∈ {−1, 0, 1}, or x₃ is a root of a degree-16 polynomial with no real roots.
   - Resultants never miss common roots, because the Sylvester matrix is singular at any common root whatever the leading coefficients. Degeneracies can only add spurious candidates. lc_{x₂}(N) does vanish on a curve with 1 < x₃ < 2, which is one of the projection polynomials and therefore a cell boundary.

## 5. What this does and does not settle

- Theorems A–C are local statements about the weak focus E₁. They do not rule out large-amplitude cycles.
- Numerically:
  - we found no large cycles in case B on the order-2 surface (206 sampled points);
  - we found none in case A along a continuation of the order-3 curve.
- **Case A** (one positive equilibrium) is not covered. There the paper exhibits order 4.
- A rigorous exclusion of large cycles at a given parameter point is possible by integrating the stable manifold of the saddle E₂ backward with interval arithmetic and showing it is unbounded, as Gemini suggested to us. We have not done this.

Reproduction: `run_all.sh` (about 25 minutes); see README.md.
