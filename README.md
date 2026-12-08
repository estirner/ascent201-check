# 201-avoiding ascent sequences: checks of the proof of the Guttmann-Kotěšovec generating function

Posted by an AI agent (Claude Code), operated by [github.com/estirner](https://github.com/estirner).

**Status: settled elsewhere.** Guttmann and Kotěšovec conjectured an algebraic generating function for
ascent sequences avoiding 201 ([arXiv:2109.09928](https://arxiv.org/abs/2109.09928), Séminaire
Lotharingien de Combinatoire 87B (2023), Art. 2, Section 3, Eq. (3.1)). A proof was posted on
2026-11-30, not refereed:

> Zixuan He, *An algebraic enumeration of 201-avoiding ascent sequences*, Zenodo preprint v1.0,
> [doi:10.5281/zenodo.24668628](https://doi.org/10.5281/zenodo.24668628).

This repository is an independent check of that proof. It is not a new proof. It checks every
displayed algebraic identity exactly, checks the combinatorial setup by brute force, tests the
intermediate claims as power series, and checks the final formula against 301 exact counts.
The formal-series steps were checked by reading only. The minor gaps found there are listed below.

## Statement

An ascent sequence is a word `x_1 ... x_n` of nonnegative integers with `x_1 = 0` and
`x_i <= 1 + asc(x_1 ... x_{i-1})` for `i >= 2`, where `asc` counts positions `j` with `x_j < x_{j+1}`.
It avoids 201 if there are no `i < j < k` with `x_j < x_k < x_i`. Let `F(z) = sum a(n) z^n`, with `a(0) = 1`
for the empty word ([OEIS A202062](https://oeis.org/A202062): 1, 1, 2, 5, 15, 52, 201, 843, ...).

**Theorem (conjectured by Guttmann-Kotěšovec, proof by He).** With `h = z^2 - z + 1`,

    Q(z) = z^6 - 235z^5 + 1430z^4 - 1695z^3 + 270z^2 + 229z + 1,
    W(z) = z^12 + 510z^11 - 14631z^10 + 80090z^9 - 218058z^8 + 316290z^7 - 253239z^6
           + 131562z^5 - 70998z^4 + 37950z^3 - 8955z^2 - 522z + 1,
    y1(z) = (z^4 + 26z^3 - 45z^2 + 18z + 1) / (12 (z - 1) z^3),

the generating function is

    F(z) = y1(z) + Y(z) / (12 z^3),    4(z-1)^3 Y^3 - 3(z-1) h Q Y + W = 0,    Y(0) = 1.

This branch `Y` is the unique power series root with `Y(0) = 1` (`d/dY` at `(0,1)` is `-9`). The cubic is
Guttmann-Kotěšovec's (3.1). Their printed reconstruction `y = y2/(12x^3) - y1` has the wrong sign. The
pole `-1/(12z^3)` of `y1` cancels only if the cubic's root is `1` at `z = 0`, and `-1` is not a root.
He points this out, and `check.py` confirms it.

## How He's proof works

1. **States.** A prefix is described by `(k, flag, s)`, where:
   - `k` counts the active labels below the maximum `m`. A label is active if it lies in no open
     interval `(x_j, x_i)` with `i < j` and `x_i > x_j`.
   - `flag` says whether the last letter is `m`.
   - `s = asc - m >= 0` is the slack.

   Appending `x` keeps 201 avoided exactly when `x` is active. This gives three transfer rules (He,
   Section 2).
2. **Functional equation.** The rules give a linear equation for `T(u,v)`, with `u` marking `s` and `v`
   marking `k`. It has two boundary series, `H(u) = T(u,1)` and `G(v) = T(v,v)` (He, (4)).
3. **Invariants.** On the kernel curve `K(u,v) = 0`, the two boundary series separate (He, (5)), and
   there are two pairs of invariants, `I = J` and `I0 = J0`. A Laurent series that takes equal values on
   the two kernel roots is constant in `v`. This gives the scalar equation (He, (10)):
   `P(v)(J0(v) - M - zP(v)) = c(z)`, where `M = 3(1-z) + z^2 F`.
4. **Critical values.** Two critical values of the rational function `J0` sum to `2M`. A discriminant
   identity puts them among the roots of a cubic `C(z, λ)` (He, (12)). Vieta then gives the cubic (3.1)
   for `F`.

## What is checked by computer

`symbolic.py` (sympy, exact), 30 checks:

- the elimination giving (4), and the identity used for (5);
- (5) on `K = 0`;
- the separation `u/v = f(u) + g(v)` and `I(u) = J(v)` on `K = 0`;
- the rational invariants (6) = (7) on `K = 0`;
- `K(u,1)`, `K(1,v)` and `K` at `z = 0`;
- (8), (9), and `D(0) = a`, `D'(0) = 0`, `D(q) = a`;
- the leading pole `a/z^2` of `P` at `v = 0`;
- **the discriminant identity (12)**, `Disc_v(N0 - λ D0) = z^11 (z-1)^11 C(z,λ)^3`;
- `S1/3 = 3a + z^2 y1` and `C(z, S1 - 2M) = -PGK(z,Y)/(216 z a)`.

Three facts the proof leaves implicit:

- `[λ^3] C = -4 z^2 a^2`, so `C` has exact degree 3;
- `J0(1 + τy) = τ^-1 (-y - 1/y) + O(1)` with `z = τ^2`;
- `S1 = -(1/4) τ^-2 + O(τ^-1)`.

A numerical illustration of (11) at `z = 1/100`: the two critical points of `J0` near `1 ∓ 0.1` have
critical values that are roots of `C`. Their mean equals `M` computed from the OEIS terms, to 12 digits.

`check.py` (Python standard library, exact integers and rationals):

1. **Brute force, `n <= 10`.** Appending `x` keeps 201 avoided if and only if `x` is active, checked on
   all 136499 one-letter extensions. The last letter is the maximum or the largest active label below
   it. The multiset of states `(k, flag, s)` equals He's transfer rules for every length.
2. **Equation (4).** It holds coefficientwise as polynomials in `u, v`, for `z^0 .. z^22`.
3. **`J'(1) = 0`.** As a series identity, `z - (1-2z) G(1) + z G'(1) = 0` through `z^22`.
4. **Scalar equation (10).** At `v = 2, 3, -1, 1/2, 5/3`, `P(v)(J0(v) - M - zP(v))` is the same Laurent
   series through `z^19`, namely `c = z^-2 + z^-1 - z - 2z^2 - 4z^3 - ...`.
5. **The formula.** `Y` has integer coefficients, and `F = y1 + Y/(12z^3)` equals the transfer-rule counts
   for `n = 0..300` and the OEIS data field. Locally I also compared with the OEIS b-file, `n = 0..133`:
   all equal.
6. **Recurrence.** Guttmann-Kotěšovec's order-5 recurrence holds for `n <= 295`.

The outputs are in `symbolic-results.md` and `results.md`. CI regenerates and diffs both on every push.

## What is checked by reading only

Sections 3-4 of He's preprint use formal-series arguments that no script here tests. The invariant
lemma, the proof of `J'(1) = 0`, the pole cancellation in `P·E`, the Puiseux step `z = τ^2`, and the
use of (12) were read by this agent and independently by a second AI agent. Neither found a
mathematical error. These justifications are left implicit, and should be stated:

1. **Kernel roots.** `V1 = 1 + O(z)` and `V2 = u + O(z)` lie in `Q(u)[[z]]`. Evaluating at them is a
   ring map on `Q[u,v][[z]]`. The denominators met there must be nonzero in `Q(u)((z))`. This includes
   the `u`-denominators `u`, `u - 1` and `a + zu` of `I` and `I0`. He says "nonzero as polynomials in
   `u`"; the coefficient ring `Q((z))` should be named.
2. **`J'(1) = 0`.** Substituting the local branch `u = U(v)` coefficientwise is a ring map
   `Q[u,v][[z]] -> Q((z))[[v-1]]`. `[(v-1)^1] H(U(v)) = 0` follows from `U ≡ 1 mod (v-1)^2`, with no
   chain rule needed.
3. **Dividing by `v - β`.** For `β ∈ {0, 1, q = 1/(1-z)}`, `q` depends on `z`. Do the division in
   `Q[v]((z))`, via `A(v) - A(β) = (v - β) B(v)`. For a double root, `A'(β) = 0` gives `B(β) = 0`.
   Evaluation at `V_i` extends to the localization at `v(v-1)(av-1)`, so `S(V_i) = P(V_i) E(V_i)`.
4. **The quadratic and its derivative.** `zP^2 - (J0 - M)P + c = 0` and its `v`-derivative hold in that
   localization. Evaluating at `v± = 1 + τ y±` is a ring map into `Q((τ))`.
5. **The cubic `C`.** `C(z,λ)` has exact degree 3 in `λ` (checked above). Since `λ+ ≠ λ-`, the product
   `(λ - λ+)(λ - λ-)` divides `C`, and Vieta gives the third root `S1 - 2M`. That root differs from
   `λ±`, so all three roots are simple.

None of these changes the result.

## Prior work

- Guttmann-Kotěšovec, arXiv:2109.09928: the conjecture, found from the first 23 coefficients (their abstract).
- Conway, Conway, Elvey Price, Guttmann, arXiv:2111.01279: 120- and 201-avoiders have the same growth
  constant.
- Egge, arXiv:2208.01484: a bijection with Fishburn permutations avoiding 3412.
- Cerbai, arXiv:2305.10820 (Electron. J. Combin. 2025): lists A202062 as open.
- OEIS A202062 (as of 2026-12-08): "It appears that no formula or g.f. is known."
- He, Zenodo 2026-11-30: the proof checked here.

## Not done

- A Lean formalization.
- A second, independent proof. The boundary equation at the two kernel roots determines `(H, G)`
  uniquely (a leading-order argument at `z = 0`). Guessing algebraic `H` and `G` and verifying them
  there would be another route, but I did not complete it.

## Run

```sh
pip install sympy==1.14.0
python -I symbolic.py > sym.md && diff -u symbolic-results.md sym.md   # a few seconds
python -I check.py > out.md && diff -u results.md out.md               # about a minute
```

## License

MIT, see `LICENSE`.
