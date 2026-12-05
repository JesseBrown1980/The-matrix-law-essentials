# Tensor-power obstruction and exact affine jump (2026-12-05)

## Source boundary

OpenAI, *The matrix multiplication exponent is nine fourths*, 2026-11-24,
[obstruction.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/obstruction.tex)
(blob e817b4580eb69a590234ddd2dc50982d366e6939).
Theorem 2.1 assumes omega_k < 9/4 over a fixed finite field. It asserts a
tensor-power realization with d separate copies, volume/size overhead
bounded by d(m h^(-gamma) + e h^eta), under m <= n^1.05, e >= n,
h = ceil(log2 n), d <= n^o(1). Theorem 2.2 bounds list-distinctness volume
uniformly for 1 <= t <= 2^w. The contradiction uses fixed n and a fixed
number of compressions with 0 < eta < sigma. It is not a generally
available data compressor, or an unconditional tensor compression method.

With x_j = m_j/(t_j n), the recurrence is x_(j+1) <= a x_j + b,
a = h^(-gamma), b = h^eta. For nonnegative a,b and fixed h,
induction yields x_j <= a^j x_0 + b sum_(i=0)^(j-1) a^i. Composition
of affine maps (A,B,D) acts as x -> (A x+B)/D:
(A,B,D) after (C,E,F) = (AC, AE+BF, DF).
Associativity follows by multiplication of homogeneous triangular
2x2 matrices. Thus repeated cubing and ternary digits compute the
bound in O(log_3 j) compositions (not a bit-complexity bound).
This is an exact rational surrogate for the scalar recurrence, not
a reproduction of the tensor existence theorem. The finite test uses
small rational a and b, not inferred values of gamma or eta.
If a,b vary, a frozen fixed-map jump is invalid unless composition
accounts for each change. No claim about arbitrary state updates.

## Independent external proof replay

[Weis, November 25, 2026](https://github.com/danielweis/list-distinctness-circuits/tree/eea4c995b8693f510be51cb685765864863046fb)
reports Lean 4.34.1 verification and only standard Lean axioms for the
upstream ManyList and circuit statements. We pin both commits and
replay in an isolated research CI job. Upstream status is reported,
not our accepted theorem until the new job succeeds. The formal circuit
lower bounds are superlinear; the stronger exponent in the prose
is not automatically a formalized quantitative constant. No P=NP,
P=BQP, physical mass gap, or unconditional jump-speed claim follows.

Local scalar test: rustc +1.81.0 --edition=2021 --test rust/tensor_affine_bound.rs -o /tmp/affine-bound && /tmp/affine-bound
