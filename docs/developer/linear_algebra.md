# Linear algebra

QMOMKit has no mandatory numerical backend. The few dense operations it needs
are small internal kernels under [`src/internal/`](../../src/internal/), none
of them public. The matrices are small. The conditional systems are
$n\times n$, with $n$ the node count of one coordinate. The Jacobi eigensolver
diagonalizes Jacobi matrices of size $n$ and of size $n+1$ for the hyperbolic
family, as well as the moment matrices of the realizability checks. The
tridiagonal eigensolver gives the Gauss quadrature of the Jacobi matrix of
size $N_G$ of the generalized family. At these sizes plain algorithms suffice,
although the Jacobi eigensolver below costs $O(m^4)$ for a matrix of size $m$,
the tridiagonal eigensolver about $O(m^2)$ and the solvers $O(m^3)$.
`DenseMatrix`
([`src/internal/linear_algebra.hpp`](../../src/internal/linear_algebra.hpp)) is
row-major, with bounds asserted in Debug builds.

Every kernel reports failure through a flag or status; a solution returned with
a failure is diagnostic. Every rank, singularity and convergence test is
relative to the matrix it is made on, so scaling the whole matrix by a power of
two changes no decision. The conditional Vandermonde systems and the GCQMOM
systems of CQMOM are also scaled, by powers of two, which is exact, and by
their weights, so that their decisions depend neither on the number density nor
on a change of the coordinate's unit by a power of two.

## Symmetric eigensolver

`symmetric_jacobi_eigen` in
[`src/internal/linear_algebra.cpp`](../../src/internal/linear_algebra.cpp) is
the classical Jacobi method. It diagonalizes the Jacobi matrix of the Wheeler
inversion ([QMOM](qmom.md)) and the moment matrices of the realizability
checks ([Realizability](realizability.md)).

The matrix is first scaled by the power of two that places its largest entry in
$[1,2)$. Rotation parameters are ratios of entries, so the rotations are those
of the unscaled matrix, while the stopping test becomes relative to its largest
entry. Each step annihilates the largest off-diagonal entry. The iteration
stops when that entry is at most `JacobiOptions::tolerance`, default
$\varepsilon$, or after `max_rotations` rotations, default $10n^2$, a generous
multiple of what tridiagonal and Hankel matrices need. The quadratic
convergence of the last rotations makes the machine-precision tolerance nearly
free.

An exhausted budget sets `converged = false`; Wheeler then fails with
`not_realizable` and the realizability check reports
`numerically_indeterminate`. Eigenvalues are returned in ascending order with
their eigenvectors as columns.

## Tridiagonal eigensolver

`tridiagonal_ql_eigen` in
[`src/internal/linear_algebra.cpp`](../../src/internal/linear_algebra.cpp)
computes the eigenvalues of a symmetric tridiagonal matrix, given by its
diagonal $d$ and off-diagonal $e$, and the first component of each normalized
eigenvector. The Gauss quadrature of a Jacobi matrix needs nothing else. Its
nodes are the eigenvalues and its weights are $m_0$ times the squared first
components [[Golub & Welsch, 1969](https://www.doi.org/10.1090/S0025-5718-69-99647-1)].
GQMOM computes the quadrature of its continued Jacobi matrix $J_{N_G}$ this way
([QMOM families](qmom_families.md)). The solver forms no dense matrix and
updates only the first components, so its memory grows as $m$ and its time as
about $m^2$.

Each step is an implicit QL step with the Wilkinson shift
[[Golub & Van Loan, 2013](https://www.doi.org/10.56021/9781421407944)],
carried out as a QR step on the matrix in reverse order. The QL iteration
converges first at the top of the matrix. The continued Jacobi matrices of the
gamma and lognormal continuations grow down the diagonal, so their smallest
entries lie at the top. Their smallest eigenvalues, and the first components of
the eigenvectors of these eigenvalues, therefore keep their accuracy relative
to their own size, whereas the Jacobi eigensolver is accurate only relative to
the largest entry.

The matrix is first scaled by the power of two that places its largest entry in
$[1,2)$, and the rotations are formed from ratios of entries. Scaling the
matrix by $2^p$ therefore scales every eigenvalue by exactly $2^p$ and leaves
every first component unchanged. The matrix splits where
$|e_i|\le\varepsilon\,(|d_i|+|d_{i+1}|)$, a test relative to the two diagonal
neighbors of $e_i$. The split keeps the small eigenvalues accurate relative to
their own size as long as neighboring diagonal entries differ by less than a
factor of $1/\varepsilon$. The diagonal of the continued Jacobi matrix of the
lognormal continuation grows by a factor of about $\eta^4$ per row
([Lognormal continuation](qmom_families.md#lognormal-continuation)), so
neighboring entries differ by more than $1/\varepsilon$ only for $\eta$ above
about 8000. The iteration stops after `QlOptions::max_iterations` steps on the
whole matrix, default $30m$.
Random matrices and the continued Jacobi matrices of GQMOM needed at most
$2.61m$, and matrices graded over up to 47 orders of magnitude about $m$. An
exhausted budget or a non-finite entry sets `converged = false`, and GQMOM then
fails with `not_realizable`. Eigenvalues are returned in ascending order with
the first components in the same order.

## Dense solvers

| Method | Function, file | Used by | Failure test | Tolerance |
| --- | --- | --- | --- | --- |
| Gaussian elimination, partial pivoting | `solve_dense`, [`linear_algebra.cpp`](../../src/internal/linear_algebra.cpp) | `dense` solver, condition estimate | largest pivot candidate $\le\tau\,\lVert A\rVert_\infty$ of the input matrix | $\tau$ = `singular_tolerance` |
| Björck–Pereyra | `solve_bjorck_pereyra`, [`bjorck_pereyra.cpp`](../../src/internal/bjorck_pereyra.cpp) | `bjorck_pereyra`, `automatic` | $n\,\beta\,\tau\ge1$, $\beta$ the Gautschi bound below | $\tau$ = `singular_tolerance` |
| Householder QR, column pivoting | `factorize_qr`, `solve_qr`, [`householder_qr.cpp`](../../src/internal/householder_qr.cpp) | `pivoted_qr`, GCQMOM systems | numerical rank $<n$: $\lvert R_{kk}\rvert\le10^{-14}\lvert R_{00}\rvert$ | `relative_rank_tolerance` = `1e-14`, [`householder_qr.hpp`](../../src/internal/householder_qr.hpp) |
| One-sided Jacobi SVD | `factorize_svd`, `solve_svd`, [`jacobi_svd.cpp`](../../src/internal/jacobi_svd.cpp) | `svd` | numerical rank $<n$: $\sigma_j\le10^{-14}\sigma_0$; no convergence | `SvdOptions::relative_rank_tolerance` = `1e-14`, [`jacobi_svd.hpp`](../../src/internal/jacobi_svd.hpp) |
| Truncated Moore–Penrose | `solve_svd_pseudoinverse`, [`jacobi_svd.cpp`](../../src/internal/jacobi_svd.cpp) | `moore_penrose` | no convergence; rank deficiency is truncated, not a failure | keeps $\sigma_j>\texttt{rcond}\,\sigma_0$ |

All five also fail on non-finite input or output. QR and SVD accept tall
matrices and then return the least-squares solution, without normal
equations; production systems are square. The QR and SVD rank tolerances are
their own constants and do not follow `singular_tolerance`.

`condition_estimate` returns
$\lVert A\rVert_\infty\lVert A^{-1}\rVert_\infty$, with $A^{-1}$ from
`solve_dense` on the identity, and infinity when that solve fails.
`residual_norm` returns $\lVert AX-B\rVert_F$.

### Björck–Pereyra

`solve_bjorck_pereyra` solves the transposed Vandermonde system $V^TY=B$,
$V_{i,p}=\xi_i^p$, for every column of $B$ in $O(n^2)$ operations per column
without forming $V$ [[Björck & Pereyra, 1970](https://www.doi.org/10.2307/2004623)].
Its singularity test divides the nodes by the power of two $2^e$ above
$\max_i|\xi_i|$, so $\tilde\xi_i=\xi_i/2^e\in(-1,1)$ and
$\lVert V^T\rVert_\infty\le n$, and bounds the inverse by
[[Gautschi, 1962](https://www.doi.org/10.1007/BF01386302)]

```math
\lVert V^{-T}\rVert_\infty\le\beta=\max_i\prod_{j\ne i}\frac{1+|\tilde\xi_j|}{|\tilde\xi_i-\tilde\xi_j|},
```

with equality when the nodes share a sign. The system is singular when the
estimated condition number $n\beta$ reaches $1/\tau$. The estimate is unchanged
by a change of unit by a power of two and moves by less than a factor
$2^{n-1}$ under any other; it covers clusters of close nodes as well as a single
close pair, and is infinite for coincident nodes.

### Jacobi SVD

`factorize_svd` scales the matrix by a power of two, then sweeps cyclically over
column pairs. Columns $a_p$ and $a_q$ count as orthogonal when
$|a_p^Ta_q|\le\tau_J\lVert a_p\rVert_2\lVert a_q\rVert_2$, with the products
accumulated in `long double`. Defaults are
$\tau_J=\max(10^{-14},\,10\,\varepsilon\max(m,n))$ and $\max(32,8n)$ sweeps.
Singular values come back in descending order. `solve_svd` refuses a
rank-deficient or unconverged factorization; `solve_svd_pseudoinverse` accepts a
converged rank-deficient one and zeroes the discarded directions.

## Conditional Vandermonde systems

At a CQMOM branch with parent nodes $\xi_i$ and weights $w_i$, $i<n$, the branch
moments of parent orders $p<n$ determine the conditional moments $C_{i,q}$ of
the remaining coordinates at each parent node ([CQMOM](cqmom.md)):

```math
M_{p,q}=\sum_{i=0}^{n-1}w_i\,\xi_i^p\,C_{i,q},
\qquad\text{i.e.}\qquad
AC=M,\quad A=V^T\mathrm{diag}(w),\quad A_{p,i}=w_i\,\xi_i^p .
```

Each column $q$ is one moment of the remaining coordinates; all columns are
solved together. `solve_conditional_vandermonde_system` in
[`src/internal/vandermonde.cpp`](../../src/internal/vandermonde.cpp) solves the
system; `reconstruct_child_slices` in
[`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) builds
$M$ and calls it. A branch of a `generalized` coordinate that holds a
continued GQMOM quadrature solves a [GCQMOM system](#gcqmom-systems) instead.

### Weights and node scale

No solver sees $A$ as given. Before any solve, a weight with
$|w_i|\le\tau\max_j|w_j|$ fails the system as singular; the test is relative
to the largest weight and applies to every solver. The direct solvers
(`dense`, `pivoted_qr`, `svd`, `moore_penrose`) use the factorization

```math
A=S\,\tilde V^T D,\qquad S=\mathrm{diag}(2^{ep}),\qquad D=\mathrm{diag}(w),
```

with $2^e$ the power of two above $\max_i|\xi_i|$ and $\tilde V$ the Vandermonde
matrix of $\xi_i/2^e$. They solve $\tilde V^TY=S^{-1}M$ and return $C=D^{-1}Y$.
$\tilde V^T$ has a first row of ones and entries in $[-1,1]$, so its pivot, rank
and truncation decisions depend neither on the number density nor on a change
of unit by a power of two.
Björck–Pereyra solves $V^TY=M$ on the unscaled nodes, since its singularity test
scales them itself, and also returns $C=D^{-1}Y$. A non-finite $C$ is a failure.
The Moore–Penrose solution is minimum-norm in $Y$, not in $C$.

### Solver selection

`VandermondeSolver`
([`include/qmomkit/vandermonde_solver.hpp`](../../include/qmomkit/vandermonde_solver.hpp))
is set by `CqmomCase::vandermonde_solver` or `[vandermonde] solver`
([Reference](../user/8_reference.md#cqmom-and-vandermonde)). `automatic`,
the default, always selects `bjorck_pereyra`, the only solver that uses the
Vandermonde structure. Every
explicit choice runs that solver alone. The requested and selected solvers are
recorded in the branch diagnostics.

A solve that fails is reported: the branch gets
`ConditionalMomentStatus::singular_system` and the reconstruction
`CqmomStatus::conditional_moment_failed`. QMOMKit never retries with another
solver, regularizes, or substitutes a pseudoinverse. Truncation happens only
when `moore_penrose` is selected, where a rank-deficient system, for example
two coincident parent nodes, succeeds with the truncated solution.

### Tolerances

| Option | Default | Defined in | Effect |
| --- | --- | --- | --- |
| `singular_tolerance` | `1e-14` | `ConditionalMomentOptions` | Weight test, dense pivot test, Björck–Pereyra bound, condition estimate. |
| `conditioning_warning_threshold` | `1e12` | `ConditionalMomentOptions` | Sets `conditioning_warning` when the condition estimate exceeds it. |
| `moore_penrose_rcond` | `1e-14` | `ConditionalMomentOptions` | Truncation of `moore_penrose`; `[vandermonde] rcond`. |

`ConditionalMomentOptions` is defined in
[`include/qmomkit/conditional_moments.hpp`](../../include/qmomkit/conditional_moments.hpp)
and set through `CqmomCase::conditional_options`; only `rcond` is a `.qmom`
key. `singular_tolerance` and `conditioning_warning_threshold` must be finite
and positive, `rcond` in $[0,1)$; otherwise the case is invalid input.

### Diagnostics

At `CqmomDiagnosticLevel::detailed`,
`CqmomDiagnostics::conditional_moment_diagnostics` describes a successful solve
on the system the solvers decide on, $\tilde V^TY=S^{-1}M$ with $Y=DC$, whatever
solver ran:

- `condition_estimate` is the condition estimate of $\tilde V^T$;
- `residual_norm` is the relative residual
  $\lVert\tilde V^TY-S^{-1}M\rVert_F/\max\bigl(\lVert\tilde V^T\rVert_\infty\lVert Y\rVert_\infty,\lVert S^{-1}M\rVert_\infty\bigr)$;
- `conditioning_warning` is set when the estimate exceeds the threshold.

Neither value depends on the number density, nor on a change of the parent
coordinate's unit by a power of two; another change of unit moves the estimate
by less than a factor $2^{n-1}$. The estimate costs a full inverse, and none of
the three changes the result. No solver checks its residual: a solve fails only
by its own test in the table above. `make_conditional_vandermonde_matrix`,
which forms $A$ explicitly as an independent reference, lives with the tests in
[`tests/conditional_vandermonde_matrix.hpp`](../../tests/conditional_vandermonde_matrix.hpp).

## GCQMOM systems

A branch of a `generalized` coordinate that holds $N_G$ nodes $\xi_\alpha$ with
weights $w_\alpha$, continued from a classical quadrature with the nodes
$\hat\xi_1<\cdots<\hat\xi_k$, conditions its children through one row
$\Phi_\beta$ of child moments per classical node
([QMOM families](qmom_families.md#children-of-a-generalized-coordinate)). With
the hat functions $f_\beta$ of the classical nodes, the rows solve

```math
A\Phi=M,\qquad A_{p\beta}=\sum_{\alpha=1}^{N_G}w_\alpha\,\xi_\alpha^p\,f_\beta(\xi_\alpha),\qquad p<k,
```

for all columns of $M$ together. `solve_gcqmom_system` in
[`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) forms $A$,
solves the system and interpolates the children from the rows. It uses the
factorization

```math
A=S\,\tilde A\,D,\qquad S=\mathrm{diag}(2^{ep}),\qquad D=\mathrm{diag}(A_{0\beta}),
```

with $2^e$ the power of two above $\max_\beta|\hat\xi_\beta|$, solves
$\tilde AY=S^{-1}M$ and returns $\Phi=D^{-1}Y$. The first entry $A_{0\beta}$ of
a column is the weight of the GQMOM nodes that hat function $\beta$ carries, so
the first row of $\tilde A$ holds ones, and the other entries of column $\beta$
are averages of $(\xi_\alpha/2^e)^p$ weighted by $w_\alpha f_\beta(\xi_\alpha)$.
Every hat function other than the outer two is zero beyond its neighboring
classical nodes, so its column has entries in $[-1,1]$. Only the two outer
columns, which also take the GQMOM nodes beyond the classical abscissas, can
exceed one in magnitude. Scaling by the GQMOM nodes instead, as a Vandermonde
system is scaled by its nodes, would make every row $p\ge1$ small when some
nodes lie far beyond the classical abscissas, as a continuation such as the
lognormal one can place them with tiny weights, and the QR could then find the
matrix rank-deficient. A unit test with continued nodes up to
$3.3\times10^8$ and weights down to $10^{-134}$ checks that such a branch
conditions its children by the GCQMOM solve and that the terminal nodes
reproduce the moments of the layout.

A change of the number density by a power of two scales $M$, $D$ and $Y$
exactly and leaves $\tilde A$ unchanged. A change of the parent coordinate's
unit by a power of two changes $e$ and leaves $\tilde A$ and $S^{-1}M$
unchanged. The rank decision therefore depends on neither, and
[`power_of_two_scaling.cpp`](../../tests/verification/cqmom/power_of_two_scaling.cpp)
checks that the results of a generalized parent scale bit for bit.

The system is singular, `ConditionalMomentStatus::singular_system` with the
message `Branch-local GCQMOM system is singular.`, when a column of $A$ is zero
because no GQMOM node reaches its hat function, or when the pivoted QR fails on
$\tilde A$ by its test in [Dense solvers](#dense-solvers). Unlike a Vandermonde
system, the GCQMOM system tests no weight against the largest one. It always
uses the pivoted QR, which `vandermonde_solver` does not change, and the branch
diagnostics record the requested solver and `pivoted_qr` as the selected one.
A failed solve is reported and never retried, as for a Vandermonde system.

At `CqmomDiagnosticLevel::detailed`, `condition_estimate` is the condition
estimate of $\tilde A$, `residual_norm` is the relative residual
$\lVert\tilde AY-S^{-1}M\rVert_F/\max\bigl(\lVert\tilde A\rVert_\infty\lVert Y\rVert_\infty,\lVert S^{-1}M\rVert_\infty\bigr)$,
and `conditioning_warning` is set when the estimate exceeds the threshold.
Neither value depends on the number density, nor on a change of the parent
coordinate's unit by a power of two. Of `ConditionalMomentOptions`, the GCQMOM
system reads only `singular_tolerance`, for the condition estimate, and
`conditioning_warning_threshold`.
