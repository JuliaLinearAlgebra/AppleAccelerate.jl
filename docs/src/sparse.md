# Sparse Linear Algebra (libSparse)

AppleAccelerate wraps Apple's [Sparse Solvers](https://developer.apple.com/documentation/accelerate/sparse_solvers) library for sparse matrix operations and direct solvers.

```@setup sparse
using AppleAccelerate, SparseArrays, LinearAlgebra
```

## Quick start: straight from a `SparseMatrixCSC`

[`factor`](@ref AppleAccelerate.factor) and [`solve`](@ref AppleAccelerate.solve)
take a plain `SparseMatrixCSC` — any index type, any numeric element type — so
there is nothing to wrap or convert by hand:

```@example sparse
S = sprandn(200, 200, 0.02); S = S * S' + 200I      # symmetric positive-definite
b = randn(200)

x = AppleAccelerate.solve(S, b)                     # one-shot direct solve

f = AppleAccelerate.factor(S)                       # keep the factorization …
x = AppleAccelerate.solve(f, b)                     # … and reuse it (also `f \ b`)

g = AppleAccelerate.factor(S, :ldlt)                # pick the kind: :cholesky, :ldlt, :lu, :qr
AppleAccelerate.inertia(g)                          # pivot signs of the LDLᵀ
```

`factor(S)` picks Cholesky for a Hermitian matrix, LU for a square one (macOS
15.5+) and QR otherwise. Like `factorize`, `factor` and `solve` test a
`SparseMatrixCSC` for symmetry (but not for triangular structure), and for Cholesky
and LDLᵀ store a symmetric (Hermitian) one as its lower triangle. They also take a
`Symmetric` or `Hermitian` wrapper, e.g. `factor(Symmetric(L, :L), :ldlt)` for the
lower triangle `L` of a symmetric matrix, stored as that triangle without testing
the values. Element types other than `Float32`/`Float64`/`ComplexF32`/
`ComplexF64` are converted to `Float64`/`ComplexF64`, and `solve` promotes the
matrix and right-hand side to a common type.

!!! note "Why `factor`, and not `cholesky(S)`?"
    `AppleAccelerate.cholesky` *is* `LinearAlgebra.cholesky` (likewise `lu`, `qr`,
    `ldlt`, `factorize`). A `SparseMatrixCSC` method on those would be type piracy:
    it would replace SuiteSparse for every package in the session. `factor` and
    `solve` are AppleAccelerate's own functions, so they can accept a
    `SparseMatrixCSC` without changing what anything else does. The `LinearAlgebra`
    spellings remain available for the package's own `AASparseMatrix` type (see
    [Factorization conveniences](@ref)).

## AASparseMatrix

A wrapper around Apple's [`SparseMatrix`](https://developer.apple.com/documentation/accelerate/sparsematrix_double) format. Construct it either from Julia's `SparseMatrixCSC` or directly from coordinate (COO) triplets.

```@example sparse
using AppleAccelerate, SparseArrays
import AppleAccelerate: AASparseMatrix, muladd!

A_jl = sprandn(100, 100, 0.05)
A = AASparseMatrix(A_jl)

x = randn(100)
y = A * x  # Sparse matrix-vector multiply
nothing # hide
```

You can also build straight from coordinate (COO) triplets with 1-based indices,
like `SparseArrays.sparse(I, J, V, m, n)` (duplicate coordinates are summed):

```jldoctest; setup = :(using AppleAccelerate, SparseArrays)
julia> rows = [1, 2, 3, 1]; cols = [1, 2, 3, 3]; vals = [10.0, 20.0, 30.0, 5.0];

julia> B = AppleAccelerate.AASparseMatrix(rows, cols, vals, 3, 3)
3×3 AppleAccelerate.AASparseMatrix{Float64}:
 10.0    ⋅    5.0
   ⋅   20.0    ⋅
   ⋅     ⋅   30.0

julia> SparseMatrixCSC(B) == sparse(rows, cols, vals, 3, 3)
true
```

The `SparseMatrixCSC` constructor stores the matrix as it is, without testing it
for structure; pass `attributes` (e.g. `ATT_TRI_LOWER`) to set it. The COO
constructor uses Accelerate's `SparseConvertFromCoordinate` and accepts
`Float32`/`Float64` and (macOS 15.5+) `ComplexF32`/`ComplexF64` values.

A symmetric or Hermitian matrix, which Cholesky and LDLᵀ need, is given by one
triangle, wrapped in `Symmetric` or `Hermitian`: `AASparseMatrix(Symmetric(S, :L))`
(or `:U`) stores only that triangle of `S`, with the symmetric (Hermitian)
attributes, without testing `S` for symmetry, so the lower triangle of a symmetric
matrix can be wrapped as is. As in `Symmetric`,
the other triangle of `S` is ignored, and as in `Hermitian`, so is the imaginary part
of a Hermitian matrix's diagonal.

```@example sparse
using LinearAlgebra

L = tril(sprandn(100, 100, 0.05) + 10I)     # the lower triangle of a symmetric matrix
A = AASparseMatrix(Symmetric(L, :L))
F = AppleAccelerate.factor(A, :ldlt)
nothing # hide
```

!!! note
    libSparse's LU and `CholeskyAtA` factorizations do not read one-triangle symmetric
    storage correctly, so they throw an `ArgumentError` for it: use Cholesky, LDLᵀ or
    QR for such matrices (`factor(A)` picks Cholesky or LDLᵀ), or wrap the matrix
    without `Symmetric` to store both triangles.

!!! compat "AppleAccelerate 0.9"
    Until 0.9, `AASparseMatrix(::SparseMatrixCSC)` tested the matrix and stored a
    symmetric (Hermitian) one as its lower triangle, and tagged a triangular one.
    Wrap it in `Symmetric` or `Hermitian` instead. For a symmetric `S`, this means
    that `factor(AASparseMatrix(S))` now picks LU rather than Cholesky,
    `cholesky`/`ldlt` of `AASparseMatrix(S)` throw, and
    `issymmetric(AASparseMatrix(S))` is `false`; `factor(S)` and `solve(S, b)` on the
    `SparseMatrixCSC` still test the values. LU and `CholeskyAtA` now throw on a
    matrix stored as one triangle, which they solved wrongly.

### Matrix operations

| Function | Description |
|----------|-------------|
| [`AASparseMatrix`](@ref AppleAccelerate.AASparseMatrix) | Construct from a `SparseMatrixCSC` or from COO triplets `(I, J, V, m, n)` |
| `A * x` | Sparse matrix-vector or matrix-matrix multiply |
| `alpha * A * x` | Scaled sparse multiply |
| [`muladd!`](@ref AppleAccelerate.muladd!) | Multiply-add: `y += A * x` or `y += alpha * A * x` |
| `mul!(y, A, x)` / `mul!(y, A, x, α, β)` | Non-allocating `y = A*x` / `y = α*A*x + β*y` (`LinearAlgebra.mul!`) |
| `transpose(A)` | Transpose (sets flag, no copy) |
| `adjoint(A)` / `A'` | Conjugate transpose (complex; equals `transpose` for real) |

`x` and `y` may be vectors or dense matrices, so the same calls give sparse ×
dense-matrix products (one libSparse call for all columns). `mul!` makes an
`AASparseMatrix` usable as the operator in iterative methods written against
`LinearAlgebra.mul!`:

```@example sparse
using LinearAlgebra: mul!
X = randn(100, 4); Y = similar(X)
mul!(Y, A, X)                 # Y = A*X, no allocation
mul!(Y, A, X, 2.0, 0.5)       # Y = 2*A*X + 0.5*Y
mul!(Y, transpose(A), X)      # transpose/adjoint are flags, not copies
nothing # hide
```

### Query functions

| Function | Description |
|----------|-------------|
| `size(A)` | Matrix dimensions |
| `eltype(A)` | Element type |
| `issymmetric(A)` | Check if symmetric |
| `istriu(A)` | Check if upper triangular |
| `istril(A)` | Check if lower triangular |
| `A[i, j]` | Element access |
| `nonzeros(A)` | The stored values (no copy) |
| `SparseMatrixCSC(A)` | The matrix as a `SparseMatrixCSC` (copies) |
| `Matrix(A)`, `Array(A)` | The matrix as a dense `Matrix` (copies) |

An `AASparseMatrix` is the storage that libSparse factorizes, not an `AbstractMatrix`.
Besides the functions above, it supports products (`*`, `mul!`, `muladd!`),
`transpose` and `adjoint`. For anything else (comparisons,
slices, arithmetic, reductions), convert it with `SparseMatrixCSC(A)` or `Matrix(A)`.

## Complex-valued matrices

The **entire** sparse surface accepts `ComplexF32`/`ComplexF64` in addition to
`Float32`/`Float64` (complex requires **macOS 15.5+**): the `SparseMatrixCSC` and
COO constructors, direct factorizations (Cholesky/LDLᵀ/LU/QR), `solve`/`solve!`/
`ldiv!`, `refactor!`, `SparseMultiply`/`muladd!`, transpose/adjoint, the iterative
solvers (`:cg`/`:gmres`/`:lsmr`) with preconditioners, sub-factor extraction, the
preallocated-workspace solve, partial-LU update, and introspection.

Complex matrices differ from real ones in two ways:

  - **Cholesky and CG use the Hermitian path.** For a complex matrix, `cholesky(A)`
    and `solve(A, b; method = :cg)` require `A` to be **Hermitian** positive-definite
    (`A == A'`), and dispatch to libSparse's Hermitian factorization — not the
    (complex-)symmetric one. Wrap a `SparseMatrixCSC{Complex}` in `Hermitian` to store
    it as Hermitian: `AASparseMatrix(Hermitian(S, :L))`.
  - **`adjoint` (`A'`) and `transpose` are distinct.** `adjoint` conjugates as well as
    transposes; both are attribute-flag views that share the underlying CSC data.

```@example sparse_complex
using AppleAccelerate, SparseArrays, LinearAlgebra
import AppleAccelerate: AASparseMatrix, cholesky, solve

M = sprandn(ComplexF64, 60, 60, 0.05)
H = AASparseMatrix(Hermitian(M * M' + 60I, :L))     # Hermitian positive-definite
b = randn(ComplexF64, 60)
x = solve(cholesky(H), b)                            # Hermitian Cholesky
@assert x ≈ Matrix(H) \ b
nothing # hide
```

## AAFactorization

Wraps Apple's [`SparseOpaqueFactorization`](https://developer.apple.com/documentation/accelerate/sparseopaquefactorization_double).
Lazy factorization wrapper: the factorization is computed on the first call to `solve`
or by explicitly calling `factor!`.

```@example sparse
import AppleAccelerate: AAFactorization, solve, solve!, factor!

A = sprandn(100, 100, 0.1) + 20I
f = AAFactorization(A)

# Factorization computed lazily on first solve
b = randn(100)
x = solve(f, b)

# Or explicitly
factor!(f)
x = solve(f, b)
nothing # hide
```

### Factorization types

| Type | Use case |
|------|----------|
| `SparseFactorizationQR` | Default for non-symmetric matrices |
| `SparseFactorizationCholesky` | Default for symmetric positive definite |
| `SparseFactorizationLDLT` | Symmetric indefinite (default LDLT) |
| `SparseFactorizationLDLTUnpivoted` | Symmetric indefinite, no pivoting |
| `SparseFactorizationLDLTSBK` | Symmetric indefinite, Bunch-Kaufman |
| `SparseFactorizationLDLTTPP` | Symmetric indefinite, threshold partial pivoting |
| `SparseFactorizationCholeskyAtA` | Cholesky of A'A (for least squares) |

### Solve functions

| Function | Description |
|----------|-------------|
| [`factor`](@ref AppleAccelerate.factor)`(A, kind = :auto)` | Factorize a `SparseMatrixCSC` or `AASparseMatrix` now; returns an `AAFactorization` |
| `solve(A, b)` | One-shot direct solve from a `SparseMatrixCSC` or `AASparseMatrix` |
| [`AAFactorization`](@ref AppleAccelerate.AAFactorization) | Lazy factorization wrapper |
| `solve(f, b)` | Solve `Ax = b`, returns new vector/matrix |
| `solve!(f, xb)` | Solve in-place (`xb` is overwritten with solution) |
| `f \ b` | Equivalent to `solve(f, b)` |
| `ldiv!(f, xb)` | Equivalent to `solve!(f, xb)` |
| `ldiv!(x, f, b)` | Solve `Ax = b`, store result in `x` |
| `transpose(f) \ b`, `f' \ b` | Solve `Aᵀx = b` or `Aᴴx = b` with the factorization of `A`; also `ldiv!` |
| `size(f)` | The size of the system `f` solves: `A`'s, or `AᵀA`'s for CholeskyAtA |
| `factor!(f)` | Explicitly compute the factorization |
| `factor!(f, type)` | Compute factorization with specific type |
| `is_factored(f)` | Whether `f` has been factorized |
| `has_inertia(kind)` | Whether [`inertia`](@ref AppleAccelerate.inertia) applies to a factorization of that kind |
| `factorize(A::AASparseMatrix)` | Create an `AAFactorization` from a sparse matrix |

### Factorization options

`factor`, `factor!` and `refactor!` take keyword options, which are stored on the
`AAFactorization` and used again by later calls:

| Keyword | Values |
|---------|--------|
| `order` | `SparseOrderDefault`, `SparseOrderAMD`, `SparseOrderMetis`, `SparseOrderCOLAMD` |
| `perm` | the pivot order of a Cholesky or LDLᵀ factorization, a permutation of `1:n`, in place of `order` (`factor` and `factor!` only) |
| `scaling` | `SparseScalingDefault`, `SparseScalingUser` (no scaling), `SparseScalingEquilibriationInf`; on macOS 26+, `SparseScalingHungarianScalingOnly` and, for LU, `SparseScalingHungarianScalingAndOrdering`; or a vector of real scaling factors (`n` for Cholesky and LDLᵀ, `m + n` for LU) |
| `pivot_tolerance` | relative pivot threshold, in `[0, 0.5]` (default `0.1` for `Float32`, `0.01` for `Float64`) |
| `zero_tolerance` | pivots smaller in absolute value are zero (default `eps(real(T)) * 1e-4`) |

```@example sparse
import AppleAccelerate as AA

S = sprandn(100, 100, 0.1); S = S + S' + 10I
f = AA.factor(S, :ldlt; order = AA.SparseOrderAMD, pivot_tolerance = 0.1)
AA.numeric_options(f).pivotTolerance
```

`refactor!` can change the numeric options (`scaling`, `pivot_tolerance`,
`zero_tolerance`) but not the ordering, which belongs to the symbolic factorization
(nor `SparseScalingHungarianScalingAndOrdering`, which also orders the matrix).
`factor!` on a factorization that is already computed does nothing, so passing it
options throws. The `LinearAlgebra` spellings (`ldlt(A; ...)`, `ldlt!(F, A; ...)`, …)
take the same keywords.

### Failed factorizations

By default, a factorization that fails (a Cholesky factorization of a matrix that is
not positive definite, say) throws. With `check = false`, `factor`, `factor!` and
`refactor!` keep the failed factorization instead, and `issuccess` reports the
outcome. Its symbolic factorization stays valid, so `refactor!` can recompute it
once the values change, as in Newton-type iterations that regularize a matrix until
it factorizes:

```@example sparse
using LinearAlgebra
import AppleAccelerate as AA

P = spdiagm(-1 => fill(-1.0, 9), 0 => fill(4.0, 10), 1 => fill(-1.0, 9))
f = AA.factor(-P, :cholesky; check = false)
issuccess(f)            # false: -P is not positive definite
AA.refactor!(f, P)      # reuses the symbolic factorization
issuccess(f)
```

Only Cholesky (a matrix that is not positive definite), unpivoted LDLᵀ (a zero
pivot) and QR (a singular matrix) detect failure. The pivoting LDLᵀ and LU
factorizations succeed on singular matrices; for LDLᵀ, `inertia` counts the zero
pivots. Solving with a failed factorization, or calling `factor!` on it, throws;
argument errors throw regardless of `check`.

## Factorization conveniences

For matrices wrapped as an `AASparseMatrix`, the usual `LinearAlgebra`
factorization spellings build an `AAFactorization` of the requested kind:

```@example sparse
import AppleAccelerate: AASparseMatrix

A = AASparseMatrix(sprandn(100, 100, 0.1) + 20I)

F = lu(A)        # AAFactorization (LU; requires macOS 15.5+)
G = qr(A)        # QR (also works for rectangular / least-squares)
nothing # hide
```

`cholesky(A)` and `ldlt(A)` are available for matrices stored as symmetric (Hermitian),
e.g. `cholesky(AASparseMatrix(Symmetric(S, :L)))`.

!!! note "No type piracy"
    These methods dispatch on `AppleAccelerate`'s own `AASparseMatrix`, **not** on
    `SparseMatrixCSC`, so they do not override Julia's built-in
    `lu(::SparseMatrixCSC)` / `cholesky` / `qr` / `ldlt` (UMFPACK/CHOLMOD/SPQR). You
    opt in to the Accelerate solvers by wrapping your matrix in `AASparseMatrix`
    first, e.g. `lu(AASparseMatrix(A))`.

## Reusing a factorization: `refactor!`

When a matrix changes its **values but not its sparsity pattern** — the common case
in Newton iterations, implicit time stepping, and parameter sweeps —
[`refactor!`](@ref AppleAccelerate.refactor!) recomputes the numeric factorization
in place while **reusing the existing symbolic factorization** (the fill-reducing
ordering and sparsity analysis). This is substantially cheaper than building a fresh
`AAFactorization`.

```@example sparse
import AppleAccelerate: AAFactorization, refactor!, solve

P = sprandn(100, 100, 0.05) + 20I
F = AAFactorization(P)
solve(F, randn(100))             # forces the first (full) factorization

# Same sparsity pattern, new values:
P2 = copy(P); P2.nzval .*= 1.5
refactor!(F, P2)                 # reuses the symbolic factorization
x = solve(F, randn(100))
nothing # hide
```

`F` must already hold a completed factorization (call `factor!`/`solve` once first),
and `A` must have the same number of stored nonzeros as the original matrix, stored
the same way (both triangles, or the same triangle).

Pass numeric options to change them, e.g. `refactor!(F, P2; pivot_tolerance = 0.5)`
to pivot more conservatively after an inaccurate solve. libSparse's in-place
refactorization always keeps the options of the original factorization, so with new
options, or after a failed factorization, `refactor!` computes a new numeric
factorization from the existing symbolic one instead.

For LU/Cholesky/LDLᵀ factorizations you can equivalently use the `LinearAlgebra`-style
spellings that mirror how `SparseArrays` exposes symbolic reuse — `lu!(F, A)`,
`cholesky!(F, A)`, `ldlt!(F, A)`. Each requires `F` to already hold a factorization
of the matching kind and delegates to `refactor!`. QR reuse has no stdlib spelling,
so use `refactor!` directly for it.

### Updating the values in place

`nonzeros(A)` is the matrix's own value storage, in compressed-column order; for a
symmetric matrix stored as one triangle, that of the triangle, in the order of
`nonzeros(tril(S))` (or `triu`). Update it in place and call `refactor!(F)` without
a matrix, which refactorizes the matrix `F` holds — the last `AASparseMatrix` passed
to `refactor!`, if any (a `SparseMatrixCSC` passed to it is copied).

```@example sparse
using LinearAlgebra
import AppleAccelerate as AA

A = AA.AASparseMatrix(sprandn(100, 100, 0.05) + 20I)
F = AA.factor(A, :lu)
nonzeros(A) .*= 2                              # new values, same pattern
AA.refactor!(F)
nothing # hide
```

## Round-tripping to `SparseMatrixCSC`

An `AASparseMatrix` can be materialized back to a standard Julia `SparseMatrixCSC`.
The transpose/adjoint/symmetric/Hermitian/triangular attribute bits are honored, so
the result equals the logical matrix the wrapper represents:

```@example sparse
A = AASparseMatrix(sprandn(50, 50, 0.1))
B = SparseMatrixCSC(A)
@assert B ≈ SparseMatrixCSC(A)   # round-trips the logical matrix
nothing # hide
```

## Iterative solvers (CG / GMRES / LSMR)

Krylov iterative solvers are available through `solve` with a `method` keyword
(the default, `method = :direct`, factorizes instead), dispatching on
`AASparseMatrix` or a `SparseMatrixCSC` directly. Choose `:cg`
for symmetric positive-definite systems, `:gmres` for square non-symmetric or
indefinite systems, and `:lsmr` for rectangular or singular least-squares systems.

```@example sparse
import AppleAccelerate: AASparseMatrix, solve

M = sprandn(200, 200, 0.02)
A = AASparseMatrix(M * M' + 200I)    # SPD
b = randn(200)
x = solve(A, b; method = :cg, rtol = 1e-10)
nothing # hide
```

`atol`/`rtol` set the convergence tolerances (0 selects the library default),
`maxiter` caps iterations (0 → 100). GMRES accepts `variant`
(`:dqgmres`/`:gmres`/`:fgmres`) and `nvec`; LSMR accepts `lambda` (Tikhonov
damping) and `nvec`.

### Preconditioners

Pass `preconditioner = :diagonal` or `:diagscaling` to `solve`, or build a reusable
[`AAPreconditioner`](@ref AppleAccelerate.AAPreconditioner) handle:

```@example sparse
import AppleAccelerate: AASparseMatrix, AAPreconditioner, solve

A = AASparseMatrix(let M = sprandn(200, 200, 0.02); M * M' + 200I end)
P = AAPreconditioner(A; kind = :diagonal)
x = solve(A, randn(200); method = :cg, preconditioner = P, rtol = 1e-10)
nothing # hide
```

## Preallocated / thread-safe solve workspace

For repeated or concurrent solves that reuse a factorization, a `solve!` overload
takes a caller-owned scratch buffer sized with
[`solve_workspace_size`](@ref AppleAccelerate.solve_workspace_size), avoiding the
per-call internal allocation. Each concurrent thread must use its own workspace and
its own solution buffer. The factorization must be computed first (with `factor!`),
so that concurrent solves only read it. Concurrent solves with one QR factorization
give wrong results in libSparse, so the wrapper serializes them (default and workspace
solves alike); the other kinds solve concurrently.

```@example sparse
import AppleAccelerate: AAFactorization, factor!, solve!, solve_workspace_size

f = AAFactorization(sprandn(100, 100, 0.1) + 20I)
factor!(f)
ws = Vector{UInt8}(undef, solve_workspace_size(f, 1))
b = randn(100); x = similar(b)
solve!(f, b, x, ws)
nothing # hide
```

## Threads

libSparse is multithreaded: factorizations and products run on several cores by
default, so results may differ in the last bits from one run to the next, as Apple
[documents](https://developer.apple.com/documentation/accelerate/sparse-solvers-library).
As of macOS 26.6, neither `BLAS.set_num_threads` nor
[`set_num_threads`](@ref AppleAccelerate.set_num_threads) changes this. The environment variable `VECLIB_MAXIMUM_THREADS` caps the threads of
libSparse and of Accelerate's BLAS; `VECLIB_MAXIMUM_THREADS=1` gives single-threaded,
reproducible results. As of macOS 26.6, Accelerate reads it once, so set it before the first sparse or BLAS
computation, in the shell or in `ENV` before `using AppleAccelerate`. Changing it later
may apply to some operations and not others.

## Sub-factor extraction (Q, R, L, D, P)

Individual factors of a factorization can be extracted with
[`subfactor`](@ref AppleAccelerate.subfactor) and applied with `*` (multiply) or
`\` (solve). For example, from a QR factorization, `R` is upper-triangular and `Q`
is orthogonal:

```@example sparse
import AppleAccelerate: AAFactorization, factor!, subfactor,
                        SparseFactorizationQR, SparseSubfactorR, SparseSubfactorQ

A = sprandn(40, 15, 0.3)
f = AAFactorization(A)
factor!(f, SparseFactorizationQR)
R = subfactor(f, SparseSubfactorR)   # 15×15 upper-triangular
Q = subfactor(f, SparseSubfactorQ)   # 40×15 orthogonal
y = randn(15)
@assert R * (R \ y) ≈ y
nothing # hide
```

## Partial LU update

For a **pivotless** LU factorization, [`update_partial_lu!`](@ref AppleAccelerate.update_partial_lu!)
applies a partial refactorization when only a few entries change — recomputing only
the L/U values a from-scratch LU would alter (requires macOS 15.5+). Distinct from
`refactor!`, which recomputes the entire numeric factorization.

## Introspection

[`numeric_options`](@ref AppleAccelerate.numeric_options) reads back the numeric
options of the factors a factorization holds, and
[`symbolic_options`](@ref AppleAccelerate.symbolic_options) the symbolic options
libSparse recorded for it.

[`inertia`](@ref AppleAccelerate.inertia) returns the number of positive, zero and
negative pivots of an LDLᵀ factorization — the signs of the eigenvalues of the
matrix, e.g. to test definiteness or count eigenvalues below a shift:

```@example sparse
K = sprandn(100, 100, 0.05); K = K + K' + 5I         # symmetric, indefinite
AppleAccelerate.inertia(AppleAccelerate.factor(K, :ldlt))
```

libSparse has no determinant or log-determinant query (and no way to read a
factor's diagonal short of applying the sub-factor to every unit vector), so
`det`/`logdet` are not provided.

### Iterative / advanced solve functions

| Function | Description |
|----------|-------------|
| `solve(A, b; method, …)` | Iterative CG/GMRES/LSMR solve (`A` an `AASparseMatrix` or `SparseMatrixCSC`) |
| [`AAPreconditioner`](@ref AppleAccelerate.AAPreconditioner) | Diagonal / diagonal-scaling preconditioner |
| [`solve_workspace_size`](@ref AppleAccelerate.solve_workspace_size) | Bytes needed for a preallocated-workspace solve |
| `solve!(f, b, x, ws)` | Solve reusing a caller-owned workspace buffer |
| [`subfactor`](@ref AppleAccelerate.subfactor) | Extract a Q/R/L/D/P sub-factor to apply with `*` / `\` |
| [`update_partial_lu!`](@ref AppleAccelerate.update_partial_lu!) | Partial LU refactorization for a low-rank change |
| [`numeric_options`](@ref AppleAccelerate.numeric_options) | Read back numeric-factor options |
| [`symbolic_options`](@ref AppleAccelerate.symbolic_options) | Read back symbolic-factor options |
| [`inertia`](@ref AppleAccelerate.inertia) | Positive / zero / negative pivot counts of an LDLᵀ factorization |

```@docs
AppleAccelerate.AASparseMatrix
AppleAccelerate.AASparseMatrix(::AppleAccelerate._SymmetricCSC)
AppleAccelerate.AASparseMatrix(::AbstractVector{<:Integer}, ::AbstractVector{<:Integer}, ::AbstractVector{T}, ::Integer, ::Integer) where T<:AppleAccelerate.vTypes
AppleAccelerate.AAFactorization
AppleAccelerate.muladd!
AppleAccelerate.factor
AppleAccelerate.factor!
AppleAccelerate.solve
AppleAccelerate.solve!
AppleAccelerate.refactor!
AppleAccelerate.LinearAlgebra.issuccess(::AppleAccelerate.AAFactorization)
Base.size(::AppleAccelerate.AAFactorization)
AppleAccelerate.is_factored
AppleAccelerate.has_inertia
AppleAccelerate.SparseArrays.nonzeros(::AppleAccelerate.AASparseMatrix)
AppleAccelerate.Base.Matrix(::AppleAccelerate.AASparseMatrix)
AppleAccelerate.AAPreconditioner
AppleAccelerate.solve_workspace_size
AppleAccelerate.subfactor
AppleAccelerate.update_partial_lu!
AppleAccelerate.numeric_options
AppleAccelerate.symbolic_options
AppleAccelerate.inertia
```
