# Benchmarks

All benchmarks except the sparse tables (see their note) were run on an Apple M2 Max, macOS 26, single-threaded, with Julia 1.12.6 and AppleAccelerate.jl v0.8.0 master (all tables re-measured July 2026). Times are the minimum of 5 trials.

Single-threaded execution is used to compare **kernel quality** on a level footing. This is *not* representative of how OpenBLAS is normally deployed — OpenBLAS scales GEMM across CPU cores, whereas Accelerate offloads large GEMM to a shared SME co-processor that a single thread already saturates. See the GEMM note below for a multi-threaded comparison.

## How these benchmarks are generated

Every table on this page is produced by the scripts in
[`test/bench/`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/tree/master/test/bench),
driven by
[`run_benchmarks.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/run_benchmarks.jl):

```
julia --project=test/bench test/bench/run_benchmarks.jl          # all suites
julia --project=test/bench test/bench/run_benchmarks.jl dense    # one suite
```

Each suite runs in its own fresh Julia process so that the OpenBLAS/SuiteSparse
baselines are measured *before* AppleAccelerate is loaded (loading it forwards
BLAS/LAPACK through libblastrampoline for the rest of the process). The tables
on this page were produced by running the suites **one at a time** so no two
benchmarks compete for the machine. All suites default to a single thread; the
dense suite additionally honors a `BENCH_THREADS` environment variable for
thread-scaling sweeps like the GEMM table below:

```
BENCH_THREADS=4 julia --project=test/bench test/bench/run_benchmarks.jl dense
```

## Checking for regressions before a release

The tables below compare Accelerate with other libraries. A separate
[BenchmarkTools](https://github.com/JuliaCI/BenchmarkTools.jl) suite,
[`benchmark/benchmarks.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/benchmark/benchmarks.jl),
answers a different question — *did AppleAccelerate itself get slower since the last
release?* It defines the conventional `SUITE` over a subset of the same workloads (array
ops, dense LA through LBT, FFT, sparse), measuring only the AppleAccelerate side.
[`benchmark/compare.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/benchmark/compare.jl)
runs it against two git revisions, each in its own process and environment, and prints a
BenchmarkTools `judge` of the minimum times:

```
julia --project=benchmark benchmark/compare.jl v0.8.0          # last release vs HEAD
julia --project=benchmark benchmark/compare.jl v0.8.0 my-branch
```

It exits non-zero if any benchmark regressed by more than the tolerance (10% by default;
set `TOLERANCE=0.05` to tighten, `BENCH_SECONDS` to change the per-benchmark budget). Only
committed code is measured. This is a manual pre-release step, not a CI job: shared CI
runners are too noisy to time a co-processor, so run it on an otherwise idle Mac and
re-run any flagged benchmark before believing it.

## Array Operations

Performance comparison of vDSP array operations vs Julia Base equivalents (`map(Base.f, X)` for unary, `@simd` loops for binary/compound). Source: [`bench_array.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_array.jl).

### Unary Math Functions

Transcendental functions show the biggest gains — vDSP is 7–19× faster for `sin`/`cos` on Float32:

| Op | Type | N | vDSP (μs) | Julia (μs) | Speedup |
|----|------|---|-----------|------------|---------|
| exp | Float64 | 100,000 | 142 | 343 | 2.4× |
| log | Float64 | 100,000 | 183 | 492 | 2.7× |
| sin | Float64 | 100,000 | 106 | 733 | 6.9× |
| cos | Float64 | 100,000 | 113 | 756 | 6.7× |
| sqrt | Float64 | 100,000 | 29 | 59 | 2.0× |
| exp | Float32 | 100,000 | 42 | 327 | 7.7× |
| log | Float32 | 100,000 | 56 | 381 | 6.8× |
| sin | Float32 | 100,000 | 38 | 706 | 18.7× |
| cos | Float32 | 100,000 | 38 | 719 | 18.8× |
| sqrt | Float32 | 100,000 | 28 | 69 | 2.5× |

### Reductions

`sum`/`maximum`/`minimum` are 1.0–1.2× faster. Note: `dot` is slower via vDSP because Julia's `LinearAlgebra.dot` already uses the Accelerate-forwarded BLAS:

| Op | Type | N | vDSP (μs) | Julia (μs) | Speedup |
|----|------|---|-----------|------------|---------|
| sum | Float64 | 1,000,000 | 93 | 104 | 1.1× |
| maximum | Float64 | 1,000,000 | 91 | 95 | 1.0× |
| minimum | Float64 | 1,000,000 | 90 | 95 | 1.1× |
| sum | Float32 | 1,000,000 | 44 | 54 | 1.2× |
| maximum | Float32 | 1,000,000 | 44 | 50 | 1.1× |
| minimum | Float32 | 1,000,000 | 43 | 48 | 1.1× |

### Binary Element-wise Ops

Addition and multiplication are memory-bandwidth-bound, so results hover near parity; these ops are noisy run-to-run, with Float32 `vmul` keeping a modest edge while `vadd` lands around parity:

| Op | Type | N | vDSP (μs) | Julia (μs) | Speedup |
|----|------|---|-----------|------------|---------|
| vadd | Float64 | 1,000,000 | 252 | 247 | 1.0× slower |
| vmul | Float64 | 1,000,000 | 253 | 240 | 1.1× slower |
| vadd | Float32 | 1,000,000 | 128 | 117 | 1.1× slower |
| vmul | Float32 | 1,000,000 | 76 | 116 | 1.5× |

!!! note "Benchmark environment"
    Julia reference uses `map(Base.f, X)` for unary ops and `@inbounds @simd` loops for binary/compound ops. Source: [`bench_array.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_array.jl).

## Dense Linear Algebra

Performance comparison of Apple Accelerate vs OpenBLAS. The dense benchmark script loads OpenBLAS first, then switches to Accelerate via LBT, so both are measured in the same process. Source: [`bench_dense.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_dense.jl).

### GEMM (`mul!`) — GFLOPS (higher is better)

Single-threaded, Accelerate is roughly 6–13× faster for matrix multiply at moderate-to-large sizes, with the largest gains for Float32:

| Type | N | OpenBLAS | Accelerate | Speedup |
|------|---|----------|------------|---------|
| Float64 | 64 | 22 | 237 | 10.8× |
| Float64 | 256 | 45 | 352 | 7.9× |
| Float64 | 1,024 | 51 | 356 | 7.0× |
| Float64 | 4,096 | 53 | 303 | 5.8× |
| Float32 | 64 | 91 | 434 | 4.8× |
| Float32 | 256 | 103 | 1,213 | 11.8× |
| Float32 | 1,024 | 105 | 1,381 | 13.2× |
| Float32 | 4,096 | 104 | 1,150 | 11.0× |

!!! warning "These are single-threaded numbers — read this before comparing"
    The table above pins **both** libraries to a single thread (`BLAS.set_num_threads(1)`),
    which is *not* how OpenBLAS is normally used and understates it substantially.

    The two libraries use different execution units on Apple Silicon:

    - **OpenBLAS** runs GEMM on the CPU's P-cores (NEON), and **scales with thread count**.
    - **Accelerate** dispatches large GEMM to the **SME/AMX matrix co-processor** — a
      dedicated unit shared *per core cluster*. This is a CPU-side co-processor, **not** the
      GPU (Apple GPUs do not natively support Float64, and
      [Apple documents Accelerate as CPU-based](https://developer.apple.com/documentation/accelerate#overview)).
      Because each unit is shared and a single thread on
      that cluster already saturates it, Accelerate GEMM throughput scales only with the
      number of co-processors (i.e. the number of core clusters), **not** with
      `BLAS.set_num_threads` beyond that.

    Measured on this page's reference machine, an **Apple M2 Max** (8 P-cores in two
    clusters + 4 E-cores), Float64/Float32 GEMM at N=4096:

    | Threads | OpenBLAS F64 | OB speedup | Accelerate F64 | OpenBLAS F32 | Accelerate F32 |
    |---------|-------------:|:----------:|---------------:|-------------:|---------------:|
    | 1 |  52.5 | 1.0× | 314.8 | 105.1 | 1158.3 |
    | 2 | 104.4 | 2.0× | 616.2 | 206.7 | 2251.8 |
    | 3 | 152.1 | 2.9× | 615.8 | 299.4 | 2236.7 |
    | 4 | 205.8 | 3.9× | 617.4 | 398.8 | 2254.9 |
    | 6 | 276.2 | 5.3× | 611.7 | 561.1 | 2248.7 |
    | 8 | 354.1 | 6.7× | 618.1 | 715.6 | 2240.3 |

    (GFLOPS; higher is better. This is a separate thread-scaling sweep, so its 1-thread
    column differs slightly from the single-threaded table above due to run-to-run variance.)
    Two effects are visible. Accelerate **doubles** from 1→2
    threads — the M2 Max has *two* P-core clusters, so a second thread engages the second
    SME unit — then stays flat, since there are no more co-processors to recruit. OpenBLAS
    keeps scaling across all 8 P-cores (~6.7×). On a single-P-cluster chip such as the M4,
    Accelerate is flat from thread 1 (see the M4 data in
    [issue #132](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/issues/132)).

    So the multiple by which Accelerate leads shrinks as OpenBLAS is given more cores.
    Accelerate still wins here, but the single-threaded speedups above should be read as a
    kernel-quality comparison, not as the gap you will see against a fully-threaded OpenBLAS.
    See Apple's [CPU optimization guide](https://developer.apple.com/documentation/apple-silicon/cpu-optimization-guide)
    for details on the SME engine, and [arXiv:2409.18779](https://arxiv.org/abs/2409.18779)
    for independent benchmarks of matrix-multiply throughput on Apple Silicon's
    matrix co-processor.

### Factorizations (Float64) — time in μs (lower is better)

| Operation | N | OpenBLAS (μs) | Accelerate (μs) | Speedup |
|-----------|---|---------------|-----------------|---------|
| LU | 256 | 426 | 223 | 1.9× |
| LU | 1,024 | 17,212 | 11,009 | 1.6× |
| LU | 2,048 | 125,138 | 68,345 | 1.8× |
| QR | 512 | 5,582 | 3,421 | 1.6× |
| QR | 2,048 | 284,814 | 146,969 | 1.9× |
| Cholesky | 256 | 251 | 88 | 2.9× |
| Cholesky | 1,024 | 9,459 | 2,901 | 3.3× |
| SVD | 256 | 11,658 | 6,720 | 1.7× |
| SVD | 512 | 69,807 | 31,351 | 2.2× |
| SVD | 1,024 | 438,729 | 162,882 | 2.7× |

### Linear Solve (`A\b`) — time in μs (lower is better)

| Type | N | OpenBLAS (μs) | Accelerate (μs) | Speedup |
|------|---|---------------|-----------------|---------|
| Float64 | 256 | 469 | 201 | 2.3× |
| Float64 | 1,024 | 16,980 | 5,465 | 3.1× |
| Float64 | 2,048 | 123,214 | 37,538 | 3.3× |
| Float32 | 256 | 311 | 154 | 2.0× |
| Float32 | 1,024 | 9,867 | 2,526 | 3.9× |
| Float32 | 2,048 | 66,555 | 14,882 | 4.5× |

!!! note "Benchmark environment"
    LinearAlgebra.jl v1.12.0 (OpenBLAS 0.3.29). OpenBLAS benchmarked before loading AppleAccelerate; Accelerate benchmarked after `using AppleAccelerate` forwards BLAS via LBT. Source: [`bench_dense.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_dense.jl).

## Sparse Linear Algebra

Performance comparison of Apple Sparse Solvers vs SuiteSparse (CHOLMOD/UMFPACK). The sparse benchmark script runs SuiteSparse first (before loading AppleAccelerate), so SuiteSparse uses OpenBLAS internally, then loads AppleAccelerate and re-runs with Apple's sparse solvers. Source: [`bench_sparse.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_sparse.jl).

!!! note "Threads"
    Both sides run single-threaded: the script sets `VECLIB_MAXIMUM_THREADS=1`, since
    as of macOS 26.6 `set_num_threads(1)` does not limit libSparse (see [Threads](@ref)).

### Sparse Matrix-Vector Multiply (density=0.01)

Apple is 1.1–1.4× faster:

| Type | N | Apple (μs) | SuiteSparse (μs) | Speedup |
|------|---|-----------|-------------------|---------|
| Float64 | 1,000 | 3.4 | 4.0 | 1.18× |
| Float64 | 10,000 | 321 | 453 | 1.41× |
| Float64 | 50,000 | 15,145 | 17,139 | 1.13× |
| Float32 | 1,000 | 3.2 | 3.9 | 1.21× |
| Float32 | 10,000 | 301 | 341 | 1.13× |

### QR Factorize + Solve

Apple QR against SuiteSparse LU (`\`): near parity for Float64 at N=500, ahead from N=2000; for Float32, ahead from N=1000, up to 2.8×:

| Type | N | Apple (μs) | SuiteSparse (μs) | Speedup |
|------|---|-----------|-------------------|---------|
| Float64 | 500 | 1,543 | 1,436 | 0.93× |
| Float64 | 2,000 | 74,007 | 105,474 | 1.43× |
| Float64 | 5,000 | 1,442,731 | 1,673,270 | 1.16× |
| Float32 | 1,000 | 7,747 | 14,355 | 1.85× |
| Float32 | 2,000 | 39,098 | 109,316 | 2.80× |
| Float32 | 5,000 | 728,114 | 1,807,699 | 2.48× |

### Cholesky Factorize + Solve

Apple Cholesky is ahead from N=500, and further ahead as N grows: 2.6–2.9× at N=5000:

| Type | N | Apple (μs) | SuiteSparse (μs) | Speedup |
|------|---|-----------|-------------------|---------|
| Float64 | 500 | 856 | 1,042 | 1.22× |
| Float64 | 2,000 | 31,343 | 66,055 | 2.11× |
| Float64 | 5,000 | 361,960 | 933,761 | 2.58× |
| Float32 | 2,000 | 26,633 | 42,844 | 1.61× |
| Float32 | 5,000 | 178,014 | 514,360 | 2.89× |

!!! note "Benchmark environment"
    Unlike the other tables on this page, measured on an Apple M4 Pro, macOS 26.6, with
    Julia 1.12.3 and AppleAccelerate.jl v0.9.0 (December 2026). SparseArrays.jl v1.12.0
    (SuiteSparse 7.8.3). Matrices have density 0.01. Source: [`bench_sparse.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_sparse.jl).

!!! warning "Benchmark limitations"
    These benchmarks use random sparse matrices (`sprandn`) which lack the structure found in real-world problems (e.g., banded, block-diagonal, or mesh-derived sparsity patterns). The matrix sizes tested (N up to 5,000–50,000) are also modest by sparse solver standards. Performance on structured problems from applications like FEM, circuit simulation, or graph analysis may differ significantly.

## FFT

FFT performance comparing Apple vDSP against FFTW, both single-threaded. With **pre-planned** transforms (`FFTW.MEASURE` plans) FFTW leads across sizes and dimensions — typically 1.5–2.4× for 1D and up to ~14× for large 2D Float64 grids — with vDSP reaching parity only for Float32 at the largest 1D sizes. For **no-plan convenience calls**, however, the picture changed with the FFT setup cache: `AppleAccelerate.fft(x)` reuses a cached setup after the first call at each size, and now beats FFTW's unplanned `fft(x)` at small sizes and stays competitive for Float32 across sizes (see the last table). vDSP's FFT also remains useful to avoid an FFTW dependency or when Accelerate is already loaded. Source: [`bench_fft.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_fft.jl).

### Complex 1D FFT (pre-planned)

FFTW leads for 1D complex transforms, typically by 1.5–2×; vDSP reaches parity for Float32 at some large sizes:

| Type | N | vDSP (μs) | FFTW (μs) | Speedup |
|------|---|-----------|-----------|---------|
| ComplexF64 | 1,024 | 5.4 | 2.7 | 2.02× slower |
| ComplexF64 | 4,096 | 19.2 | 12.2 | 1.57× slower |
| ComplexF64 | 65,536 | 469 | 296 | 1.58× slower |
| ComplexF64 | 1,048,576 | 13,100 | 8,092 | 1.62× slower |
| ComplexF32 | 1,024 | 2.2 | 1.2 | 1.93× slower |
| ComplexF32 | 4,096 | 7.0 | 4.8 | 1.46× slower |
| ComplexF32 | 65,536 | 244 | 161 | 1.52× slower |
| ComplexF32 | 262,144 | 616 | 669 | 1.09× |
| ComplexF32 | 1,048,576 | 7,406 | 5,901 | 1.26× slower |

### Real FFT (pre-planned)

FFTW leads for real transforms too, though vDSP closes to near parity for Float32 at large sizes:

| Type | N | vDSP (μs) | FFTW (μs) | Speedup |
|------|---|-----------|-----------|---------|
| Float64 | 1,024 | 2.9 | 1.1 | 2.65× slower |
| Float64 | 65,536 | 241 | 127 | 1.9× slower |
| Float32 | 4,096 | 5.7 | 3.0 | 1.89× slower |
| Float32 | 65,536 | 93 | 71 | 1.31× slower |
| Float32 | 262,144 | 399 | 332 | 1.2× slower |

### Complex 2D FFT (pre-planned)

FFTW is substantially faster for 2D complex transforms — up to ~14× for large Float64 grids — so prefer FFTW when 2D FFTs dominate:

| Type | Size | vDSP (μs) | FFTW (μs) | Speedup |
|------|------|-----------|-----------|---------|
| ComplexF64 | 64×64 | 32.4 | 8.0 | 4.03× slower |
| ComplexF64 | 256×256 | 3,328 | 241 | 13.84× slower |
| ComplexF32 | 64×64 | 13.2 | 4.7 | 2.81× slower |
| ComplexF32 | 256×256 | 232 | 127 | 1.83× slower |

### Real 2D FFT (pre-planned)

The new 2D real FFT (`rfft(A::Matrix)`) follows the same pattern — FFTW leads by roughly 2–3.5× at moderate sizes, more for large Float64 grids:

| Type | Size | vDSP (μs) | FFTW (μs) | Speedup |
|------|------|-----------|-----------|---------|
| Float64 | 64×64 | 17.5 | 5.0 | 3.49× slower |
| Float64 | 128×128 | 69.0 | 23.2 | 2.97× slower |
| Float64 | 256×256 | 1,152 | 108 | 10.65× slower |
| Float32 | 64×64 | 7.0 | 3.7 | 1.89× slower |
| Float32 | 128×128 | 28.0 | 15.8 | 1.77× slower |
| Float32 | 256×256 | 154 | 69 | 2.22× slower |

### Batched 1D FFT (columns of a matrix)

The new `fft(A, 1)` transforms each column via `vDSP_fftm_*`. FFTW's planned batched transforms lead by 2–4.4×:

| Type | Size | vDSP (μs) | FFTW (μs) | Speedup |
|------|------|-----------|-----------|---------|
| ComplexF64 | 256×64 | 57.4 | 23.0 | 2.49× slower |
| ComplexF64 | 1024×64 | 254 | 123 | 2.06× slower |
| ComplexF64 | 4096×16 | 290 | 150 | 1.93× slower |
| ComplexF32 | 256×64 | 48.7 | 11.4 | 4.26× slower |
| ComplexF32 | 1024×64 | 168 | 60 | 2.78× slower |
| ComplexF32 | 4096×16 | 179 | 80 | 2.23× slower |

### No-plan `fft(x)` — cached setups

This table compares the *convenience* entry points: `AppleAccelerate.fft(x)` vs `FFTW.fft(x)`, neither given a pre-built plan. AppleAccelerate reuses a cached vDSP setup after the first call at each size (FFTW builds an `ESTIMATE` plan per call), so for the common "just call `fft`" pattern vDSP now leads at small sizes and stays competitive for Float32 across sizes:

| Type | N | vDSP (μs) | FFTW (μs) | Speedup |
|------|---|-----------|-----------|---------|
| ComplexF64 | 1,024 | 3.7 | 5.2 | 1.41× |
| ComplexF64 | 65,536 | 462 | 261 | 1.77× slower |
| ComplexF64 | 1,048,576 | 9,800 | 8,646 | 1.13× slower |
| ComplexF32 | 1,024 | 2.1 | 4.4 | 2.06× |
| ComplexF32 | 65,536 | 154 | 147 | 1.05× slower |
| ComplexF32 | 1,048,576 | 4,001 | 6,155 | 1.54× |

!!! note "Benchmark environment"
    FFTW.jl v1.10.0. Pre-planned tables use `FFTW.MEASURE` plans on both sides; the no-plan table calls the convenience functions directly. Source: [`bench_fft.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_fft.jl).
