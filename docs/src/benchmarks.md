# Benchmarks

All benchmarks were run on an Apple M4 Pro (10 P-cores in two clusters, and 4 E-cores), macOS 26.6, single-threaded except for the GEMM thread sweep, with Julia 1.12.3 and AppleAccelerate.jl v0.9.0 (December 2026). Times are the minimum of 5 trials.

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

Transcendental functions show the biggest gains — vDSP is 7–19× faster for `sin`/`cos`, the most for Float32:

| Op | Type | N | vDSP (μs) | Julia (μs) | Speedup |
|----|------|---|-----------|------------|---------|
| exp | Float64 | 100,000 | 103 | 277 | 2.7× |
| log | Float64 | 100,000 | 138 | 317 | 2.3× |
| sin | Float64 | 100,000 | 81 | 574 | 7.1× |
| cos | Float64 | 100,000 | 85 | 571 | 6.7× |
| sqrt | Float64 | 100,000 | 25 | 51 | 2.0× |
| exp | Float32 | 100,000 | 35 | 214 | 6.1× |
| log | Float32 | 100,000 | 42 | 267 | 6.3× |
| sin | Float32 | 100,000 | 31 | 548 | 17.7× |
| cos | Float32 | 100,000 | 29 | 559 | 19.4× |
| sqrt | Float32 | 100,000 | 20 | 54 | 2.7× |

### Reductions

`sum`/`maximum`/`minimum` are 1.1–1.4× faster. Note: `dot` is slower via vDSP because Julia's `LinearAlgebra.dot` already uses the Accelerate-forwarded BLAS:

| Op | Type | N | vDSP (μs) | Julia (μs) | Speedup |
|----|------|---|-----------|------------|---------|
| sum | Float64 | 1,000,000 | 77 | 86 | 1.1× |
| maximum | Float64 | 1,000,000 | 72 | 78 | 1.1× |
| minimum | Float64 | 1,000,000 | 68 | 82 | 1.2× |
| sum | Float32 | 1,000,000 | 34 | 47 | 1.4× |
| maximum | Float32 | 1,000,000 | 34 | 44 | 1.3× |
| minimum | Float32 | 1,000,000 | 35 | 44 | 1.3× |

### Binary Element-wise Ops

Addition and multiplication are memory-bandwidth-bound: Float64 is at parity, and vDSP is 1.8–3× faster for Float32. These ops are noisy run to run:

| Op | Type | N | vDSP (μs) | Julia (μs) | Speedup |
|----|------|---|-----------|------------|---------|
| vadd | Float64 | 1,000,000 | 198 | 201 | 1.0× |
| vmul | Float64 | 1,000,000 | 185 | 192 | 1.0× |
| vadd | Float32 | 1,000,000 | 53 | 97 | 1.8× |
| vmul | Float32 | 1,000,000 | 30 | 92 | 3.0× |

!!! note "Benchmark environment"
    Julia reference uses `map(Base.f, X)` for unary ops and `@inbounds @simd` loops for binary/compound ops. Source: [`bench_array.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_array.jl).

## Dense Linear Algebra

Performance comparison of Apple Accelerate vs OpenBLAS. The dense benchmark script loads OpenBLAS first, then switches to Accelerate via LBT, so both are measured in the same process. Source: [`bench_dense.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_dense.jl).

### GEMM (`mul!`) — GFLOPS (higher is better)

Single-threaded, Accelerate is roughly 6–16× faster for matrix multiply, with the largest gains for Float32:

| Type | N | OpenBLAS | Accelerate | Speedup |
|------|---|----------|------------|---------|
| Float64 | 64 | 29 | 300 | 10.3× |
| Float64 | 256 | 52 | 424 | 8.2× |
| Float64 | 1,024 | 56 | 321 | 5.7× |
| Float64 | 4,096 | 58 | 398 | 6.9× |
| Float32 | 64 | 108 | 787 | 7.3× |
| Float32 | 256 | 113 | 1,782 | 15.8× |
| Float32 | 1,024 | 116 | 1,583 | 13.7× |
| Float32 | 4,096 | 115 | 1,610 | 14.0× |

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

    Measured on this page's reference machine, an **Apple M4 Pro** (10 P-cores in two
    clusters of 5, and 4 E-cores), Float64/Float32 GEMM at N=4096:

    | Threads | OpenBLAS F64 | OB speedup | Accelerate F64 | OpenBLAS F32 | Accelerate F32 |
    |---------|-------------:|:----------:|---------------:|-------------:|---------------:|
    | 1 | 57.5 | 1.0× | 397.8 | 115.0 | 1610.0 |
    | 2 | 110.3 | 1.9× | 801.4 | 219.1 | 3324.8 |
    | 3 | 162.8 | 2.8× | 804.6 | 319.8 | 2909.6 |
    | 4 | 219.2 | 3.8× | 828.8 | 436.9 | 3305.2 |
    | 5 | 265.8 | 4.6× | 825.9 | 526.5 | 3297.1 |
    | 6 | 315.9 | 5.5× | 821.7 | 623.1 | 3297.5 |
    | 8 | 401.1 | 7.0× | 823.6 | 802.7 | 3225.2 |
    | 10 | 420.4 | 7.3× | 778.0 | 813.5 | 2834.1 |

    (GFLOPS; higher is better. The 1-thread row is the run of the single-threaded table
    above. Accelerate's Float32 throughput from 2 threads on varies between about 2,800 and
    3,300 GFLOPS from run to run.)
    Two effects are visible. Accelerate **doubles** from 1→2
    threads — the M4 Pro has *two* P-core clusters, so a second thread engages the second
    SME unit — then stays flat, since there are no more co-processors to recruit. OpenBLAS
    keeps scaling up to 8 threads (~7×), and gains little from the last two P-cores. On a
    single-P-cluster chip such as the M4, Accelerate is flat from thread 1 (see the M4 data in
    [issue #132](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/issues/132)).

    So the multiple by which Accelerate leads shrinks as OpenBLAS is given more cores: for
    Float64, from 6.9× on one thread to 1.9× on 10 (Float32: from 14.0× to 3.5×).
    Accelerate still wins here, but the single-threaded speedups above should be read as a
    kernel-quality comparison, not as the gap you will see against a fully-threaded OpenBLAS.
    See Apple's [CPU optimization guide](https://developer.apple.com/documentation/apple-silicon/cpu-optimization-guide)
    for details on the SME engine, and [arXiv:2409.18779](https://arxiv.org/abs/2409.18779)
    for independent benchmarks of matrix-multiply throughput on Apple Silicon's
    matrix co-processor.

### Factorizations (Float64) — time in μs (lower is better)

| Operation | N | OpenBLAS (μs) | Accelerate (μs) | Speedup |
|-----------|---|---------------|-----------------|---------|
| LU | 256 | 313 | 186 | 1.7× |
| LU | 1,024 | 14,870 | 8,661 | 1.7× |
| LU | 2,048 | 111,794 | 58,257 | 1.9× |
| QR | 512 | 4,813 | 2,784 | 1.7× |
| QR | 2,048 | 252,317 | 102,412 | 2.5× |
| Cholesky | 256 | 178 | 75 | 2.4× |
| Cholesky | 1,024 | 7,853 | 2,132 | 3.7× |
| SVD | 256 | 8,951 | 4,528 | 2.0× |
| SVD | 512 | 57,371 | 21,402 | 2.7× |
| SVD | 1,024 | 373,293 | 109,382 | 3.4× |

### Linear Solve (`A\b`) — time in μs (lower is better)

| Type | N | OpenBLAS (μs) | Accelerate (μs) | Speedup |
|------|---|---------------|-----------------|---------|
| Float64 | 256 | 351 | 156 | 2.3× |
| Float64 | 1,024 | 14,783 | 4,422 | 3.3× |
| Float64 | 2,048 | 110,168 | 33,218 | 3.3× |
| Float32 | 256 | 232 | 106 | 2.2× |
| Float32 | 1,024 | 8,110 | 2,396 | 3.4× |
| Float32 | 2,048 | 58,290 | 12,687 | 4.6× |

!!! note "Benchmark environment"
    LinearAlgebra.jl v1.12.0 (OpenBLAS 0.3.29). OpenBLAS benchmarked before loading AppleAccelerate; Accelerate benchmarked after `using AppleAccelerate` forwards BLAS via LBT. Source: [`bench_dense.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_dense.jl).

## Sparse Linear Algebra

Performance comparison of Apple Sparse Solvers vs SuiteSparse (CHOLMOD/UMFPACK). The sparse benchmark script runs SuiteSparse first (before loading AppleAccelerate), so SuiteSparse uses OpenBLAS internally, then loads AppleAccelerate and re-runs with Apple's sparse solvers. Source: [`bench_sparse.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_sparse.jl).

!!! note "Threads"
    Both sides run single-threaded: the script sets `VECLIB_MAXIMUM_THREADS=1`, since
    as of macOS 26.6 `set_num_threads(1)` does not limit libSparse (see [Threads](@ref)).

### Sparse Matrix-Vector Multiply (density=0.01)

Apple is 1.0–1.4× faster:

| Type | N | Apple (μs) | SuiteSparse (μs) | Speedup |
|------|---|-----------|-------------------|---------|
| Float64 | 1,000 | 3.9 | 4.6 | 1.18× |
| Float64 | 10,000 | 319 | 448 | 1.40× |
| Float64 | 50,000 | 15,234 | 17,587 | 1.15× |
| Float32 | 1,000 | 3.9 | 4.0 | 1.03× |
| Float32 | 10,000 | 306 | 323 | 1.06× |

### QR Factorize + Solve

Apple QR against SuiteSparse LU (`\`): near parity for Float64 at N=500, 1.2× faster from N=2000; for Float32, ahead from N=1000, up to 2.5×:

| Type | N | Apple (μs) | SuiteSparse (μs) | Speedup |
|------|---|-----------|-------------------|---------|
| Float64 | 500 | 1,595 | 1,624 | 1.02× |
| Float64 | 2,000 | 69,782 | 85,590 | 1.23× |
| Float64 | 5,000 | 1,466,973 | 1,728,282 | 1.18× |
| Float32 | 1,000 | 8,078 | 13,182 | 1.63× |
| Float32 | 2,000 | 40,249 | 94,502 | 2.35× |
| Float32 | 5,000 | 720,852 | 1,767,677 | 2.45× |

### Cholesky Factorize + Solve

Apple Cholesky is ahead from N=500, and further ahead as N grows: 2.5–3.0× at N=5000:

| Type | N | Apple (μs) | SuiteSparse (μs) | Speedup |
|------|---|-----------|-------------------|---------|
| Float64 | 500 | 873 | 1,049 | 1.20× |
| Float64 | 2,000 | 33,512 | 66,534 | 1.99× |
| Float64 | 5,000 | 364,344 | 908,984 | 2.49× |
| Float32 | 2,000 | 23,950 | 41,812 | 1.75× |
| Float32 | 5,000 | 172,085 | 511,282 | 2.97× |

!!! note "Benchmark environment"
    SparseArrays.jl v1.12.0 (SuiteSparse 7.8.3). Matrices have density 0.01. Source: [`bench_sparse.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_sparse.jl).

!!! warning "Benchmark limitations"
    These benchmarks use random sparse matrices (`sprandn`) which lack the structure found in real-world problems (e.g., banded, block-diagonal, or mesh-derived sparsity patterns). The matrix sizes tested (N up to 5,000–50,000) are also modest by sparse solver standards. Performance on structured problems from applications like FEM, circuit simulation, or graph analysis may differ significantly.

## FFT

FFT performance comparing Apple vDSP against FFTW, both single-threaded. With **pre-planned** transforms (`FFTW.MEASURE` plans) FFTW leads for Float64, for 2D and batched transforms, and for small 1D Float32 ones — typically 1.3–2.2× for 1D Float64, and up to ~14× for large 2D Float64 grids — while vDSP leads for 1D Float32 transforms from 65,536 points, by up to 1.8×. For **no-plan convenience calls**, however, the picture changed with the FFT setup cache: `AppleAccelerate.fft(x)` reuses a cached setup after the first call at each size, and beats FFTW's unplanned `fft(x)` at small sizes, and for Float32 at every size (see the last table). vDSP's FFT also remains useful to avoid an FFTW dependency or when Accelerate is already loaded. Source: [`bench_fft.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_fft.jl).

### Complex 1D FFT (pre-planned)

FFTW leads for 1D complex Float64 transforms, by 1.3–2.2×, and for small Float32 ones; vDSP leads for Float32 from 65,536 points, by up to 1.8×:

| Type | N | vDSP (μs) | FFTW (μs) | Speedup |
|------|---|-----------|-----------|---------|
| ComplexF64 | 1,024 | 4.2 | 2.1 | 2.00× slower |
| ComplexF64 | 4,096 | 15.3 | 8.5 | 1.80× slower |
| ComplexF64 | 65,536 | 474 | 219 | 2.17× slower |
| ComplexF64 | 1,048,576 | 8,959 | 7,131 | 1.26× slower |
| ComplexF32 | 1,024 | 2.0 | 1.0 | 2.00× slower |
| ComplexF32 | 4,096 | 5.7 | 4.1 | 1.39× slower |
| ComplexF32 | 65,536 | 108 | 115 | 1.06× |
| ComplexF32 | 262,144 | 461 | 601 | 1.30× |
| ComplexF32 | 1,048,576 | 2,944 | 5,310 | 1.80× |

### Real FFT (pre-planned)

FFTW leads for real Float64 transforms, by about 2×; vDSP is slightly ahead for Float32 from 65,536 points:

| Type | N | vDSP (μs) | FFTW (μs) | Speedup |
|------|---|-----------|-----------|---------|
| Float64 | 1,024 | 1.8 | 0.9 | 2.00× slower |
| Float64 | 65,536 | 213 | 114 | 1.86× slower |
| Float32 | 4,096 | 4.5 | 2.5 | 1.80× slower |
| Float32 | 65,536 | 58.9 | 60.9 | 1.03× |
| Float32 | 262,144 | 280 | 315 | 1.13× |

### Complex 2D FFT (pre-planned)

FFTW is substantially faster for 2D complex transforms — up to ~14× for large Float64 grids — so prefer FFTW when 2D FFTs dominate:

| Type | Size | vDSP (μs) | FFTW (μs) | Speedup |
|------|------|-----------|-----------|---------|
| ComplexF64 | 64×64 | 27.0 | 7.4 | 3.65× slower |
| ComplexF64 | 256×256 | 2,738 | 198 | 13.86× slower |
| ComplexF32 | 64×64 | 9.4 | 4.0 | 2.35× slower |
| ComplexF32 | 256×256 | 173 | 102 | 1.69× slower |

### Real 2D FFT (pre-planned)

The new 2D real FFT (`rfft(A::Matrix)`) follows the same pattern — FFTW leads by roughly 1.7–3.8× at moderate sizes, and by 14× for the 256×256 Float64 grid:

| Type | Size | vDSP (μs) | FFTW (μs) | Speedup |
|------|------|-----------|-----------|---------|
| Float64 | 64×64 | 15.6 | 4.1 | 3.80× slower |
| Float64 | 128×128 | 61.3 | 19.6 | 3.13× slower |
| Float64 | 256×256 | 1,165 | 83.3 | 13.98× slower |
| Float32 | 64×64 | 5.6 | 2.9 | 1.93× slower |
| Float32 | 128×128 | 22.1 | 13.1 | 1.69× slower |
| Float32 | 256×256 | 128 | 52.8 | 2.42× slower |

### Batched 1D FFT (columns of a matrix)

The new `fft(A, 1)` transforms each column via `vDSP_fftm_*`. FFTW's planned batched transforms lead by 1.6–4×:

| Type | Size | vDSP (μs) | FFTW (μs) | Speedup |
|------|------|-----------|-----------|---------|
| ComplexF64 | 256×64 | 41.5 | 18.1 | 2.29× slower |
| ComplexF64 | 1024×64 | 173 | 98.8 | 1.75× slower |
| ComplexF64 | 4096×16 | 204 | 128 | 1.59× slower |
| ComplexF32 | 256×64 | 37.1 | 9.2 | 4.03× slower |
| ComplexF32 | 1024×64 | 105 | 46.9 | 2.24× slower |
| ComplexF32 | 4096×16 | 108 | 68.0 | 1.59× slower |

### No-plan `fft(x)` — cached setups

This table compares the *convenience* entry points: `AppleAccelerate.fft(x)` vs `FFTW.fft(x)`, neither given a pre-built plan. AppleAccelerate reuses a cached vDSP setup after the first call at each size (FFTW builds an `ESTIMATE` plan per call), so for the common "just call `fft`" pattern vDSP leads at small sizes, and for Float32 at every size; FFTW leads for larger Float64 transforms:

| Type | N | vDSP (μs) | FFTW (μs) | Speedup |
|------|---|-----------|-----------|---------|
| ComplexF64 | 1,024 | 3.2 | 6.4 | 2.00× |
| ComplexF64 | 65,536 | 404 | 216 | 1.87× slower |
| ComplexF64 | 1,048,576 | 9,101 | 6,934 | 1.31× slower |
| ComplexF32 | 1,024 | 2.2 | 3.4 | 1.55× |
| ComplexF32 | 65,536 | 112 | 136 | 1.22× |
| ComplexF32 | 1,048,576 | 2,897 | 4,782 | 1.65× |

!!! note "Benchmark environment"
    FFTW.jl v1.10.0. Pre-planned tables use `FFTW.MEASURE` plans on both sides; the no-plan table calls the convenience functions directly. Source: [`bench_fft.jl`](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl/blob/master/test/bench/bench_fft.jl).
