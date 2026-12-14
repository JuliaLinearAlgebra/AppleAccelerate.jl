# A program that uses each area of AppleAccelerate, built with `juliac --trim=safe` by
# runtests.jl. It prints "ok" if every result is right, else the names of the checks that
# failed.
using AppleAccelerate, SparseArrays, LinearAlgebra
const AA = AppleAccelerate
const SM = AppleAccelerate.SIMDMath

# an interior-point-style iteration: update the values in place, refactor!, solve! with a
# workspace, inertia
function iterate!(f, L, b, x, ws)
    for _ in 1:3
        nonzeros(L) .*= 1.01
        AA.refactor!(f; check = false)
        issuccess(f) || return false
        copyto!(x, b)
        AA.solve!(f, x, ws)
        AA.inertia(f)
    end
    return true
end

function check_ipm(::Type{T}) where T
    n = 50
    off = T <: Complex ? T(-im) : T(-1)
    K = spdiagm(-1 => fill(off, n - 1), 0 => fill(T(4), n), 1 => fill(conj(off), n - 1))
    L = sparse(tril(K))
    # the factorization shares the values of L
    f = AA.factor(AA.AASparseMatrix(Hermitian(L, :L); copy_values = false),
                  AA.SparseFactorizationLDLTTPP)
    b = ones(T, n)
    x = similar(b)
    ws = Vector{UInt8}(undef, AA.solve_workspace_size(f))
    return iterate!(f, L, b, x, ws) && norm(Hermitian(L, :L) * x - b) <= 1e-8 * norm(b)
end

function check_sparse()
    n = 20
    K = spdiagm(-1 => fill(-1.0, n - 1), 0 => fill(4.0, n), 1 => fill(-1.0, n - 1))
    b = ones(n)
    f = AA.factor(Symmetric(K, :L), :ldlt)
    g = AA.factor(K, :lu)
    return norm(K * (f \ b) - b) <= 1e-10 && norm(K * (transpose(g) \ b) - b) <= 1e-10 &&
           string(AA.SparseFactorizationLDLTTPP) == "SparseFactorizationLDLTTPP"
end

function check_dense()
    x = collect(range(0.1, 1.0; length = 16))
    A = [i == j ? 8.0 : 1.0 / (i + j) for i in 1:8, j in 1:8]
    b = ones(8)
    z = complex.(x, reverse(x))
    o = similar(x)
    @inbounds @simd for i in eachindex(x, o)
        o[i] = SM.exp(x[i])
    end
    return AA.exp(x) ≈ exp.(x) && o ≈ exp.(x) && AA.dot(x, x) ≈ sum(abs2, x) &&
           norm(A * (lu(A) \ b) - b) <= 1e-12 &&
           AA.ifft(AA.fft(z)) ≈ z && AA.fftplan(z) * z ≈ AA.fft(z) &&
           AA.float_to_int(Int32, [1.6, -2.4]; rounding = :nearest) == Int32[2, -2] &&
           AA.hanning(8, Float32) isa Vector{Float32}
end

function check_bnns_vimage()
    M = Float32[1 2 3; 4 5 6]
    return AA.bnns_reduce(:sum, M; dim = 2) == reshape(Float32[6, 15], 2, 1) &&
           AA.bnns_transpose(M, 1, 2) == permutedims(M) &&
           AA.bnns_topk(M, 1; dim = 2)[1] == reshape(Float32[3, 6], 2, 1) &&
           size(AA.scale_PlanarF(rand(Float32, 16, 12), 8, 6)) == (8, 6) &&
           AA.histogramCalculation_ARGB8888(fill(UInt8(3), 4, 4, 6))[4, :] == fill(24, 4)
end

# z = relu(x), a model of one layer
function check_bnns_graph()
    mc = joinpath(mktempdir(), "model.mlmodelc")
    mkpath(mc)
    write(joinpath(mc, "model.mil"), """
    program(1.3)
    [buildInfo = dict<string, string>({{"coremlc-component-MIL", "handwritten"}})]
    {
        func main<ios16>(tensor<fp32, [2, 3]> x) {
                tensor<fp32, [2, 3]> z = relu(x = x)[name = string("z")];
            } -> (z);
    }
    """)
    c = AA.BNNSGraphContext(AA.BNNSGraph(mc))
    X = Float32[1 -2; -3 4; 5 -6]
    Z = zeros(Float32, 3, 2)
    AA.bnns_graph_run!(c, "z" => Z, (x = X,); workspace = AA.bnns_graph_workspace(c))
    return Z == max.(X, 0)
end

check_quadrature() = abs(AA.integrate(sin, 0.0, Float64(pi)).value - 2) <= 1e-10

function @main(ARGS)
    failed = String[]
    check_ipm(Float64) || push!(failed, "ipm Float64")
    check_ipm(ComplexF64) || push!(failed, "ipm ComplexF64")
    check_sparse() || push!(failed, "sparse")
    check_dense() || push!(failed, "dense")
    check_bnns_vimage() || push!(failed, "bnns and vimage")
    check_bnns_graph() || push!(failed, "bnns graph")
    check_quadrature() || push!(failed, "quadrature")
    println(Core.stdout, isempty(failed) ? "ok" : join(failed, ", "))
    return isempty(failed) ? 0 : 1
end
