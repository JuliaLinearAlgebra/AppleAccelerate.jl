# A program that loads AppleAccelerate and runs an interior-point-style iteration
# (update the values in place, refactor!, solve! with a workspace, inertia), built with
# `juliac --trim=safe` by runtests.jl. It prints "ok" if every solution is right.
using AppleAccelerate, SparseArrays, LinearAlgebra
const AA = AppleAccelerate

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

function check(::Type{T}) where T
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

function @main(ARGS)
    ok = check(Float64) && check(ComplexF64)
    println(Core.stdout, ok ? "ok" : "wrong solution")
    return ok ? 0 : 1
end
