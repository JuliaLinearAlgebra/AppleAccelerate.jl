using AppleAccelerate
using SparseArrays
using LinearAlgebra

import AppleAccelerate: AAFactorization, AASparseMatrix, factor!, muladd!, refactor!, solve, solve!

# One iteration of a solver that refactorizes a matrix whose values it updates in place
# (as an interior-point method does): what it allocates. (A function, so that only the
# calls are measured.)
transposed_ldiv!(f, b) = ldiv!(transpose(f), b)

function iteration_allocations(f, b, workspace, options, with_inertia)
    return @allocated begin
        AppleAccelerate.refactor!(f; options...)
        issuccess(f) && AppleAccelerate.solve!(f, b, workspace)
        with_inertia && issuccess(f) && AppleAccelerate.inertia(f)
        AppleAccelerate.is_factored(f)
    end
end

# Solve with `f` from `ntasks` concurrent tasks, alternating the default and the
# workspace solves; whether every solution is right. (A function, so that the tasks are
# not compiled as part of the test set.)
function concurrent_solves_ok(f, D, ntasks)
    n = size(D, 1)
    ok = fill(false, ntasks)
    @sync for k in 1:ntasks
        Threads.@spawn begin
            b = rand(n)
            x = isodd(k) ? AppleAccelerate.solve(f, b) :
                AppleAccelerate.solve!(f, b, zeros(n),
                    Vector{UInt8}(undef, AppleAccelerate.solve_workspace_size(f, 1)))
            ok[k] = D * x ≈ b
        end
    end
    return all(ok)
end

# Apply the subfactor `S` of `f` from `ntasks` concurrent tasks, mixed with solves with
# `f`; whether every product and solve is right.
function concurrent_subfactor_ok(S, f, ntasks)
    x = rand(size(S._parent.matrixObj, 2))
    y, z = S * x, S \ x
    ok = fill(false, ntasks)
    @sync for k in 1:ntasks
        Threads.@spawn begin
            ok[k] = S * x ≈ y && S \ x ≈ z
            isodd(k) && f \ x
        end
    end
    return all(ok)
end

@testset "Sparse Linear Algebra" begin
    # sparse.jl keeps field-typed, element-type-parametric mirrors of the libSparse
    # structs that contain the `SparseAttributes_t` bitfield (Clang.jl can only emit
    # those as alignment-1 byte blobs). The generated `LibAccelerate` layer is the
    # source of truth for their layout; this pins every mirror to it, so a
    # regenerated SDK that moves a field fails here instead of corrupting calls.
    @testset "libSparse ABI parity with LibAccelerate" begin
        AA = AppleAccelerate
        LA = AA.LibAccelerate
        # Byte offset of field `f` in generated type G: blobs expose it through
        # getproperty on a (null) pointer, field-typed structs through fieldoffset.
        function rawoffset(G, f)
            fieldnames(G) == (:data,) || return Int(fieldoffset(G, findfirst(==(f), fieldnames(G))))
            p = getproperty(Ptr{G}(0), f)
            return Int(UInt(p isa Tuple ? p[1] : p))
        end
        function check_layout(H, G)
            @test sizeof(H) == sizeof(G)
            for (i, f) in enumerate(fieldnames(H))
                @test Int(fieldoffset(H, i)) == rawoffset(G, f)
            end
        end
        check_layout(AA.SparseMatrixStructure, LA.SparseMatrixStructure)
        check_layout(AA.SparseNumericFactorOptions, LA.SparseNumericFactorOptions)
        check_layout(AA.SparseSymbolicFactorOptions, LA.SparseSymbolicFactorOptions)
        check_layout(AA.SparseOpaqueSymbolicFactorization, LA.SparseOpaqueSymbolicFactorization)
        @test sizeof(AA.SparseIterativeMethod) == sizeof(LA.SparseIterativeMethod)
        @test Int(fieldoffset(AA.SparseIterativeMethod, 3)) == rawoffset(LA.SparseIterativeMethod, :options)
        for (T, suff) in AA._RAW_SUFFIX
            raw(name) = getfield(LA, Symbol(name, :_, suff))
            check_layout(AA.SparseMatrix{T}, raw(:SparseMatrix))
            check_layout(AA.DenseMatrix{T}, raw(:DenseMatrix))
            check_layout(AA.DenseVector{T}, raw(:DenseVector))
            check_layout(AA.SparseOpaqueFactorization{T}, raw(:SparseOpaqueFactorization))
            check_layout(AA.SparseOpaqueSubfactor{T}, raw(:SparseOpaqueSubfactor))
            check_layout(AA.SparseOpaquePreconditioner{T}, raw(:SparseOpaquePreconditioner))
            # The private entry points sparse.jl reaches through LibAccelerate exist.
            for fn in (:_SparseCreatePreconditioner, :_SparseReleaseOpaquePreconditioner,
                       :_SparseGetOptionsFromNumericFactor, :_SparseRefactorSymmetric,
                       :_SparseRefactorQR, :_SparseRefactorLU)
                @test isdefined(LA, Symbol(fn, :_, suff))
            end
        end
        # Option structs used straight from the generated layer.
        @test AA.SparseCGOptions === LA.SparseCGOptions
        @test AA.SparseGMRESOptions === LA.SparseGMRESOptions
        @test AA.SparseLSMROptions === LA.SparseLSMROptions

        # Bitfield positions/widths of the attribute word (real and complex).
        bits(G, f) = getproperty(Ptr{G}(0), f)[2:3]
        @test bits(LA.SparseAttributes_t, :transpose) == (AA._SHIFT_TRANSPOSE, 1)
        @test bits(LA.SparseAttributes_t, :triangle)  == (AA._SHIFT_TRIANGLE, 1)
        @test bits(LA.SparseAttributes_t, :kind)      == (AA._SHIFT_KIND, AA._WIDTH_KIND_REAL)
        @test bits(LA.SparseAttributes_t, :_allocatedBySparse) == (AA._SHIFT_ALLOCATED, 1)
        @test bits(LA.SparseAttributesComplex_t, :kind) == (AA._SHIFT_KIND, AA._WIDTH_KIND_COMPLEX)
        @test bits(LA.SparseAttributesComplex_t, :conjugate_transpose) == (AA._SHIFT_CONJUGATE_TRANSPOSE, 1)
        @test bits(LA.SparseAttributesComplex_t, :_allocatedBySparse) == (AA._SHIFT_ALLOCATED, 1)

        # The umbrella framework re-exports libSparse, so the generated bindings
        # (bound to `libacc`) and the hand-bound ones (LIBSPARSE) hit the same code.
        hacc, hsp = AA.Libdl.dlopen(AA.libacc), AA.Libdl.dlopen(AA.LIBSPARSE)
        for s in (:_SparseRefactorQR_Double, :_SparseGetOptionsFromSymbolicFactor)
            @test AA.Libdl.dlsym(hacc, s) == AA.Libdl.dlsym(hsp, s)
        end
    end

    @testset "attribute bitfields" begin
        AA = AppleAccelerate
        # Independent C bitfields must not share bits with each other.
        @test AA.ATT_TRANSPOSE           & AA.ATT_KIND_MASK_COMPLEX == 0
        @test AA.ATT_LOWER_TRIANGLE      & AA.ATT_KIND_MASK_COMPLEX == 0
        @test AA.ATT_CONJUGATE_TRANSPOSE & AA.ATT_KIND_MASK_COMPLEX == 0
        @test AA.ATT_TRANSPOSE      & AA.ATT_LOWER_TRIANGLE      == 0
        @test AA.ATT_TRANSPOSE      & AA.ATT_CONJUGATE_TRANSPOSE == 0
        @test AA.ATT_LOWER_TRIANGLE & AA.ATT_CONJUGATE_TRANSPOSE == 0

        # OR-combined constants must let each field be extracted back via its mask.
        @test AA.ATT_TRI_LOWER & AA.ATT_KIND_MASK     == AA.ATT_TRIANGULAR
        @test AA.ATT_TRI_LOWER & AA.ATT_TRIANGLE_MASK == AA.ATT_LOWER_TRIANGLE
        @test AA.ATT_TRI_UPPER & AA.ATT_KIND_MASK     == AA.ATT_TRIANGULAR
        @test AA.ATT_TRI_UPPER & AA.ATT_TRIANGLE_MASK == AA.ATT_UPPER_TRIANGLE
    end

    @testset "wrappers" begin
        @testset "SparseMultiply and SparseMultiplyAdd" begin
            # less copy-paste heavy way via meta programming features?
            for T in (Float32, Float64)
                @eval begin
                    # Non-square (3 rows × 4 cols): the input operands have 4
                    # rows (the column count) and the results have 3.
                    dense = rand($T, 4,3)
                    denseV = rand($T, 4)
                    dense2 = zeros($T, 3,3)
                    denseV2 = zeros($T, 3)
                    sparseM = sprand($T, 3, 4, 0.5)
                    sparse_data = sparseM.nzval
                    col_inds =  Clong.(sparseM.colptr .+ -1)
                    row_inds = Cint.(sparseM.rowval .+ -1)
                    GC.@preserve col_inds row_inds sparse_data begin
                        s = AppleAccelerate.SparseMatrixStructure(3, 4,
                            pointer(col_inds), pointer(row_inds),
                            AppleAccelerate.ATT_ORDINARY, 1
                        )
                        sparse_matrix = AppleAccelerate.SparseMatrix{$T}(s, pointer(sparse_data))
                        AppleAccelerate.SparseMultiply(sparse_matrix, dense, dense2)
                        @test dense2 ≈ sparseM * dense
                        AppleAccelerate.SparseMultiply(sparse_matrix, denseV, denseV2)
                        @test denseV2 ≈ sparseM * denseV
                        scalar = rand($T)
                        AppleAccelerate.SparseMultiply(scalar, sparse_matrix, dense, dense2)
                        @test dense2 ≈ scalar * sparseM * dense
                        AppleAccelerate.SparseMultiply(scalar, sparse_matrix, denseV, denseV2)
                        @test denseV2 ≈ scalar * sparseM * denseV
                        fill!(dense2, 1.0)
                        fill!(denseV2, 1.0)
                        AppleAccelerate.SparseMultiplyAdd(sparse_matrix, dense, dense2)
                        @test dense2≈ ones(size(dense2))+sparseM * dense
                        AppleAccelerate.SparseMultiplyAdd(sparse_matrix, denseV, denseV2)
                        @test denseV2 ≈ ones(size(denseV2))+sparseM * denseV
                        fill!(dense2, 1.0)
                        fill!(denseV2, 1.0)
                        scalar = rand($T)
                        AppleAccelerate.SparseMultiplyAdd(scalar, sparse_matrix, dense, dense2)
                        @test dense2 ≈ ones(size(dense2))+ scalar * sparseM * dense
                        AppleAccelerate.SparseMultiplyAdd(scalar, sparse_matrix, denseV, denseV2)
                        @test denseV2 ≈ ones(size(denseV2))+ scalar * sparseM * denseV
                    end
                end
            end
        end
        @testset "cconvert and unsafe_convert dense" begin
            dense = rand(4,3)
            denseV = rand(4)
            dense2 = zeros(3, 3)
            denseV2 = zeros(3)
            sparseM = sprand(3, 4, 0.5)
            sparse_data = sparseM.nzval
            col_inds =  Clong.(sparseM.colptr .+ -1)
            row_inds = Cint.(sparseM.rowval .+ -1)
            # for lack of a way to call cconvert directly, I'll use the matrix multiply routines.
            GC.@preserve sparse_data col_inds row_inds begin
                s = AppleAccelerate.SparseMatrixStructure(3, 4,
                        pointer(col_inds), pointer(row_inds),
                        AppleAccelerate.ATT_ORDINARY, 1)
                sparse_matrix = AppleAccelerate.SparseMatrix{Cdouble}(s, pointer(sparse_data))
                AppleAccelerate.SparseMultiply(sparse_matrix, dense, dense2)
                @test dense2 ≈ sparseM * dense
                AppleAccelerate.SparseMultiply(sparse_matrix, denseV, denseV2)
                @test denseV2 ≈ sparseM * denseV
            end
        end
        @testset "transpose" begin
            for T in (Float32, Float64)
                @eval begin
                    sparseM = sprand($T, 3, 4, 0.5)
                    sparse_data = sparseM.nzval
                    col_inds =  Clong.(sparseM.colptr .+ -1)
                    row_inds = Cint.(sparseM.rowval .+ -1)
                    GC.@preserve sparse_data col_inds row_inds begin
                        s = AppleAccelerate.SparseMatrixStructure(3, 4,
                                pointer(col_inds), pointer(row_inds),
                                AppleAccelerate.ATT_ORDINARY, 1)
                        sparse_matrix = AppleAccelerate.SparseMatrix{$T}(s,
                                                pointer(sparse_data))
                        ATT_TRANSP = AppleAccelerate.ATT_TRANSPOSE
                        res = AppleAccelerate.SparseGetTranspose(sparse_matrix)
                        @test res.data == sparse_matrix.data &&
                                    (res.structure.attributes & ATT_TRANSP != zero(typeof(ATT_TRANSP)))
                        original = AppleAccelerate.SparseGetTranspose(res)
                        @test original.data == sparse_matrix.data &&
                                (original.structure.attributes & ATT_TRANSP == zero(typeof(ATT_TRANSP)))
                    end
                end
            end
        end
        @testset "SparseFactor" begin
            for T in (Float32, Float64)
                @eval begin
                    sparseM = sprand($T, 4, 4, 0.5)
                    while det(sparseM) == 0
                        global sparseM = sprand($T, 4, 4, 0.5)
                    end
                    sparse_data = copy(sparseM.nzval)
                    col_inds = Clong.(sparseM.colptr .+ -1)
                    row_inds = Cint.(sparseM.rowval .+ -1)
                    expected = rand($T, 4, 4)
                    B = Array(sparseM) * expected
                    GC.@preserve sparse_data col_inds row_inds begin
                        s = AppleAccelerate.SparseMatrixStructure(4, 4,
                            pointer(col_inds), pointer(row_inds),
                            AppleAccelerate.ATT_ORDINARY, 1)
                        sparse_matrix = AppleAccelerate.SparseMatrix{$T}(s,
                                                pointer(sparse_data))
                        qrType = AppleAccelerate.SparseFactorizationQR
                        sf = AppleAccelerate.SparseFactor(qrType, s)
                        @test sf.status == AppleAccelerate.SparseStatusOk
                        f = AppleAccelerate.SparseFactor(qrType, sparse_matrix)
                        AppleAccelerate.SparseSolve(f, B)
                        @test B ≈ expected
                        AppleAccelerate.SparseCleanup(f)
                        AppleAccelerate.SparseCleanup(sf)
                    end
                end
            end
        end

        @testset "_libsparse_throw status mapping" begin
            # Code coverage reasons: no easy was to trigger the SparseInternalError.
            AA = AppleAccelerate
            @test AA._libsparse_throw(AA.SparseStatusOk, "x") === nothing
            @test_throws SingularException AA._libsparse_throw(
                AA.SparseMatrixIsSingular, "factor")
            @test_throws ArgumentError AA._libsparse_throw(
                AA.SparseParameterError, "factor")
            @test_throws ErrorException AA._libsparse_throw(
                AA.SparseStatusFailed, "factor")
            # a numerical failure throws the exception of the LinearAlgebra factorization
            @test_throws PosDefException AA._libsparse_throw(
                AA.SparseStatusFailed, "factor", AA.SparseFactorizationCholesky)
            @test_throws PosDefException AA._libsparse_throw(
                AA.SparseStatusFailed, "factor", AA.SparseFactorizationCholeskyAtA)
            @test_throws ZeroPivotException AA._libsparse_throw(
                AA.SparseStatusFailed, "factor", AA.SparseFactorizationLDLTUnpivoted)
            @test_throws ZeroPivotException AA._libsparse_throw(
                AA.SparseStatusFailed, "factor", AA.SparseFactorizationLUUnpivoted)
            @test_throws SingularException AA._libsparse_throw(
                AA.SparseMatrixIsSingular, "factor", AA.SparseFactorizationCholesky)
            # the message libSparse reported
            @test_throws "libSparse factor failed: parameter error: bad" AA._libsparse_throw(
                AA.SparseParameterError, "factor", nothing, "bad")
            @test_throws ErrorException AA._libsparse_throw(
                AA.SparseInternalError, "factor")
            # Unknown / unmapped status falls through to the generic branch.
            @test_throws ErrorException AA._libsparse_throw(
                AA.SparseYetToBeFactored, "factor")
        end

        @testset "SparseFactorNoErrors" begin
            # SparseFactor(kind, M, true) should route to SparseFactorNoErrors,
            # which calls libSparse without our error-handling options wrapper.
            jlA = sprand(Float64, 5, 5, 0.5) + 5.0I
            aa = AASparseMatrix(jlA)
            qr = AppleAccelerate.SparseFactorizationQR
            f = AppleAccelerate.SparseFactor(qr, aa.matrix, true)
            @test f.status == AppleAccelerate.SparseStatusOk
            # Use it to solve so we know it produced a working factorization.
            x = rand(5); b = jlA * x
            xb = copy(b)
            AppleAccelerate.SparseSolve(f, xb)
            @test xb ≈ x
            AppleAccelerate.SparseCleanup(f)
            # TBD is rejected at the SparseFactorNoErrors entry point.
            @test_throws ArgumentError AppleAccelerate.SparseFactorNoErrors(
                AppleAccelerate.SparseFactorizationTBD, aa.matrix)
        end
    end
    @testset "AASparseMatrix" begin
        @testset "arithmetic" begin
            # Non-square (R rows, C cols) so a row/column mix-up in the
            # multiply/muladd wrappers can't slip through.
            R, C = 10, 7
            sparseM = sprand(R, C, 0.3)
            alpha = rand(Float64)
            aaM = AASparseMatrix(sparseM)
            X, x = rand(C, 4), rand(C)
            @test aaM*x ≈ sparseM*x
            @test aaM*X ≈ sparseM*X
            @test alpha*aaM*x ≈ alpha*sparseM*x
            @test alpha*aaM*X ≈ alpha*sparseM*X
            Y, y = rand(R, 4), rand(R)
            FMA, fma = sparseM*X + Y, sparseM*x + y
            muladd!(aaM, x, y)
            muladd!(aaM, X, Y)
            @test Y ≈ FMA
            @test y ≈ fma
            Y, y = rand(R, 4), rand(R)
            FMA2, fma2 = alpha*sparseM*X + Y, alpha*sparseM*x + y
            muladd!(alpha, aaM, x, y)
            muladd!(alpha, aaM, X, Y)
            @test Y ≈ FMA2
            @test y ≈ fma2
        end
        @testset "getindex" begin
            N = 3
            M = 4
            sparseM = sprand(N, M, 0.5)
            aaM = AASparseMatrix(sparseM)
            @test size(aaM) == size(sparseM)
            for i in 1:N
                for j in 1:M
                    @test aaM[i,j] == sparseM[i,j]
                end
            end
        end
        @testset "transpose" begin
            N = 3
            M = 4
            sparseM = sprand(N, M, 0.5)
            aaM = AASparseMatrix(sparseM)
            aaMt = transpose(aaM)
            # SparseGetTranspose sets the transpose flag; the underlying structure
            # retains the original dimensions, so verify the flag is toggled.
            ATT_TRANSP = AppleAccelerate.ATT_TRANSPOSE
            @test (aaMt.matrix.structure.attributes & ATT_TRANSP) != zero(typeof(ATT_TRANSP))
            # Double transpose clears the flag.
            aaMtt = transpose(aaMt)
            @test (aaMtt.matrix.structure.attributes & ATT_TRANSP) == zero(typeof(ATT_TRANSP))
            # Dimensions reverse under transpose.
            @test size(aaM)  == (N, M)
            @test size(aaMt) == (M, N)
            # Adjoint is tranpose.
            aaMa = adjoint(aaM)
            @test (aaMa.matrix.structure.attributes & ATT_TRANSP) != zero(typeof(ATT_TRANSP))
            @test size(aaMa) == (M, N)
            x = rand(N)
            @test aaMa * x ≈ transpose(Array(sparseM)) * x

            # transpose(M)[i,j] equals M[j, i]
            for I in 1:M, J in 1:N
                @test aaMt[I, J] == sparseM[J, I]
            end
        end
        @testset "special matrices" begin
            N = 3
            sparseM = sprand(N, N, 0.5)
            while istriu(sparseM) || istril(sparseM)
                sparseM = sprand(N, N, 0.5)
            end
            ordinary = AASparseMatrix(sparseM)
            @test !issymmetric(ordinary) && !istril(ordinary) && !istriu(ordinary)
            symmetricM = sparse(sparseM + sparseM')
            # verify that the julia matrix is has the desired properties.
            @assert issymmetric(symmetricM) && !istril(symmetricM) && !istriu(symmetricM)
            # the structure is not detected: it comes from Symmetric/Hermitian or the attributes
            @test !issymmetric(AASparseMatrix(symmetricM))
            symmetric = AASparseMatrix(Symmetric(symmetricM, :L))
            @test issymmetric(symmetric) && !istril(symmetric) && !istriu(symmetric)
            upper_tri, lower_tri = sparse(I, N, N), sparse(I, N, N)
            upper_tri[1, 3] = 1.0
            lower_tri[3, 1] = 1.0
            @test !istriu(AASparseMatrix(upper_tri))
            upper = AASparseMatrix(upper_tri, AppleAccelerate.ATT_TRI_UPPER)
            lower = AASparseMatrix(lower_tri, AppleAccelerate.ATT_TRI_LOWER)
            @test !issymmetric(upper) && !istril(upper) && istriu(upper)
            @test !issymmetric(lower) && istril(lower) && !istriu(lower)
        end
    end

    @testset "AAFactorization" begin
        @testset "QR factor/solve/ldiv" begin
            for T in (Float32, Float64)
                @eval begin
                    N = 100
                    # Generate a well-conditioned sparse matrix by adding a
                    # diagonal shift, avoiding flaky failures from
                    # ill-conditioned random matrices.
                    jlA = sprand($T, N, N, 0.1) + $T(N) * I
                    test_fact = AAFactorization(jlA)
                    B = rand($T, N, N)
                    @test solve(test_fact, B) ≈ Array(jlA) \ B
                    b = rand($T, N)
                    @test solve(test_fact, b) ≈ Array(jlA) \ b
                    @test test_fact \ B ≈ Array(jlA) \ B
                    @test test_fact \ b ≈ Array(jlA) \ b

                    # Overdetermined (tall) system: QR solve should match the
                    # dense least-squares solution. The rhs has N rows and the
                    # solution has M = N ÷ 2 rows.
                    M = N ÷ 2
                    tallA = sprand($T, N, M, 0.3) + $T(N) * [I; spzeros($T, N - M, M)]
                    tall_fact = AAFactorization(tallA)
                    Btall = rand($T, N, 3)
                    @test solve(tall_fact, Btall) ≈ Array(tallA) \ Btall
                    btall = rand($T, N)
                    @test solve(tall_fact, btall) ≈ Array(tallA) \ btall
                end
            end
        end
        @testset "Error handling" begin
            N = 5
            err1 = nothing
            singular = spzeros(Float64, N, N)
            singular[1, 2] = 1.0
            try
                f = AAFactorization(singular)
                factor!(f)
            catch err1
            end
            # structurally singular
            @test err1 isa SingularException

            err2 = nothing
            temp = sprand(N, N, 0.5)
            # add big negative value to lower-right corner of positive definite.
            nonPosDef = sparse(temp*temp' + diagm(rand(N)) +
                            diagm(vcat(zeros(Float64, N-1), [-1*float(N+1)])))
            try
                f = AAFactorization(nonPosDef)
                factor!(f, AppleAccelerate.SparseFactorizationCholesky)
            catch err2
            end
            @test err2 isa PosDefException

            err3 = nothing
            nonSymmetric = sparse(temp*temp' + diagm(rand(N)) + singular)
            try
                f = AAFactorization(nonSymmetric)
                # Verify the matrix is square
                @test size(f.matrixObj)[1] == size(f.matrixObj)[2]
                factor!(f, AppleAccelerate.SparseFactorizationCholesky)
            catch err3
            end
            @test err3 isa ArgumentError
            @test occursin("stored as one triangle", sprint(showerror, err3))
            # no message is left over for a later call
            @test AppleAccelerate._take_reported_error() === nothing
        end

        @testset "DimensionMismatch errors" begin
            N = 4
            M = 5
            jlA = sprand(Float64, N, M, 0.5)
            while rank(Array(jlA)) < min(N, M)
                jlA = sprand(Float64, N, M, 0.5)
            end
            f = AAFactorization(jlA)
            # For an N×M matrix the right-hand side must have N rows (one entry
            # per equation) and the solution must have M rows (one per unknown).

            # Test solve with wrong dimension vector (needs N rows, not M)
            wrong_b = rand(Float64, M)
            @test_throws DimensionMismatch solve(f, wrong_b)

            # Test solve with wrong dimension matrix (needs N rows, not M)
            wrong_B = rand(Float64, M, 3)
            @test_throws DimensionMismatch solve(f, wrong_B)

            # Test ldiv! with a correctly-sized rhs but wrong-sized output
            good_b = rand(Float64, N)
            wrong_x = rand(Float64, N)  # should have M rows
            @test_throws DimensionMismatch LinearAlgebra.ldiv!(wrong_x, f, good_b)
        end

        @testset "ldiv!(x, f, b) writes solution" begin
            # Exercises the successful body of the 3-arg ldiv!(x, f, b), checked
            # against the dense solve. Vector and matrix RHS, square system.
            N = 6
            A = sprandn(N, N, 0.5) + N * I
            f = AAFactorization(A)
            x0 = rand(N); b = A * x0
            x = similar(x0)
            ret = LinearAlgebra.ldiv!(x, f, b)
            @test ret === x
            @test isapprox(x, Matrix(A) \ b; rtol = 1e-8)

            X0 = rand(N, 3); B = A * X0
            X = similar(X0)
            @test isapprox(LinearAlgebra.ldiv!(X, f, B), Matrix(A) \ B; rtol = 1e-8)
        end

        @testset "ArgumentError for in-place solve" begin
            N = 4
            M = 5
            # Test that in-place solve with matrix throws ArgumentError for non-square factorization
            jlA = sprand(Float64, N, M, 0.9)
            while rank(Array(jlA)) < min(N, M)
                jlA = sprand(Float64, N, M, 0.9)
            end
            f = AAFactorization(jlA)

            xb_matrix = rand(Float64, M, 3)
            @test_throws ArgumentError solve!(f, xb_matrix)
        end

        @testset "lu! on unfactored F throws" begin
            A = sprandn(6, 6, 0.4) + 10I
            # refactor!-style spellings require F to already hold a factorization.
            @test_throws ArgumentError lu!(AAFactorization(A), A)
        end

        @testset "solve!(f, B::Matrix) square" begin
            N = 5
            A = sprandn(N, N, 0.5) + N * I
            f = AAFactorization(A)
            X = rand(N, 3)
            B = A * X
            solve!(f, B)             # square system: B overwritten with solution
            @test isapprox(B, X; rtol = 1e-8)
        end

        @testset "Cholesky" begin
            # create a random symmetric positive-definite matrix A.
            N = 4
            temp = sprand(N, N, 0.3)
            A = sparse(temp*temp' + diagm(rand(N)))
            sym_fact = AAFactorization(A)
            factor!(sym_fact)
            x, X = rand(N), rand(N, 4)
            b, B = A*x, A*X
            @test solve(sym_fact, b) ≈ x
            @test solve(sym_fact, B) ≈ X
        end

        @testset "LDLT" begin
            N = 4
            # symmetric indefinite matrix (not positive definite)
            temp = sprand(N, N, 0.9)
            A = sparse(temp + temp')
            while det(A) ≈ 0 || !issymmetric(A)
                temp = sprand(N, N, 0.9)
                A = sparse(temp + temp')
            end
            ldlt_fact = AAFactorization(A)
            factor!(ldlt_fact, AppleAccelerate.SparseFactorizationLDLTTPP)
            x = rand(N)
            b = A * x
            @test solve(ldlt_fact, b) ≈ x
        end

        something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" && @testset "LU" begin
            for T in (Float32, Float64)
                @eval begin
                    N = 50
                    # Square, non-symmetric, well-conditioned.
                    jlA = sprand($T, N, N, 0.1) + $T(N) * I
                    @test !issymmetric(jlA)
                    lu_fact = AAFactorization(jlA)
                    # Default for square non-symmetric should be LU.
                    factor!(lu_fact)
                    # Default LU currently resolves to LUTPP internally.
                    @test lu_fact._factorization.symbolicFactorization.type in
                        (AppleAccelerate.SparseFactorizationLU,
                         AppleAccelerate.SparseFactorizationLUUnpivoted,
                         AppleAccelerate.SparseFactorizationLUSPP,
                         AppleAccelerate.SparseFactorizationLUTPP)
                    x = rand($T, N)
                    X = rand($T, N, 3)
                    b, B = jlA * x, jlA * X
                    @test solve(lu_fact, b) ≈ x
                    @test solve(lu_fact, B) ≈ X

                    # Also exercise the explicit LU variants.
                    for kind in (AppleAccelerate.SparseFactorizationLUUnpivoted,
                                 AppleAccelerate.SparseFactorizationLUSPP,
                                 AppleAccelerate.SparseFactorizationLUTPP)
                        f2 = AAFactorization(jlA)
                        factor!(f2, kind)
                        @test solve(f2, b) ≈ x
                    end
                end
            end
        end

        @testset "non-square in-place solve" begin
            # using high density to avoid structurally singular matrices.
            tallMatrix = sprand(6,3,0.9)
            aa_fact = AAFactorization(tallMatrix)
            x, X = rand(3), rand(3, 3)
            b, B = tallMatrix * x, tallMatrix * X
            @test isapprox(solve!(aa_fact, b), x; atol=1e-3)
            # solve!(aa_fact, B)
            # @test isapprox(B, X; 0.001)
            shortMatrix = sprand(3,4,0.9)
            aa_fact2 = AAFactorization(shortMatrix)
            x, X = rand(4), rand(4,4)
            b, B = shortMatrix * x, shortMatrix * X
            bx, BX = zeros(4), zeros(4,4)
            bx[1:3], BX[1:3, :] = b, B
            # Seems like julia and apple make different choices
            # when there's multiple solutions. which is odd because I thought
            # they both did the minimal norm solution...
            # @test isapprox(solve!(aa_fact2, copy(bx)), shortMatrix\b)
            @test isapprox(shortMatrix * solve!(aa_fact2, bx), b)

            # solve!(aa_fact2, BX)
            # @test BX ≈ X
        end
    end
    # Complex sparse support is macOS 15.5+ only.
    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" && @testset "Complex" begin
        @testset "multiply $T" for T in (ComplexF32, ComplexF64)
            N = 30
            # Diagonal shift keeps the matrix well-conditioned for the factor/solve tests.
            jlA = sprand(T, N, N, 0.1) + T(N) * I
            aaA = AASparseMatrix(jlA)
            x = rand(T, N)
            X = rand(T, N, 3)
            # Sparse * dense matches the dense product.
            @test aaA * x ≈ Array(jlA) * x
            @test aaA * X ≈ Array(jlA) * X
            # Scaled multiply (exercises the Cf/Cd-mangled scalar variant).
            α = T(2) + T(im) * T(3)
            @test α * aaA * x ≈ Array(jlA) * (α * x)  # α*A*x = A*(α*x)
            # muladd!: y += A * x.
            y = rand(T, N); y0 = copy(y)
            muladd!(aaA, x, y)
            @test y ≈ y0 + Array(jlA) * x
        end

        @testset "adjoint vs transpose $T" for T in (ComplexF32, ComplexF64)
            N = 8
            jlA = sprand(T, N, N, 0.5) + T(N) * I
            aaA = AASparseMatrix(jlA)
            x = rand(T, N)
            # transpose and adjoint are distinct for complex.
            @test transpose(aaA) * x ≈ transpose(Array(jlA)) * x
            @test adjoint(aaA)  * x ≈ adjoint(Array(jlA))  * x
            @test transpose(aaA) * x ≉ adjoint(aaA) * x
            # Round-trip: (A')' has the same action as A.
            @test adjoint(adjoint(aaA)) * x ≈ aaA * x
            # getindex on adjoint should swap indices AND conjugate.
            adjA = adjoint(aaA)
            for I in 1:N, J in 1:N
                @test adjA[I, J] == conj(jlA[J, I])
            end
            # adjoint(adjoint(M)) lands in the "no meaning" (F, T) attribute state.
            # libSparse treats that as identity, and so must getindex — i.e., no
            # accidental conjugation here. Regression guard for the `ct alone`
            # check that would have silently broken this.
            adjAdj = adjoint(adjoint(aaA))
            for I in 1:N, J in 1:N
                @test adjAdj[I, J] == jlA[I, J]
            end
            # libSparse traps on transpose-of-adjoint or adjoint-of-transpose
            # Our wrappers convert those to clean Julia errors.
            @test_throws ArgumentError transpose(adjoint(aaA))
            @test_throws ArgumentError adjoint(transpose(aaA))
            # (F,T) state from adjoint(adjoint) is libSparse-identity, so
            # transposing/re-adjointing it is legal and acts on the original.
            @test transpose(adjoint(adjoint(aaA))) * x ≈ transpose(Array(jlA)) * x
            @test adjoint(adjoint(adjoint(aaA)))   * x ≈ adjoint(Array(jlA))   * x
        end

        @testset "complex symmetric (not Hermitian)" begin
            # Older macOS libSparse rejects LDLT for complex-symmetric matrices
            # ("Cannot perform Hermitian matrix factorization..."), even though
            # newer macOS implements it as LDLᵀ correctly. For cross-version
            # portability we don't auto-tag — these get stored as ordinary and
            # factored via LU on full storage. See `factor!` docs for details.
            N = 8
            T = ComplexF64
            M = sprand(T, N, N, 0.3)
            A = sparse(M + transpose(M)) + T(N) * I
            @assert issymmetric(A) && !ishermitian(A)
            aaA = AASparseMatrix(A)
            @test !ishermitian(aaA) && !issymmetric(aaA)  # stored as ordinary
            f = AAFactorization(aaA)
            x = rand(T, N)
            @test solve(f, A * x) ≈ x
        end

        @testset "Hermitian detection and factor!" begin
            N = 10
            T = ComplexF64
            # Build a Hermitian positive-definite matrix.
            temp = sprand(T, N, N, 0.3)
            H = sparse(temp * adjoint(temp) + N * I)
            @test ishermitian(H) && !issymmetric(H)
            aaH = AASparseMatrix(Hermitian(H, :L))
            @test ishermitian(aaH)
            @test !issymmetric(aaH)
            # factor! default for a Hermitian matrix should pick Cholesky.
            f = AAFactorization(aaH)
            factor!(f)
            @test f._factorization.symbolicFactorization.type ==
                  AppleAccelerate.SparseFactorizationCholesky
            x = rand(T, N)
            @test solve(f, H * x) ≈ x
        end

        @testset "factor/solve square non-Hermitian $T" for T in (ComplexF32, ComplexF64)
            N = 20
            jlA = sprand(T, N, N, 0.2) + T(N) * I
            f = AAFactorization(jlA)
            # Default for square non-Hermitian complex is LU.
            x = rand(T, N)
            B = rand(T, N, 2)
            @test solve(f, jlA * x) ≈ x
            @test solve(f, jlA * B) ≈ B
            @test f._factorization.symbolicFactorization.type in
                (AppleAccelerate.SparseFactorizationLU,
                 AppleAccelerate.SparseFactorizationLUUnpivoted,
                 AppleAccelerate.SparseFactorizationLUSPP,
                 AppleAccelerate.SparseFactorizationLUTPP)
        end
    end

    @testset "factorize" begin
        # Use 100x100 to avoid singular matrices from small random sparse matrices
        jlM = sprandn(100, 100, 0.3) + 10I
        aaM = AASparseMatrix(jlM)
        f = factorize(aaM)
        b = rand(100)
        @test f \ b ≈ jlM \ b
    end

    # Regression: unit-triangular auto-tagging used to OR in ATT_UNIT_TRIANGULAR
    # while leaving the diagonal stored, so libSparse double-counted the diagonal
    # (implicit unit diagonal + stored diagonal) in both multiply and solve.
    @testset "unit-diagonal triangular not double-counted" begin
        for T in (Float32, Float64)
            # Lower-triangular with an all-ones diagonal.
            A = sparse(T[1 0 0; 5 1 0; 2 3 1])
            aa = AASparseMatrix(A)
            x = T[2, 3, 4]
            @test aa * x ≈ A * x
            # Specifically the case from the bug report.
            A2 = sparse(T[1 0; 5 1])
            aa2 = AASparseMatrix(A2)
            @test aa2 * T[2, 3] ≈ A2 * T[2, 3] ≈ T[2, 13]
            # Solve must also be correct (not corrupted by an implicit diagonal).
            f = AAFactorization(aa)
            @test solve(f, A * x) ≈ x
        end
    end

    # Regression: getindex used to read raw CSC and ignore the symmetric/Hermitian
    # attribute, returning 0 for the un-stored triangle.
    @testset "getindex mirrors symmetric/Hermitian un-stored triangle" begin
        # Real symmetric.
        S = sparse([1.0 2.0 0.0; 2.0 3.0 4.0; 0.0 4.0 5.0])
        @test issymmetric(S)
        aaS = AASparseMatrix(S)
        @test Array(aaS) == Array(S)
        @test aaS[1, 2] == 2.0
        @test aaS[2, 3] == 4.0

        # Complex Hermitian: upper triangle is conj of lower.
        H = sparse(ComplexF64[2 (1+2im) 0; (1-2im) 3 (0-1im); 0 (0+1im) 4])
        @test ishermitian(H)
        aaH = AASparseMatrix(H)
        @test Array(aaH) == Array(H)
        @test aaH[1, 2] == conj(H[2, 1]) == (1 + 2im)
    end

    @testset "refactor!" begin
        @testset "real $T" for T in (Float32, Float64)
            # Diagonally dominant so QR/LU refactor is well-conditioned.
            A1 = sprandn(T, 40, 40, 0.2) + T(10) * I
            f = AAFactorization(AASparseMatrix(A1))
            factor!(f)  # compute symbolic + numeric once
            # Same pattern, different values (scaling preserves the stored pattern).
            A2 = copy(A1)
            A2.nzval .*= T(1.5)
            b = rand(T, 40)
            refactor!(f, AASparseMatrix(A2))
            xref = solve(f, b)
            # Must match a fresh factorization of A2.
            xfresh = solve(AAFactorization(AASparseMatrix(A2)), b)
            @test isapprox(xref, xfresh; rtol = sqrt(eps(T)))
            @test isapprox(Matrix(A2) * xref, b; rtol = 10 * sqrt(eps(T)))
        end

        @testset "via SparseMatrixCSC" begin
            A1 = sprandn(30, 30, 0.2) + 10I
            f = AAFactorization(AASparseMatrix(A1))
            solve(f, rand(30))  # forces factorization
            A2 = copy(A1); A2.nzval .*= 1.25
            b = rand(30)
            refactor!(f, A2)  # CSC overload
            @test isapprox(solve(f, b), Matrix(A2) \ b; rtol = 1e-8)
        end

        @testset "errors before factorization" begin
            A = sprandn(5, 5, 0.4) + 10I
            f = AAFactorization(AASparseMatrix(A))
            # not yet factored
            @test_throws ArgumentError refactor!(f, AASparseMatrix(A))
            factor!(f)
            # dimension mismatch
            @test_throws DimensionMismatch refactor!(f, AASparseMatrix(sprandn(6, 6, 0.4) + 10I))
            # different nnz (sparsity pattern)
            B = copy(A); B[1, 1] == 0 && (B[1, 1] = 1.0)
            different = copy(A)
            # add a stored zero somewhere not already present
            idx = findfirst(==(0.0), Matrix(A))
            if idx !== nothing
                different[idx] = 1.0
                @test_throws ArgumentError refactor!(f, AASparseMatrix(different))
            end
        end

        @testset "lu!/cholesky!/ldlt! spellings" begin
            b = rand(20)
            # LU: nonsymmetric square -> factor! defaults to LU.
            A1 = sprandn(20, 20, 0.3) + 10I
            f = lu(AASparseMatrix(A1))
            A2 = copy(A1); A2.nzval .*= 1.3
            lu!(f, AASparseMatrix(A2))
            @test isapprox(solve(f, b), Matrix(A2) \ b; rtol = 1e-8)
            @test_throws ArgumentError cholesky!(f, AASparseMatrix(A2))  # wrong kind

            # Cholesky / LDLᵀ on a symmetric positive-definite matrix.
            M = sprandn(20, 20, 0.3); S = SparseMatrixCSC(M * M' + 20I)
            S2 = copy(S); S2.nzval .*= 1.1
            fc = cholesky(AASparseMatrix(Symmetric(S, :L)))
            cholesky!(fc, S2)                       # CSC overload
            @test isapprox(solve(fc, b), Matrix(S2) \ b; rtol = 1e-7)
            @test_throws ArgumentError lu!(fc, S2)  # wrong kind

            fl = AAFactorization(AASparseMatrix(Symmetric(S, :L)))
            factor!(fl, AppleAccelerate.SparseFactorizationLDLT)
            ldlt!(fl, AASparseMatrix(Symmetric(S2, :L)))
            @test isapprox(solve(fl, b), Matrix(S2) \ b; rtol = 1e-7)
        end

        # Complex sparse support (and the Hermitian refactor kernels) require
        # macOS 15.5+. Mirrors the real refactor coverage above. Regression for
        # the Hermitian-refactor crash: libSparse's *Symmetric_Complex* refactor
        # rejects Hermitian factorizations, so Cholesky/LDLT refactor of a complex
        # Hermitian matrix must route through the dedicated Hermitian kernels.
        something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
        @testset "complex $T" for T in (ComplexF64, ComplexF32)
            rtol = T == ComplexF32 ? 1e-2 : 1e-7
            N = 12

            # Build a Hermitian positive-definite matrix and a same-pattern variant.
            herm(B) = sparse(Hermitian(B + B' + N * I))
            B1 = sprandn(T, N, N, 0.3)
            H1 = herm(B1)
            @test ishermitian(H1) && !issymmetric(H1)
            # Same sparsity pattern, scaled values (scaling preserves Hermitian-ness
            # and the stored pattern).
            H2 = copy(H1); H2.nzval .*= T(1.3)
            @test ishermitian(H2)
            b = rand(T, N)

            @testset "Hermitian Cholesky refactor" begin
                f = cholesky(AASparseMatrix(Hermitian(H1, :L)))
                cholesky!(f, AASparseMatrix(Hermitian(H2, :L)))
                xref = solve(f, b)
                xfresh = solve(cholesky(AASparseMatrix(Hermitian(H2, :L))), b)
                @test isapprox(xref, xfresh; rtol = rtol)
                @test isapprox(Matrix(H2) * xref, b; rtol = 10 * rtol)
            end

            @testset "complex LU refactor" begin
                # Square, non-Hermitian, diagonally dominant.
                A1 = sprandn(T, N, N, 0.3) + T(N) * I
                @test !ishermitian(A1)
                A2 = copy(A1); A2.nzval .*= T(1.4)
                f = lu(AASparseMatrix(A1))
                refactor!(f, AASparseMatrix(A2))
                xref = solve(f, b)
                xfresh = solve(lu(AASparseMatrix(A2)), b)
                @test isapprox(xref, xfresh; rtol = rtol)
                @test isapprox(Matrix(A2) * xref, b; rtol = 10 * rtol)
            end

            @testset "complex QR refactor" begin
                A1 = sprandn(T, N, N, 0.3) + T(N) * I
                A2 = copy(A1); A2.nzval .*= T(1.2)
                f = qr(AASparseMatrix(A1))
                refactor!(f, AASparseMatrix(A2))
                xref = solve(f, b)
                xfresh = solve(qr(AASparseMatrix(A2)), b)
                @test isapprox(xref, xfresh; rtol = rtol)
                @test isapprox(Matrix(A2) * xref, b; rtol = 10 * rtol)
            end

            # Complex refactors need twice the real workspace; with the real
            # size, this indefinite LDLT refactor crashed in libSparse (#233).
            @testset "Hermitian LDLT refactor" begin
                H = sparse(Tridiagonal(fill(T(1 - 0.5im), 5), fill(T(-1), 6), fill(T(1 + 0.5im), 5)))
                @test ishermitian(H)
                f = AAFactorization(AASparseMatrix(Hermitian(H, :L)))
                factor!(f, AppleAccelerate.SparseFactorizationLDLT)
                c = T.(1:6)
                for k in 1:20
                    ldlt!(f, AASparseMatrix(Hermitian(isodd(k) ? 2H : H, :L)))
                end
                @test isapprox(Matrix(H) * solve(f, c), c; rtol = 10 * rtol)
            end
        end
    end

    @testset "SparseMatrixCSC(::AASparseMatrix) round-trip" begin
        @testset "ordinary $T" for T in (Float64, ComplexF64)
            M = T <: Complex ? sprandn(T, 7, 7, 0.4) : sprandn(7, 7, 0.4)
            aa = AASparseMatrix(M)
            @test SparseMatrixCSC(aa) == M
        end

        @testset "transpose / adjoint" begin
            M = sprandn(ComplexF64, 6, 6, 0.4)
            aa = AASparseMatrix(M)
            @test SparseMatrixCSC(transpose(aa)) == sparse(transpose(M))
            @test SparseMatrixCSC(adjoint(aa)) == sparse(adjoint(M))
        end

        @testset "symmetric" begin
            S = sparse(Symmetric(sprandn(8, 8, 0.3)))
            @test issymmetric(S)
            @test SparseMatrixCSC(AASparseMatrix(S)) == S
            @test SparseMatrixCSC(AASparseMatrix(Symmetric(S, :L))) == S
        end

        @testset "Hermitian" begin
            B = sprandn(ComplexF64, 8, 8, 0.3)
            H = sparse(Hermitian(B + 8I))
            @test ishermitian(H)
            @test SparseMatrixCSC(AASparseMatrix(H)) == H
            @test SparseMatrixCSC(AASparseMatrix(Hermitian(H, :L))) == H
        end

        @testset "triangular $T" for T in (Float64, ComplexF64)
            B = T <: Complex ? sprandn(T, 6, 6, 0.5) : sprandn(6, 6, 0.5)
            L = sparse(tril(B))
            U = sparse(triu(B))
            @test SparseMatrixCSC(AASparseMatrix(L)) == L
            @test SparseMatrixCSC(AASparseMatrix(U)) == U
        end
    end

    @testset "factorization entry points on AASparseMatrix" begin
        @testset "qr (real $T)" for T in (Float32, Float64)
            M = sprandn(T, 20, 20, 0.3) + T(5) * I
            b = rand(T, 20)
            f = qr(AASparseMatrix(M))
            @test f isa AAFactorization
            @test isapprox(solve(f, b), Matrix(M) \ b; rtol = 10 * sqrt(eps(T)))
            # generic \ via Factorization supertype also works
            @test isapprox(f \ b, Matrix(M) \ b; rtol = 10 * sqrt(eps(T)))
        end

        @testset "cholesky (SPD)" begin
            B = sprandn(15, 15, 0.3)
            A = sparse(B * B' + 15I)  # symmetric positive definite
            b = rand(15)
            f = cholesky(AASparseMatrix(Symmetric(A, :L)))
            @test isapprox(solve(f, b), Matrix(A) \ b; rtol = 1e-7)
        end

        @testset "ldlt (symmetric)" begin
            B = sprandn(12, 12, 0.3)
            A = sparse(B + B' + 12I)  # symmetric
            b = rand(12)
            f = ldlt(AASparseMatrix(Symmetric(A, :L)))
            @test isapprox(solve(f, b), Matrix(A) \ b; rtol = 1e-7)
        end

        if something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5"
            @testset "lu (square, macOS 15.5+)" begin
                M = sprandn(18, 18, 0.3) + 10I
                b = rand(18)
                f = lu(AASparseMatrix(M))
                @test isapprox(solve(f, b), Matrix(M) \ b; rtol = 1e-7)
            end
        end

        @testset "does not pirate Julia's sparse lu" begin
            # Loading AppleAccelerate must not override Julia's UMFPACK lu for CSC.
            m = which(LinearAlgebra.lu, Tuple{SparseMatrixCSC{Float64,Int}})
            @test parentmodule(m) !== AppleAccelerate
        end
    end

    # Regression for the workspace-taking SparseConvertFromCoord dispatch: the
    # Float32 method must call the `float` C symbol and Float64 the `double` one.
    # A swap (the bug that was fixed) would make the Float32 path read 8 bytes per
    # element from a Float32 array — garbage values and an out-of-bounds read — so
    # a functional coordinate→CSC round-trip catches it for both element types.
    @testset "SparseConvertFromCoord workspace dispatch::$T" for T in (Float32, Float64)
        AA = AppleAccelerate
        Mref = T[10 0 30; 0 20 0; 40 0 50]
        rows, cols = size(Mref)
        # Coordinate (COO) triplets, 0-based indices as Accelerate expects.
        rowidx = Cint[0, 2, 1, 0, 2]
        colidx = Cint[0, 0, 1, 2, 2]
        vals   = T[10, 40, 20, 30, 50]
        nnz = length(vals)
        blockSize = 1

        # Caller-owned storage/workspace, sized per Accelerate's Solve.h contract.
        storage_bytes = 48 + (cols + 1) * sizeof(Clong) + nnz * sizeof(Cint) +
                        nnz * blockSize * blockSize * sizeof(T)
        storage   = Vector{UInt8}(undef, storage_bytes)
        workspace = Vector{UInt8}(undef, rows * sizeof(Cint))

        dense = GC.@preserve rowidx colidx vals storage workspace begin
            sm = AA.SparseConvertFromCoord(
                Cint(rows), Cint(cols), Clong(nnz), Cuchar(blockSize),
                AA.ATT_ORDINARY,
                pointer(rowidx), pointer(colidx), pointer(vals),
                Ptr{Cvoid}(pointer(storage)), Ptr{Cvoid}(pointer(workspace)))
            # The returned CSC arrays point into `storage`; keep it alive while reading.
            colStarts = unsafe_wrap(Array, sm.structure.columnStarts, cols + 1)
            rowInds   = unsafe_wrap(Array, sm.structure.rowIndices, nnz)
            dataOut   = unsafe_wrap(Array, sm.data, nnz)
            D = zeros(T, rows, cols)
            for c in 1:cols
                for k in (colStarts[c] + 1):colStarts[c + 1]   # colStarts are 0-based
                    D[rowInds[k] + 1, c] += dataOut[k]
                end
            end
            D
        end
        @test dense ≈ Mref
    end

    # COO -> CSC constructor built on the workspace SparseConvertFromCoord.
    @testset "AASparseMatrix from COO triplets::$T" for T in (Float32, Float64)
        # Random reference via SparseArrays.sparse, then rebuild from its triplets.
        ref = sprandn(T, 12, 9, 0.3)
        I, J, Vv = findnz(ref)
        A = AASparseMatrix(I, J, Vv, 12, 9)
        @test Matrix(A) ≈ Matrix(ref)
        # Functional check: matches a dense multiply.
        x = randn(T, 9)
        @test A * x ≈ Matrix(ref) * x rtol = sqrt(eps(T))

        # Duplicate coordinates are summed (like SparseArrays.sparse).
        Ad = AASparseMatrix(Int[1, 1, 2], Int[1, 1, 2], T[2, 3, 5], 2, 2)
        @test Matrix(Ad) ≈ T[5 0; 0 5]

        # Unsorted triplets (Accelerate's workspace variant needs column-sorted
        # input; the constructor sorts internally) with a duplicate that must sum.
        Iu = [3, 1, 2, 3, 1]; Ju = [3, 1, 2, 3, 3]; Vu = T[7, 10, 20, 23, 5]  # (3,3): 7+23
        Au = AASparseMatrix(Iu, Ju, Vu, 3, 3)
        @test Matrix(Au) ≈ Matrix(sparse(Iu, Ju, Vu, 3, 3))
        @test SparseMatrixCSC(Au) ≈ sparse(Iu, Ju, Vu, 3, 3)

        # Input validation.
        @test_throws DimensionMismatch AASparseMatrix(Int[1, 2], Int[1], T[1, 2], 2, 2)
        @test_throws ArgumentError AASparseMatrix(Int[1, 3], Int[1, 1], T[1, 2], 2, 2)  # row OOR
        @test_throws ArgumentError AASparseMatrix(Int[1, 1], Int[1, 3], T[1, 2], 2, 2)  # col OOR
    end

    @testset "iterative solvers" begin
        @testset "CG on SPD $T" for T in (Float32, Float64)
            rtol = T == Float32 ? 1e-2 : 1e-6
            n = 50
            M = sprandn(T, n, n, 0.1)
            A = M * M' + n * I                       # symmetric positive-definite
            Acsc = SparseMatrixCSC{T,Int64}(A)
            b = randn(T, n)
            xref = Matrix(Acsc) \ b
            Aaa = AppleAccelerate.AASparseMatrix(Acsc)
            x = AppleAccelerate.solve(Aaa, b; method = :cg,
                                      rtol = T == Float32 ? 1.0f-6 : 1e-10)
            @test isapprox(x, xref; rtol = rtol)
            # Also accepts a SparseMatrixCSC directly.
            x2 = AppleAccelerate.solve(Acsc, b; method = :cg,
                                       rtol = T == Float32 ? 1.0f-6 : 1e-10)
            @test isapprox(x2, xref; rtol = rtol)
        end

        @testset "GMRES on non-symmetric $T" for T in (Float32, Float64)
            rtol = T == Float32 ? 5e-2 : 1e-5
            n = 40
            A = sprandn(T, n, n, 0.1) + n * I       # square, non-symmetric
            @test A != A'                            # discriminating: not symmetric
            Acsc = SparseMatrixCSC{T,Int64}(A)
            b = randn(T, n)
            xref = Matrix(Acsc) \ b
            Aaa = AppleAccelerate.AASparseMatrix(Acsc)
            x = AppleAccelerate.solve(Aaa, b; method = :gmres, maxiter = 2000,
                                      rtol = T == Float32 ? 1.0f-7 : 1e-11)
            @test isapprox(x, xref; rtol = rtol)
        end

        @testset "LSMR on rectangular least-squares $T" for T in (Float32, Float64)
            rtol = T == Float32 ? 5e-2 : 1e-4
            m, n = 60, 30
            A = sprandn(T, m, n, 0.25)
            while rank(Matrix(A)) < n
                A = sprandn(T, m, n, 0.25)
            end
            Acsc = SparseMatrixCSC{T,Int64}(A)
            b = randn(T, m)
            xref = Matrix(Acsc) \ b                  # dense least-squares
            Aaa = AppleAccelerate.AASparseMatrix(Acsc)
            x = AppleAccelerate.solve(Aaa, b; method = :lsmr, maxiter = 4000,
                                      rtol = T == Float32 ? 1.0f-7 : 1e-11)
            @test isapprox(x, xref; rtol = rtol)
        end

        @testset "multiple right-hand sides $T" for T in (Float32, Float64)
            rtol = T == Float32 ? 1e-2 : 1e-6
            n = 30
            M = sprandn(T, n, n, 0.15)
            A = M * M' + n * I
            Acsc = SparseMatrixCSC{T,Int64}(A)
            B = randn(T, n, 3)
            Xref = Matrix(Acsc) \ B
            Aaa = AppleAccelerate.AASparseMatrix(Acsc)
            X = AppleAccelerate.solve(Aaa, B; method = :cg,
                                      rtol = T == Float32 ? 1.0f-6 : 1e-10)
            @test size(X) == (n, 3)
            @test isapprox(X, Xref; rtol = rtol)
        end

        @testset "guards" begin
            n = 10
            A = AppleAccelerate.AASparseMatrix(SparseMatrixCSC{Float64,Int64}(sprandn(n, n, 0.3) + n * I))
            @test_throws DimensionMismatch AppleAccelerate.solve(A, rand(n + 1); method = :cg)
            @test_throws ArgumentError AppleAccelerate.solve(A, rand(n); method = :bogus)
        end
    end

    @testset "preconditioners" begin
        @testset "diagonal preconditioner converges $T" for T in (Float32, Float64)
            rtol = T == Float32 ? 1e-2 : 1e-6
            n = 60
            # Poorly-scaled SPD system where Jacobi preconditioning clearly helps.
            M = sprandn(T, n, n, 0.1)
            D = Diagonal(T.(10 .^ range(0, 4; length = n)))
            A = D * (M * M' + n * I) * D
            A = (A + A') / 2
            Acsc = SparseMatrixCSC{T,Int64}(A)
            b = randn(T, n)
            xref = Matrix(Acsc) \ b
            Aaa = AppleAccelerate.AASparseMatrix(Acsc)
            # Symbol form.
            xp = AppleAccelerate.solve(Aaa, b; method = :cg, preconditioner = :diagonal,
                                       rtol = T == Float32 ? 1.0f-6 : 1e-10, maxiter = 5000)
            @test isapprox(xp, xref; rtol = rtol)
            # Opaque-handle form.
            P = AppleAccelerate.AAPreconditioner(Aaa; kind = :diagonal)
            xp2 = AppleAccelerate.solve(Aaa, b; method = :cg, preconditioner = P,
                                        rtol = T == Float32 ? 1.0f-6 : 1e-10, maxiter = 5000)
            @test isapprox(xp2, xref; rtol = rtol)
            Ps = AppleAccelerate.AAPreconditioner(Aaa; kind = :diagscaling)
            xp3 = AppleAccelerate.solve(Aaa, b; method = :cg, preconditioner = Ps,
                                        rtol = T == Float32 ? 1.0f-6 : 1e-10, maxiter = 5000)
            @test isapprox(xp3, xref; rtol = rtol)
        end

        @testset "guards" begin
            A = AppleAccelerate.AASparseMatrix(SparseMatrixCSC{Float64,Int64}(sprandn(8, 8, 0.4) + 8I))
            @test_throws ArgumentError AppleAccelerate.AAPreconditioner(A; kind = :bogus)
        end
    end

    @testset "preallocated workspace solve" begin
        @testset "out-of-place $T" for T in (Float32, Float64)
            rtol = T == Float32 ? sqrt(eps(Float32)) : 1e-9
            n = 25
            M = sprandn(T, n, n, 0.3) + n * I
            Mcsc = SparseMatrixCSC{T,Int64}(M)
            f = AppleAccelerate.AAFactorization(Mcsc)
            AppleAccelerate.factor!(f)
            b = randn(T, n)
            xref = Matrix(Mcsc) \ b
            ws = Vector{UInt8}(undef, AppleAccelerate.solve_workspace_size(f, 1))
            x = similar(b)
            AppleAccelerate.solve!(f, b, x, ws)
            @test isapprox(x, xref; rtol = rtol)
            # Reuse the same workspace + factorization for another RHS.
            b2 = randn(T, n); x2 = similar(b2)
            AppleAccelerate.solve!(f, b2, x2, ws)
            @test isapprox(x2, Matrix(Mcsc) \ b2; rtol = rtol)
        end

        @testset "in-place and multiple RHS $T" for T in (Float32, Float64)
            rtol = T == Float32 ? sqrt(eps(Float32)) : 1e-9
            n = 20
            M = sprandn(T, n, n, 0.3) + n * I
            Mcsc = SparseMatrixCSC{T,Int64}(M)
            f = AppleAccelerate.AAFactorization(Mcsc)
            AppleAccelerate.factor!(f)
            B = randn(T, n, 4)
            Xref = Matrix(Mcsc) \ B
            ws = Vector{UInt8}(undef, AppleAccelerate.solve_workspace_size(f, 4))
            xb = copy(B)
            AppleAccelerate.solve!(f, xb, ws)       # in-place
            @test isapprox(xb, Xref; rtol = rtol)
        end

        @testset "guards" begin
            n = 12
            f = AppleAccelerate.AAFactorization(SparseMatrixCSC{Float64,Int64}(sprandn(n, n, 0.3) + n * I))
            AppleAccelerate.factor!(f)
            small = Vector{UInt8}(undef, 0)
            @test_throws ArgumentError AppleAccelerate.solve!(f, rand(n), rand(n), small)
        end
    end

    @testset "subfactor extraction and application" begin
        @testset "R from QR: R*(R\\y) == y $T" for T in (Float32, Float64)
            tol = T == Float32 ? 1e-3 : 1e-8
            m, n = 40, 18
            A = sprandn(T, m, n, 0.3)
            while rank(Matrix(A)) < n
                A = sprandn(T, m, n, 0.3)
            end
            f = AppleAccelerate.AAFactorization(SparseMatrixCSC{T,Int64}(A))
            AppleAccelerate.factor!(f, AppleAccelerate.SparseFactorizationQR)
            R = AppleAccelerate.subfactor(f, AppleAccelerate.SparseSubfactorR)
            y = randn(T, n)
            x = R \ y                                # triangular solve R x = y
            @test isapprox(R * x, y; rtol = tol)     # multiply by R recovers y
            # RᵀR == AᵀA (both give the normal-equations matrix).
            e = zeros(T, n); e[3] = one(T)
            col = R * (R \ e)                        # == e (sanity of round trip)
            @test isapprox(col, e; rtol = tol)
        end

        @testset "Q from QR is orthogonal: Qᵀ(Qv) == v $T" for T in (Float32, Float64)
            tol = T == Float32 ? 1e-3 : 1e-8
            m, n = 45, 15
            A = sprandn(T, m, n, 0.3)
            while rank(Matrix(A)) < n
                A = sprandn(T, m, n, 0.3)
            end
            f = AppleAccelerate.AAFactorization(SparseMatrixCSC{T,Int64}(A))
            AppleAccelerate.factor!(f, AppleAccelerate.SparseFactorizationQR)
            Q = AppleAccelerate.subfactor(f, AppleAccelerate.SparseSubfactorQ)
            v = randn(T, n)
            Qv = Q * v                               # length m
            @test length(Qv) == m
            @test isapprox(norm(Qv), norm(v); rtol = tol)   # Q preserves the norm
            @test isapprox(Q \ Qv, v; rtol = tol)           # Qᵀ Q = I on the range
        end

        @testset "guards" begin
            f = AppleAccelerate.AAFactorization(SparseMatrixCSC{Float64,Int64}(sprandn(8, 8, 0.4) + 8I))
            AppleAccelerate.factor!(f, AppleAccelerate.SparseFactorizationQR)
            R = AppleAccelerate.subfactor(f, AppleAccelerate.SparseSubfactorR)
            m_, n_ = AppleAccelerate._subfactor_dimn(R._sub)
            @test_throws DimensionMismatch (R \ rand(m_ + 1))
        end
    end

    if something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5"
        @testset "partial LU update (macOS 15.5+)" begin
            @testset "matches full refactor $T" for T in (Float32, Float64)
                tol = T == Float32 ? 1e-3 : 1e-8
                n = 16
                A = sprandn(T, n, n, 0.3) + n * I
                Acsc = SparseMatrixCSC{T,Int64}(A)
                f = AppleAccelerate.AAFactorization(Acsc)
                AppleAccelerate.factor!(f, AppleAccelerate.SparseFactorizationLUUnpivoted)

                # Modify a handful of EXISTING stored entries, recording positions.
                Anew = copy(Acsc)
                upd = Tuple{Int,Int}[]
                for j in 1:n, k in Anew.colptr[j]:(Anew.colptr[j+1]-1)
                    if length(upd) < 4
                        Anew.nzval[k] += T(0.75)
                        push!(upd, (Anew.rowval[k], j))
                    end
                end

                AppleAccelerate.update_partial_lu!(f, upd, AppleAccelerate.AASparseMatrix(Anew))
                b = randn(T, n)
                x = AppleAccelerate.solve(f, b)
                @test isapprox(x, Matrix(Anew) \ b; rtol = tol)
                # it takes check, like refactor!
                @test AppleAccelerate.update_partial_lu!(f, upd, AppleAccelerate.AASparseMatrix(Acsc);
                                                         check = false) === f
                @test issuccess(f)
                @test isapprox(AppleAccelerate.solve(f, b), Matrix(Acsc) \ b; rtol = tol)
            end

            @testset "guards" begin
                n = 10
                # A QR (not LU) factorization must be rejected.
                fqr = AppleAccelerate.AAFactorization(SparseMatrixCSC{Float64,Int64}(sprandn(n, n, 0.3) + n * I))
                AppleAccelerate.factor!(fqr, AppleAccelerate.SparseFactorizationQR)
                Anew = SparseMatrixCSC{Float64,Int64}(sprandn(n, n, 0.3) + n * I)
                @test_throws ArgumentError AppleAccelerate.update_partial_lu!(
                    fqr, [(1, 1)], AppleAccelerate.AASparseMatrix(Anew))
            end
        end
    end

    @testset "factorization introspection" begin
        @testset "read options back $T" for T in (Float32, Float64)
            A = SparseMatrixCSC{T,Int64}(sprandn(12, 12, 0.4) + 12I)
            f = AppleAccelerate.AAFactorization(A)
            AppleAccelerate.factor!(f)
            no = AppleAccelerate.numeric_options(f)
            so = AppleAccelerate.symbolic_options(f)
            @test no isa AppleAccelerate.SparseNumericFactorOptions
            @test so isa AppleAccelerate.SparseSymbolicFactorOptions
            # Float uses the looser default pivot tolerance (0.1) vs double (0.01).
            @test no.pivotTolerance > 0
        end

        @testset "guards" begin
            f = AppleAccelerate.AAFactorization(SparseMatrixCSC{Float64,Int64}(sprandn(6, 6, 0.5) + 6I))
            @test_throws ArgumentError AppleAccelerate.numeric_options(f)   # not yet factored
        end
    end

    # Complex sparse support across the extended solver surface (macOS 15.5+).
    # Cross-validated against dense `\` / LinearAlgebra for both ComplexF32 and
    # ComplexF64. CG/Cholesky use Hermitian-positive-definite matrices;
    # GMRES/LU/LSMR use discriminating non-Hermitian matrices.
    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
    @testset "Complex extended surface" begin
        AA = AppleAccelerate

        # Build a Hermitian positive-definite complex sparse matrix.
        hpd(::Type{T}, n) where {T} = begin
            M = sprandn(T, n, n, 0.15)
            A = M * M' + n * I
            SparseMatrixCSC{T,Int64}((A + A') / 2)
        end

        @testset "COO constructor $T" for T in (ComplexF32, ComplexF64)
            rtol = T == ComplexF32 ? sqrt(eps(Float32)) : 1e-9
            ref = sprandn(T, 11, 8, 0.3)
            I, J, V = findnz(ref)
            A = AASparseMatrix(I, J, V, 11, 8)
            @test Matrix(A) ≈ Matrix(ref)
            x = randn(T, 8)
            @test A * x ≈ Matrix(ref) * x rtol = rtol
            # Duplicate coordinates are summed.
            Ad = AASparseMatrix(Int[1, 1, 2], Int[1, 1, 2], T[1+im, 2-im, 5], 2, 2)
            @test Matrix(Ad) ≈ T[3 0; 0 5]
            # Unsorted triplets round-trip through SparseArrays.sparse.
            Iu = [3, 1, 2, 3]; Ju = [3, 1, 2, 3]; Vu = T[7im, 10, 20, 3]  # (3,3): 7im+3
            Au = AASparseMatrix(Iu, Ju, Vu, 3, 3)
            @test SparseMatrixCSC(Au) ≈ sparse(Iu, Ju, Vu, 3, 3)
        end

        @testset "Hermitian Cholesky solve $T" for T in (ComplexF32, ComplexF64)
            rtol = T == ComplexF32 ? 1e-3 : 1e-8
            n = 24
            Acsc = hpd(T, n)
            Aaa = AASparseMatrix(Hermitian(Acsc, :L))
            @test ishermitian(Aaa)
            b = randn(T, n)
            xref = Matrix(Acsc) \ b
            f = AA.cholesky(Aaa)          # dispatches to Hermitian factorization
            @test isapprox(AA.solve(f, b), xref; rtol = rtol)
            @test isapprox(f \ b, xref; rtol = rtol)
        end

        @testset "CG on Hermitian-PD $T" for T in (ComplexF32, ComplexF64)
            rtol = T == ComplexF32 ? 1e-2 : 1e-6
            n = 40
            Acsc = hpd(T, n)
            b = randn(T, n)
            xref = Matrix(Acsc) \ b
            x = AA.solve(AASparseMatrix(Acsc), b; method = :cg,
                         rtol = T == ComplexF32 ? 1.0f-6 : 1e-11, maxiter = 5000)
            @test isapprox(x, xref; rtol = rtol)
            # Also accepts a SparseMatrixCSC directly.
            @test isapprox(AA.solve(Acsc, b; method = :cg,
                           rtol = T == ComplexF32 ? 1.0f-6 : 1e-11, maxiter = 5000),
                           xref; rtol = rtol)
            # Diagonal preconditioner also converges.
            P = AA.AAPreconditioner(AASparseMatrix(Acsc); kind = :diagonal)
            xp = AA.solve(AASparseMatrix(Acsc), b; method = :cg, preconditioner = P,
                          rtol = T == ComplexF32 ? 1.0f-6 : 1e-11, maxiter = 5000)
            @test isapprox(xp, xref; rtol = rtol)
        end

        @testset "LU + GMRES on non-Hermitian $T" for T in (ComplexF32, ComplexF64)
            rtol = T == ComplexF32 ? 5e-2 : 1e-5
            n = 30
            A = sprandn(T, n, n, 0.15) + n * I     # square, non-Hermitian
            @test A != A'                           # discriminating
            Acsc = SparseMatrixCSC{T,Int64}(A)
            Aaa = AASparseMatrix(Acsc)
            b = randn(T, n)
            xref = Matrix(Acsc) \ b
            # Direct LU (default for square non-Hermitian on 15.5+).
            f = AA.lu(Aaa)
            @test isapprox(AA.solve(f, b), xref; rtol = T == ComplexF32 ? 1e-3 : 1e-9)
            # GMRES.
            xg = AA.solve(Aaa, b; method = :gmres, maxiter = 3000,
                          rtol = T == ComplexF32 ? 1.0f-7 : 1e-12)
            @test isapprox(xg, xref; rtol = rtol)
        end

        @testset "QR + LSMR on rectangular $T" for T in (ComplexF32, ComplexF64)
            rtol = T == ComplexF32 ? 5e-2 : 1e-4
            m, n = 48, 20
            A = sprandn(T, m, n, 0.3)
            while rank(Matrix(A)) < n
                A = sprandn(T, m, n, 0.3)
            end
            Acsc = SparseMatrixCSC{T,Int64}(A)
            Aaa = AASparseMatrix(Acsc)
            b = randn(T, m)
            xref = Matrix(Acsc) \ b                 # dense least-squares
            f = AA.qr(Aaa)
            @test isapprox(AA.solve(f, b), xref; rtol = T == ComplexF32 ? 1e-2 : 1e-7)
            xl = AA.solve(Aaa, b; method = :lsmr, maxiter = 6000,
                          rtol = T == ComplexF32 ? 1.0f-7 : 1e-12)
            @test isapprox(xl, xref; rtol = rtol)
        end

        @testset "preallocated workspace solve $T" for T in (ComplexF32, ComplexF64)
            rtol = T == ComplexF32 ? sqrt(eps(Float32)) : 1e-9
            n = 22
            Acsc = SparseMatrixCSC{T,Int64}(sprandn(T, n, n, 0.3) + n * I)
            f = AA.AAFactorization(Acsc); AA.factor!(f)
            B = randn(T, n, 3)
            Xref = Matrix(Acsc) \ B
            ws = Vector{UInt8}(undef, AA.solve_workspace_size(f, 3))
            X = similar(B)
            AA.solve!(f, B, X, ws)
            @test isapprox(X, Xref; rtol = rtol)
            xb = copy(B)
            AA.solve!(f, xb, ws)                    # in-place
            @test isapprox(xb, Xref; rtol = rtol)
        end

        @testset "subfactor R/Q from QR $T" for T in (ComplexF32, ComplexF64)
            tol = T == ComplexF32 ? 1e-3 : 1e-8
            m, n = 36, 14
            A = sprandn(T, m, n, 0.3)
            while rank(Matrix(A)) < n
                A = sprandn(T, m, n, 0.3)
            end
            f = AA.AAFactorization(SparseMatrixCSC{T,Int64}(A))
            AA.factor!(f, AA.SparseFactorizationQR)
            R = AA.subfactor(f, AA.SparseSubfactorR)
            y = randn(T, n)
            @test isapprox(R * (R \ y), y; rtol = tol)
            Q = AA.subfactor(f, AA.SparseSubfactorQ)
            v = randn(T, n)
            Qv = Q * v
            @test length(Qv) == m
            @test isapprox(norm(Qv), norm(v); rtol = tol)   # Q is an isometry
            @test isapprox(Q \ Qv, v; rtol = tol)           # Qᴴ Q = I on the range
        end

        @testset "partial LU update $T" for T in (ComplexF32, ComplexF64)
            tol = T == ComplexF32 ? 1e-3 : 1e-8
            n = 16
            Acsc = SparseMatrixCSC{T,Int64}(sprandn(T, n, n, 0.3) + n * I)
            f = AA.AAFactorization(Acsc)
            AA.factor!(f, AA.SparseFactorizationLUUnpivoted)
            Anew = copy(Acsc)
            upd = Tuple{Int,Int}[]
            for j in 1:n, k in Anew.colptr[j]:(Anew.colptr[j+1]-1)
                if length(upd) < 4
                    Anew.nzval[k] += T(0.75) + T(0.25)im
                    push!(upd, (Anew.rowval[k], j))
                end
            end
            AA.update_partial_lu!(f, upd, AASparseMatrix(Anew))
            b = randn(T, n)
            @test isapprox(AA.solve(f, b), Matrix(Anew) \ b; rtol = tol)
        end

        @testset "numeric_options $T" for T in (ComplexF32, ComplexF64)
            Acsc = SparseMatrixCSC{T,Int64}(sprandn(T, 10, 10, 0.4) + 10I)
            f = AA.AAFactorization(Acsc); AA.factor!(f)
            no = AA.numeric_options(f)
            @test no isa AA.SparseNumericFactorOptions
            @test no.pivotTolerance > 0
        end

        @testset "guards" begin
            n = 10
            A = AASparseMatrix(SparseMatrixCSC{ComplexF64,Int64}(sprandn(ComplexF64, n, n, 0.3) + n * I))
            @test_throws DimensionMismatch AA.solve(A, rand(ComplexF64, n + 1); method = :cg)
            @test_throws ArgumentError AA.solve(A, rand(ComplexF64, n); method = :bogus)
            @test_throws ArgumentError AA.AAPreconditioner(A; kind = :bogus)
        end
    end

    # One-call entry points that take a SparseMatrixCSC directly (any index type,
    # any numeric eltype), cross-checked against dense `\`.
    @testset "SparseMatrixCSC entry points" begin
        AA = AppleAccelerate
        lu_ok = something(AA.get_macos_version(), v"0.0.0") >= v"15.5"
        n = 40
        R = sprandn(n, n, 0.15)
        Aspd = R * R' + n * I                       # symmetric positive-definite
        Agen = sprandn(n, n, 0.15) + n * I          # square, non-symmetric
        Arect = sprandn(n + 15, n, 0.3)             # tall, least squares
        evs = eigvals(Symmetric(Matrix(Aspd)))
        Aind = Aspd - (evs[n÷2] + evs[n÷2+1]) / 2 * I   # symmetric indefinite: shift mid-spectrum

        @testset "AASparseMatrix from any index / element type" begin
            for Ti in (Int32, Int64), Tv in (Float32, Float64)
                S = SparseMatrixCSC{Tv,Ti}(Agen)
                M = AASparseMatrix(S)
                @test eltype(M) == Tv
                @test SparseMatrixCSC(M) ≈ S
            end
            Sint = sparse([1, 2, 3, 1], [1, 2, 3, 3], [4, 5, 6, 1])       # Int values
            @test eltype(AASparseMatrix(Sint)) == Float64
            @test SparseMatrixCSC(AASparseMatrix(Sint)) == Sint
            @test eltype(AASparseMatrix(SparseMatrixCSC{Float16,Int32}(Agen))) == Float64
            @test eltype(AASparseMatrix(sparse([1, 2], [1, 2], Complex{Int}[1+2im, 3]))) == ComplexF64
            @test AAFactorization(SparseMatrixCSC{Float64,Int32}(Agen)) isa AAFactorization{Float64}
        end

        @testset "factor $T / $Ti" for T in (Float32, Float64), Ti in (Int32, Int64)
            tol = T == Float32 ? 1e-2 : 1e-9
            b = rand(T, n)
            S = SparseMatrixCSC{T,Ti}(Aspd)
            for kind in (:auto, :cholesky, :ldlt, :qr, AA.SparseFactorizationLDLTSBK)
                f = AA.factor(S, kind)
                @test f isa AAFactorization{T}
                @test f._factorization.status == AA.SparseStatusOk
                @test solve(f, b) ≈ Matrix(S) \ b rtol = tol
            end
            @test AA.factor(S)._factorization.symbolicFactorization.type == AA.SparseFactorizationCholesky
            G = SparseMatrixCSC{T,Ti}(Agen)
            if lu_ok
                # libSparse resolves the generic LU request to a concrete LU variant
                @test AA._is_lu_kind(AA.factor(G)._factorization.symbolicFactorization.type)
                @test solve(AA.factor(G, :lu), b) ≈ Matrix(G) \ b rtol = tol
            end
            @test AA.factor(G, :qr) \ b ≈ Matrix(G) \ b rtol = tol
            # rectangular: least squares through QR
            Rm = SparseMatrixCSC{T,Ti}(Arect); br = rand(T, n + 15)
            @test solve(AA.factor(Rm), br) ≈ Matrix(Rm) \ br rtol = 10tol
            # an already-wrapped matrix works too
            @test solve(AA.factor(AASparseMatrix(Symmetric(S, :L)), :cholesky), b) ≈ Matrix(S) \ b rtol = tol
        end

        @testset "factor guards" begin
            @test_throws ArgumentError AA.factor(Aspd, :bogus)
            # Cholesky of a non-symmetric matrix is rejected by libSparse
            @test_throws Exception AA.factor(Agen, :cholesky)
        end

        @testset "solve(A::SparseMatrixCSC, b)" begin
            b = rand(n); B = rand(n, 3)
            @test solve(Aspd, b) ≈ Matrix(Aspd) \ b
            @test solve(Aspd, B) ≈ Matrix(Aspd) \ B
            @test solve(Aspd, b; kind = :ldlt) ≈ Matrix(Aspd) \ b
            @test solve(AASparseMatrix(Aspd), b) ≈ Matrix(Aspd) \ b
            @test solve(Arect, rand(n + 15)) isa Vector{Float64}
            # index / element type promotion
            S32 = SparseMatrixCSC{Float64,Int32}(Aspd)
            @test solve(S32, b) ≈ Matrix(Aspd) \ b
            x = solve(SparseMatrixCSC{Float32,Int32}(Aspd), b)          # F32 matrix, F64 rhs
            @test x isa Vector{Float64}
            @test x ≈ Matrix(Aspd) \ b rtol = 1e-5
            bi = collect(1:n)                                           # integer rhs
            @test solve(Aspd, bi) ≈ Matrix(Aspd) \ bi
            @test solve(Aspd, view(B, :, 2)) ≈ Matrix(Aspd) \ B[:, 2]
            # iterative methods keep working, now for any index type
            @test solve(S32, b; method = :cg, rtol = 1e-10, maxiter = 500) ≈ Matrix(Aspd) \ b rtol = 1e-6
            @test_throws ArgumentError solve(Aspd, b; method = :bogus)
            @test_throws DimensionMismatch solve(Aspd, rand(n + 1))
        end

        @testset "mul! $T" for T in (Float32, Float64)
            S = SparseMatrixCSC{T,Int64}(Arect)                          # non-square
            M = AASparseMatrix(S)
            x = rand(T, n); X = rand(T, n, 3)
            y = fill(T(NaN), n + 15); Y = fill(T(NaN), n + 15, 3)
            @test mul!(y, M, x) === y
            @test y ≈ S * x
            @test mul!(Y, M, X) ≈ S * X
            y0 = rand(T, n + 15); Y0 = rand(T, n + 15, 3)
            for (α, β) in ((2, 0), (2, 1), (-1.5, 0.5), (1, 0))
                @test mul!(copy(y0), M, x, α, β) ≈ α * (S * x) + β * y0
                @test mul!(copy(Y0), M, X, α, β) ≈ α * (S * X) + β * Y0
            end
            # β = 0 must overwrite, not propagate, NaNs already in the output
            @test mul!(fill(T(NaN), n + 15), M, x, 1, 0) ≈ S * x
            # transpose view: n ← n+15
            @test mul!(zeros(T, n), transpose(M), y0) ≈ transpose(S) * y0
            @test_throws DimensionMismatch mul!(zeros(T, n), M, x)
            @test_throws DimensionMismatch mul!(zeros(T, n + 15, 2), M, X)
        end

        @testset "inertia $T" for T in (Float32, Float64)
            Sind = SparseMatrixCSC{T,Int64}(Aind)
            ev = eigvals(Symmetric(Matrix{Float64}(Aind)))
            for kind in (:ldlt, AA.SparseFactorizationLDLT, AA.SparseFactorizationLDLTTPP)
                ine = AA.inertia(AA.factor(Sind, kind))
                @test ine.positive == count(>(0), ev)
                @test ine.negative == count(<(0), ev)
                @test ine.zero == 0
                @test ine.positive > 0 && ine.negative > 0          # discriminating input
            end
            pd = AA.inertia(AA.factor(SparseMatrixCSC{T,Int64}(Aspd), :ldlt))
            @test pd == (positive = n, zero = 0, negative = 0)
            @test_throws ArgumentError AA.inertia(AA.factor(Sind, :qr))          # not LDLᵀ
            # libSparse only reports inertia for the TPP variant
            @test_throws ArgumentError AA.inertia(AA.factor(Sind, AA.SparseFactorizationLDLTSBK))
            @test_throws ArgumentError AA.inertia(AAFactorization(Sind))         # not factored
        end

        lu_ok && @testset "complex" begin
            H = sprandn(ComplexF64, n, n, 0.15); H = H * H' + n * I
            bc = rand(ComplexF64, n)
            Hi = SparseMatrixCSC{ComplexF64,Int32}(H)
            @test solve(Hi, bc) ≈ Matrix(H) \ bc
            @test solve(H, rand(n)) isa Vector{ComplexF64}                       # real rhs promotes
            @test AA.factor(Hi)._factorization.symbolicFactorization.type == AA.SparseFactorizationCholesky
            shifted = H - 2n * I
            ine = AA.inertia(AA.factor(shifted, :ldlt))
            ev = eigvals(Hermitian(Matrix(shifted)))
            @test (ine.positive, ine.negative) == (count(>(0), ev), count(<(0), ev))
            M = AASparseMatrix(H); xc = rand(ComplexF64, n); yc = rand(ComplexF64, n)
            @test mul!(copy(yc), M, xc, 2 - im, 0.5im) ≈ (2 - im) * (H * xc) + 0.5im * yc
        end
    end

    @testset "factorization options $T" for T in (Float32, Float64)
        AA = AppleAccelerate
        n = 30
        # symmetric indefinite, deterministic
        K = spdiagm(-1 => ones(n - 1), 0 => [(-1)^i * (2 + i / n) for i in 1:n], 1 => ones(n - 1),
                    -5 => fill(0.3, n - 5), 5 => fill(0.3, n - 5))
        S = SparseMatrixCSC{T,Int64}(K)
        b = rand(T, n)
        tol = T == Float32 ? 1e-3 : 1e-8
        # the defaults are libSparse's, as before
        f0 = AA.factor(S, :ldlt)
        d, o0 = AA.SparseNumericFactorOptions(T), AA.numeric_options(f0)
        @test (o0.scalingMethod, o0.pivotTolerance, o0.zeroTolerance) ==
              (d.scalingMethod, d.pivotTolerance, d.zeroTolerance)
        @test AA.symbolic_options(f0).orderMethod == AA.SparseOrderDefault
        for order in (AA.SparseOrderDefault, AA.SparseOrderAMD, AA.SparseOrderMetis),
                scaling in (AA.SparseScalingDefault, AA.SparseScalingUser)
            f = AA.factor(S, :ldlt; order, scaling, pivot_tolerance = 0.5, zero_tolerance = 1e-12)
            @test AA.symbolic_options(f).orderMethod == order
            o = AA.numeric_options(f)
            @test (o.scalingMethod, o.pivotTolerance, o.zeroTolerance) == (scaling, 0.5, 1e-12)
            @test Matrix(K) * AA.solve(f, b) ≈ b rtol = tol
        end
        # factor! with options on an unfactored AAFactorization
        f = AAFactorization(S)
        AA.factor!(f, AA.SparseFactorizationLDLTTPP; pivot_tolerance = 0.25)
        @test AA.numeric_options(f).pivotTolerance == 0.25
        # refactor! changes the numeric options and keeps those not given
        f = AA.factor(S, :ldlt; order = AA.SparseOrderAMD, zero_tolerance = 1e-12)
        S2 = copy(S); nonzeros(S2) .*= 2
        AA.refactor!(f, S2; pivot_tolerance = 0.5)
        o = AA.numeric_options(f)
        @test (o.pivotTolerance, o.zeroTolerance) == (0.5, 1e-12)
        @test AA.symbolic_options(f).orderMethod == AA.SparseOrderAMD
        @test 2 * Matrix(K) * AA.solve(f, b) ≈ b rtol = tol
        # the new options take effect: with a zero tolerance above every pivot, pivots
        # become zero (how many libSparse reports varies across macOS versions and
        # architectures); refactorizing without options keeps the new tolerance
        @test AA.inertia(f) == (positive = n ÷ 2, zero = 0, negative = n ÷ 2)
        AA.refactor!(f, S2; zero_tolerance = 1e3)
        @test AA.inertia(f).zero > 0
        AA.refactor!(f, S2)
        @test AA.inertia(f).zero > 0
        AA.refactor!(f, S2; zero_tolerance = 1e-12)
        @test AA.inertia(f) == (positive = n ÷ 2, zero = 0, negative = n ÷ 2)
        @test 2 * Matrix(K) * AA.solve(f, b) ≈ b rtol = tol

        # options passed to factor! on a computed factorization would not apply: they
        # throw, and are not stored, so that refactor! still sees them as a change
        f = AA.factor(S, :ldlt)
        @test_throws ArgumentError AA.factor!(f; zero_tolerance = 1e3)
        AA.factor!(f)                                          # no options: a no-op
        AA.refactor!(f, S; zero_tolerance = 1e3)
        @test AA.inertia(f).zero > 0

        # invalid options
        @test_throws ArgumentError AA.factor(S, :ldlt; pivot_tolerance = 0.9)
        @test_throws ArgumentError AA.factor(S, :ldlt; pivot_tolerance = -0.1)
        @test_throws ArgumentError AA.factor(S, :ldlt; zero_tolerance = -1)
        @test_throws MethodError AA.factor(S, :ldlt; pivot_tol = 0.1)   # unknown keyword
        f = AA.factor(S, :ldlt)
        @test_throws ArgumentError AA.refactor!(f, S; order = AA.SparseOrderAMD)
        @test_throws ArgumentError AA.refactor!(f, S; scaling = AA.SparseScalingHungarianScalingAndOrdering)
        @test_throws ArgumentError AA.refactor!(f, S; pivot_tolerance = 0.9)
        @test Matrix(K) * AA.solve(f, b) ≈ b rtol = tol   # a rejected call leaves f as it was
        @test AA.numeric_options(f).pivotTolerance == d.pivotTolerance

        # the LinearAlgebra spellings forward the options
        A = AASparseMatrix(tril(S), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE)
        g = ldlt(A; pivot_tolerance = 0.25)
        @test AA.numeric_options(g).pivotTolerance == 0.25
        ldlt!(g, S; zero_tolerance = 1e3)
        @test AA.inertia(g).zero > 0

        # the new-options path of refactor! for Cholesky and QR
        P = SparseMatrixCSC{T,Int64}(spdiagm(-1 => fill(-1.0, n - 1), 0 => fill(4.0, n), 1 => fill(-1.0, n - 1)))
        c = AA.factor(P, :cholesky)
        AA.refactor!(c, P; scaling = AA.SparseScalingEquilibriationInf, zero_tolerance = 1e-12)
        @test AA.numeric_options(c).scalingMethod == AA.SparseScalingEquilibriationInf
        @test Matrix(P) * AA.solve(c, b) ≈ b rtol = tol
        # a refactorization with new options that fails throws, and stores the failure,
        # since libSparse has replaced the numeric factors; refactor! recovers from it
        @test_throws PosDefException AA.refactor!(c, -P; zero_tolerance = 1e-10)
        @test !issuccess(c)
        AA.refactor!(c, P)
        @test AA.numeric_options(c).zeroTolerance == 1e-10
        @test Matrix(P) * AA.solve(c, b) ≈ b rtol = tol
        q = AA.factor(P, :qr)
        AA.refactor!(q, P; scaling = AA.SparseScalingEquilibriationInf)
        @test Matrix(P) * AA.solve(q, b) ≈ b rtol = tol

        # refactor! and the LinearAlgebra spellings take any index and element type
        P32 = SparseMatrixCSC{T,Int32}(2P)
        AA.refactor!(c, P32)
        @test 2 * Matrix(P) * AA.solve(c, b) ≈ b rtol = tol
        cholesky!(c, SparseMatrixCSC{Int,Int32}(round.(Int, 4P)); zero_tolerance = 1e-12)
        @test 4 * Matrix(P) * AA.solve(c, b) ≈ b rtol = tol
        U = P + sparse([1], [n], [T(0.5)], n, n)               # unsymmetric, for LU
        l = AA.factor(U, :lu)
        lu!(l, SparseMatrixCSC{T,Int32}(2U))
        @test 2 * Matrix(U) * AA.solve(l, b) ≈ b rtol = tol

        # Hungarian scaling and ordering (macOS 26+, LU only) is applied only by a full
        # factorization: a factorization that uses it refactorizes with its options unchanged
        if something(AA.get_macos_version(), v"0.0.0") >= v"26"
            G = SparseMatrixCSC{T,Int64}(K + sparse([1], [n], [0.5], n, n))
            h = AA.factor(G, :lu; scaling = AA.SparseScalingHungarianScalingAndOrdering)
            AA.refactor!(h, 2G)
            @test 2 * Matrix(G) * AA.solve(h, b) ≈ b rtol = tol
            @test_throws ArgumentError AA.refactor!(h, G; pivot_tolerance = 0.3)
            @test 2 * Matrix(G) * AA.solve(h, b) ≈ b rtol = tol    # left as it was
        end
    end

    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
    @testset "factorization options, complex Hermitian $T" for T in (ComplexF32, ComplexF64)
        AA = AppleAccelerate
        n = 20
        H = SparseMatrixCSC{T,Int64}(spdiagm(0 => fill(4.0, n)) + spdiagm(1 => fill(im, n - 1)) - spdiagm(-1 => fill(im, n - 1)))
        b = rand(T, n)
        tol = real(T) == Float32 ? 1e-3 : 1e-8
        f = AA.factor(H, :ldlt; pivot_tolerance = 0.25)
        @test AA.numeric_options(f).pivotTolerance == 0.25
        AA.refactor!(f, H; zero_tolerance = 1e3)
        @test AA.inertia(f).zero > 0
        AA.refactor!(f, H; zero_tolerance = 1e-12)
        @test AA.inertia(f) == (positive = n, zero = 0, negative = 0)
        @test Matrix(H) * AA.solve(f, b) ≈ b rtol = tol
    end
    @testset "a scaling vector $T" for T in (Float32, Float64, ComplexF32, ComplexF64)
        AA = AppleAccelerate
        T <: Complex && something(AA.get_macos_version(), v"0.0.0") < v"15.5" && continue
        Random.seed!(3)
        n = 8
        R = sprand(T, n, n, 0.4) + T(n) * I
        H = R + R' + 2n * I
        b = rand(T, n)
        for (A, M, kind, len) in ((AASparseMatrix(Hermitian(H, :L)), H, :cholesky, n),
                                  (AASparseMatrix(Hermitian(H, :L)), H, :ldlt, n),
                                  (AASparseMatrix(R), R, :lu, 2n))
            s = rand(len) .+ 1
            f = AA.factor(A, kind; scaling = s)
            @test AA.numeric_options(f).scalingMethod == AA.SparseScalingUser
            # what libSparse recorded
            @test AA.numeric_options(f) == AA._numeric_options(f._factorization)
            @test M * (f \ b) ≈ b
            s .= NaN                    # copied: changing it changes nothing
            AA.refactor!(f)
            @test M * (f \ b) ≈ b
            # one given to refactor! is kept, for the next refactorization
            AA.refactor!(f; scaling = rand(len) .+ 1)
            @test AA.numeric_options(f).scaling == pointer(f._scaling)
            GC.gc()
            AA.refactor!(f)
            @test M * (f \ b) ≈ b
            # libSparse reads it, in a new factorization and in a refactorization
            g = AA.factor(A, kind; scaling = fill(NaN, len), check = false)
            @test !issuccess(g) || any(isnan, g \ b)
            AA.refactor!(f; scaling = fill(NaN, len), check = false)
            @test !issuccess(f) || any(isnan, f \ b)
            AA.refactor!(f; scaling = rand(len) .+ 1)
            @test M * (f \ b) ≈ b
            # SparseScalingUser alone: no scaling
            AA.refactor!(f; scaling = AA.SparseScalingUser)
            @test M * (f \ b) ≈ b
            @test_throws DimensionMismatch AA.factor(A, kind; scaling = ones(len + 1))
            @test_throws DimensionMismatch AA.refactor!(f; scaling = ones(len - 1))
            @test M * (f \ b) ≈ b
        end
        @test_throws ArgumentError AA.factor(R, :qr; scaling = ones(2n))
        @test_throws ArgumentError AA.factor(R, AA.SparseFactorizationCholeskyAtA; scaling = ones(n))
        @test_throws ArgumentError AA.factor(R, :lu; scaling = Float64[])
    end

    @testset "refactor! guards: storage, QR of Hermitian storage, failed factor!" begin
        AA = AppleAccelerate
        n = 6
        K = spdiagm(-1 => ones(n - 1), 0 => [(-1)^i * 3.0 for i in 1:n], 1 => ones(n - 1))
        b = rand(n)
        L = AASparseMatrix(tril(K), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE)
        U = AASparseMatrix(triu(2K), AA.ATT_SYMMETRIC | AA.ATT_UPPER_TRIANGLE)
        f = AA.factor(L, :ldlt)
        # the other triangle has as many entries, but is a different matrix to libSparse
        @test_throws ArgumentError AA.refactor!(f, U)
        @test_throws ArgumentError AA.refactor!(f, U; pivot_tolerance = 0.3)
        @test_throws ArgumentError AA.refactor!(f, AASparseMatrix(tril(K)))  # ordinary storage
        @test Matrix(K) * AA.solve(f, b) ≈ b                               # left as it was
        AA.refactor!(f, AASparseMatrix(tril(2K), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE))
        @test 2 * Matrix(K) * AA.solve(f, b) ≈ b
        # a QR of a complex matrix stored as Hermitian refactorizes as a QR
        H = spdiagm(-1 => fill(1.0im, n - 1), 0 => fill(4.0 + 0im, n), 1 => fill(-1.0im, n - 1))
        Hl = AASparseMatrix(tril(H), AA.ATT_HERMITIAN | AA.ATT_LOWER_TRIANGLE)
        g = AA.factor(Hl, :qr)
        AA.refactor!(g, AASparseMatrix(tril(2H), AA.ATT_HERMITIAN | AA.ATT_LOWER_TRIANGLE))
        @test 2 * Matrix(H) * AA.solve(g, complex(b)) ≈ b
        # options are kept only once a factorization succeeds
        h = AA.AAFactorization(L)
        @test_throws Exception AA.factor!(h, AA.SparseFactorizationCholesky; pivot_tolerance = 0.3)
        @test h._numeric_options.pivotTolerance != 0.3
        # an infinite zero tolerance makes every pivot zero
        @test_throws ArgumentError AA.factor(L, :ldlt; zero_tolerance = Inf)
        # a transpose and an adjoint are different matrices; a SparseMatrixCSC is read
        # through the view of the factored matrix
        S = sparse(ComplexF64[4 1im 0; 2 5 1; 0 1im 6]); bc = complex(b[1:3])
        q = AA.factor(adjoint(AASparseMatrix(S)), :qr)
        @test_throws ArgumentError AA.refactor!(q, transpose(AASparseMatrix(2S)))
        @test_throws "adjoint" AA.refactor!(q, AASparseMatrix(2S))
        AA.refactor!(q, adjoint(AASparseMatrix(2S)))
        @test 2 * Matrix(S)' * AA.solve(q, bc) ≈ bc
        AA.refactor!(q, 3S)
        @test 3 * Matrix(S)' * AA.solve(q, bc) ≈ bc
        # a subfactor holds its own reference on the factors: refactor! with new options
        # releases f's old ones
        c = AA.factor(AASparseMatrix(tril(K + 8I), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE), :cholesky)
        sub = AA.subfactor(c, AA.SparseSubfactorL)
        y = sub * b
        AA.refactor!(c, AASparseMatrix(tril(2K + 16I), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE); pivot_tolerance = 0.3)
        GC.gc()
        @test sub * b == y
        # Hungarian scalings that libSparse mishandles for LDLᵀ and Cholesky
        if something(AA.get_macos_version(), v"0.0.0") >= v"26"
            @test_throws ArgumentError AA.factor(L, :ldlt; scaling = AA.SparseScalingHungarianScalingAndOrdering)
            @test_throws ArgumentError AA.factor(U, :ldlt; scaling = AA.SparseScalingHungarianScalingOnly)
            @test_throws ArgumentError AA.refactor!(AA.factor(U, :ldlt), U; scaling = AA.SparseScalingHungarianScalingOnly)
            @test Matrix(K) * AA.solve(AA.factor(L, :ldlt; scaling = AA.SparseScalingHungarianScalingOnly), b) ≈ b
        end
    end

    @testset "check = false and issuccess $T" for T in (Float32, Float64)
        AA = AppleAccelerate
        n = 20
        P = SparseMatrixCSC{T,Int64}(spdiagm(-1 => fill(-1.0, n - 1), 0 => fill(4.0, n), 1 => fill(-1.0, n - 1)))
        Nd = copy(P); nonzeros(Nd) .*= -1                       # negative definite
        b = rand(T, n)
        tol = T == Float32 ? 1e-4 : 1e-10
        # check = true (the default) throws, as before
        @test_throws PosDefException AA.factor(Nd, :cholesky)
        # check = false keeps the failed factorization
        f = AA.factor(Nd, :cholesky; check = false)
        @test !issuccess(f)
        # every way of using it throws the exception of its failure
        @test_throws PosDefException AA.solve(f, b)
        @test_throws PosDefException AA.solve!(f, copy(b))
        @test_throws PosDefException f \ b
        @test_throws PosDefException ldiv!(f, copy(b))
        @test_throws PosDefException ldiv!(similar(b), f, b)
        @test_throws PosDefException AA.factor!(f)            # check = true: it is not recomputed
        @test AA.factor!(f; check = false) === f
        @test_throws ArgumentError AA.numeric_options(f)
        @test_throws PosDefException AA.subfactor(f, AA.SparseSubfactorL)
        # the kind check of the LinearAlgebra spellings still applies
        @test_throws ArgumentError lu!(f, P)
        @test_throws ArgumentError ldlt!(f, P)
        # ... and refactor! reuses its symbolic factorization once the values change
        AA.refactor!(f, P)
        @test issuccess(f)
        # libSparse's record of the options is valid again after the recovery
        @test AA.numeric_options(f).pivotTolerance == AA.SparseNumericFactorOptions(T).pivotTolerance
        @test Matrix(P) * AA.solve(f, b) ≈ b rtol = tol
        # a failed refactor! is recorded, with or without check
        @test AA.refactor!(f, Nd; check = false) === f
        @test !issuccess(f)
        AA.refactor!(f, P)
        @test_throws PosDefException AA.refactor!(f, Nd)
        @test !issuccess(f)
        AA.refactor!(f, P; check = false)
        @test issuccess(f)
        # with changed options too
        AA.refactor!(f, Nd; pivot_tolerance = 0.5, check = false)
        @test !issuccess(f)
        AA.refactor!(f, P)
        @test issuccess(f)
        @test Matrix(P) * AA.solve(f, b) ≈ b rtol = tol
        # factor! on an AAFactorization
        g = AAFactorization(Nd)
        @test !issuccess(g)
        @test AA.factor!(g, AA.SparseFactorizationCholesky; check = false) === g
        @test !issuccess(g)
        # an unfactored AAFactorization still cannot be refactored
        @test_throws ArgumentError AA.refactor!(AAFactorization(P), P)
        # the LinearAlgebra spellings take check
        c = cholesky(AASparseMatrix(tril(Nd), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE); check = false)
        @test c isa AAFactorization && !issuccess(c)
        @test cholesky!(c, P; check = false) === c
        @test issuccess(c)
        # argument errors throw even with check = false
        @test_throws ArgumentError AA.factor(SparseMatrixCSC{T,Int64}(sparse(T[1 2; 3 4])), :cholesky; check = false)
        # a rectangular matrix: DimensionMismatch, as LinearAlgebra's cholesky and ldlt throw
        rect = SparseMatrixCSC{T,Int64}(sprandn(6, 4, 0.5))
        @test_throws DimensionMismatch AA.factor(rect, :cholesky; check = false)
        @test_throws DimensionMismatch AA.factor(rect, :ldlt)
        @test_throws DimensionMismatch AA.factor(rect, AA.SparseFactorizationLDLTUnpivoted)
    end

    @testset "check = false: QR and unpivoted LDLᵀ $T" for T in (Float32, Float64)
        AA = AppleAccelerate
        n = 10
        b = rand(T, n)
        tol = T == Float32 ? 1e-4 : 1e-10
        D = SparseMatrixCSC{T,Int64}(spdiagm(0 => T[i == 3 ? 0 : i for i in 1:n]))   # singular
        R = SparseMatrixCSC{T,Int64}(spdiagm(0 => T.(1:n)))                          # same pattern, regular
        # QR reports a singular matrix
        @test_throws SingularException AA.factor(D, :qr)
        q = AA.factor(D, :qr; check = false)
        @test !issuccess(q)
        @test_throws SingularException AA.solve(q, b)
        AA.refactor!(q, R)
        @test issuccess(q)
        @test Matrix(R) * AA.solve(q, b) ≈ b rtol = tol
        # unpivoted LDLᵀ reports a zero pivot
        @test_throws ZeroPivotException AA.factor(D, AA.SparseFactorizationLDLTUnpivoted)
        u = AA.factor(D, AA.SparseFactorizationLDLTUnpivoted; check = false)
        @test !issuccess(u)
        @test_throws ZeroPivotException AA.solve(u, b)
        AA.refactor!(u, R)
        @test issuccess(u)
        @test Matrix(R) * AA.solve(u, b) ≈ b rtol = tol
        # the pivoting LDLᵀ succeeds on the singular matrix: its inertia shows the zero pivot
        t = AA.factor(D, :ldlt)
        @test issuccess(t)
        @test AA.inertia(t) == (positive = n - 1, zero = 1, negative = 0)
    end

    @testset "check = false: structurally singular $T" for T in (Float32, Float64)
        AA = AppleAccelerate
        n = 10
        b = rand(T, n)
        S = SparseMatrixCSC{T,Int64}(spdiagm(0 => ones(T, n)))
        S[:, 3] .= 0
        dropzeros!(S)                                   # column 3 is empty
        # libSparse reports it through its error callback, and returns
        @test_throws SingularException AA.factor(S, :lu)
        @test AA._take_reported_error() === nothing
        f = AA.factor(S, :lu; check = false)
        @test !issuccess(f)
        @test_throws SingularException AA.solve(f, b)
        @test_throws SingularException f \ b
        # there is no symbolic factorization to reuse
        @test_throws "structurally singular" AA.refactor!(f, S)
        # the same for QR
        q = AA.factor(S, :qr; check = false)
        @test !issuccess(q)
        @test_throws SingularException AA.solve(q, b)
    end

    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
    @testset "check = false: complex Hermitian Cholesky $T" for T in (ComplexF32, ComplexF64)
        AA = AppleAccelerate
        n = 10
        H = SparseMatrixCSC{T,Int64}(spdiagm(0 => fill(4.0, n)) + spdiagm(1 => fill(im, n - 1)) - spdiagm(-1 => fill(im, n - 1)))
        b = rand(T, n)
        f = AA.factor(-H, :cholesky; check = false)
        @test !issuccess(f)
        AA.refactor!(f, H)
        @test issuccess(f)
        @test Matrix(H) * AA.solve(f, b) ≈ b rtol = (real(T) == Float32 ? 1e-4 : 1e-10)
    end

    @testset "failed factorizations are released" begin
        AA = AppleAccelerate
        # bytes in use in all malloc zones, where libSparse keeps its factors
        function malloc_in_use()
            GC.gc(); GC.gc()
            stats = zeros(UInt64, 4)    # malloc_statistics_t; size_in_use is at byte 8
            ccall(:malloc_zone_statistics, Cvoid, (Ptr{Cvoid}, Ptr{UInt64}), C_NULL, stats)
            return Int(stats[2])
        end
        n = 20000                       # Cholesky factors of about 2 MB
        S = tril(spdiagm(-1 => fill(-1.0, n - 1), 0 => fill(2.0, n), 1 => fill(-1.0, n - 1)))
        bad = -S
        A = AA.AASparseMatrix(Symmetric(copy(S), :L))
        f = AA.factor(A, :cholesky)
        b = rand(n)
        set!(M) = copyto!(AA.nonzeros(A), nonzeros(M))
        function cycle(k)
            # a failed in-place refactorization, then a new numeric factorization
            set!(bad); AA.refactor!(f, A; check = false)
            set!(S); AA.refactor!(f, A; check = false)
            # failed new numeric factorizations, which libSparse frees itself
            set!(bad)
            AA.refactor!(f, A; check = false, pivot_tolerance = 0.1)
            AA.refactor!(f, A; check = false, pivot_tolerance = 0.01)
            set!(S); AA.refactor!(f, A; check = false)
            # failed factorizations of a new matrix, thrown or kept
            @test_throws PosDefException AA.factor(AA.AASparseMatrix(Symmetric(bad, :L)), :cholesky)
            @test !issuccess(AA.factor(AA.AASparseMatrix(Symmetric(bad, :L)), :cholesky; check = false))
        end
        foreach(cycle, 1:3)
        before = malloc_in_use()
        foreach(cycle, 1:20)
        # they leaked about 8 MB per cycle
        @test malloc_in_use() - before < 20 * 2^20
        @test issuccess(f)
        @test Symmetric(S, :L) * (f \ b) ≈ b
    end

    # a scaling value that libSparse does not know: it reports a parameter error (on macOS
    # 26+; older versions accept it)
    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"26" &&
    @testset "refactor! keeps the factorization when libSparse rejects the options" begin
        AA = AppleAccelerate
        S = sparse(SymTridiagonal(fill(4.0, 20), fill(-1.0, 19)))
        f = AA.factor(S, :cholesky)
        b = rand(20)
        @test_throws ArgumentError AA.refactor!(f; scaling = Core.bitcast(AA.SparseScaling_t, 0x09))
        @test issuccess(f)
        @test AA.numeric_options(f).scalingMethod == AA.SparseScalingDefault
        @test S * (f \ b) ≈ b
    end

    @testset "in-place refactor! $T" for T in (Float32, Float64)
        AA = AppleAccelerate
        n = 40
        K = spdiagm(-1 => ones(n - 1), 0 => [(-1)^i * (2 + i / n) for i in 1:n], 1 => ones(n - 1),
                    -7 => fill(0.25, n - 7), 7 => fill(0.25, n - 7))
        K = SparseMatrixCSC{T,Int64}(K)
        b = rand(T, n)
        tol = T == Float32 ? 1e-3 : 1e-8
        half = (positive = n ÷ 2, zero = 0, negative = n ÷ 2)
        lower(S) = AASparseMatrix(tril(S), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE)
        A = lower(K)
        @test nonzeros(A) == nonzeros(tril(K))
        @test nonzeros(transpose(A)) === nonzeros(A)
        # update the values in place, then refactor! without a matrix
        f = AA.factor(A, :ldlt)
        nonzeros(A) .*= 3
        AA.refactor!(f)
        @test 3 * Matrix(K) * AA.solve(f, b) ≈ b rtol = tol
        @test AA.refactor!(f; check = false) === f
        # refactor!(f) takes options, and keeps them
        AA.refactor!(f; zero_tolerance = 1e3)
        @test AA.inertia(f).zero > 0
        AA.refactor!(f)
        @test AA.inertia(f).zero > 0
        AA.refactor!(f; zero_tolerance = 1e-12)
        @test AA.inertia(f) == half
        # after refactor!(f, B), f holds B: refactor!(f) uses its values, not A's
        B = lower(K)
        AA.refactor!(f, B)
        nonzeros(A) .*= 100
        AA.refactor!(f)
        @test Matrix(K) * AA.solve(f, b) ≈ b rtol = tol
        # an unsymmetric matrix, through LU
        U = K + sparse([1], [n], [T(0.5)], n, n)
        A = AASparseMatrix(U)
        @test nonzeros(A) == nonzeros(U)
        f = AA.factor(A, :lu)
        nonzeros(A) .*= 2
        AA.refactor!(f)
        @test 2 * Matrix(U) * AA.solve(f, b) ≈ b rtol = tol
        # the scratch of the in-place refactorization is kept, not allocated each time
        AA.refactor!(f)
        @test (@allocated AA.refactor!(f)) < 1024
    end

    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
    @testset "in-place Hermitian refactor! $T" for T in (ComplexF32, ComplexF64)
        AA = AppleAccelerate
        n = 20
        H = SparseMatrixCSC{T,Int64}(spdiagm(0 => fill(4.0, n)) + spdiagm(1 => fill(im, n - 1)) - spdiagm(-1 => fill(im, n - 1)))
        b = rand(T, n)
        tol = real(T) == Float32 ? 1e-3 : 1e-8
        A = AASparseMatrix(tril(H), AA.ATT_HERMITIAN | AA.ATT_LOWER_TRIANGLE)
        @test ishermitian(A)
        # with Cholesky: libSparse's complex Hermitian LDLᵀ refactorization can crash in
        # _SparseGetWorkspaceRequired (see the isolated "Hermitian LDLT refactor" test above)
        f = AA.factor(A, :cholesky)
        nonzeros(A) .*= 2
        AA.refactor!(f)
        @test 2 * Matrix(H) * AA.solve(f, b) ≈ b rtol = tol
    end

    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
    @testset "views that need a conjugation" begin
        AA = AppleAccelerate
        Random.seed!(5)
        n = 12
        A = sparse(sprandn(ComplexF64, n, n, 0.3) + 10I)
        H = A + A' + 40I
        C = A + transpose(A) + 40I
        M, HM, CM = AASparseMatrix(A), AASparseMatrix(tril(H), AA.ATT_HERMITIAN | AA.ATT_LOWER_TRIANGLE), AASparseMatrix(tril(C), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE)
        b = rand(ComplexF64, n)
        # libSparse would solve with the conjugate matrix: rejected
        for (X, kinds) in ((adjoint(M), (:lu, AA.SparseFactorizationLUTPP)),
                           (transpose(M), (:qr, AA.SparseFactorizationCholeskyAtA)),
                           (transpose(HM), (:cholesky, :ldlt, :qr)),
                           (adjoint(CM), (:ldlt,))), k in kinds
            @test_throws "without its conjugation" AA.factor(X, k)
        end
        # the views that libSparse factors correctly are still accepted
        for (X, D, kinds) in ((transpose(M), transpose(Matrix(A)), (:lu,)),
                              (adjoint(M), adjoint(Matrix(A)), (:qr,)),
                              (adjoint(HM), Matrix(H), (:cholesky, :ldlt))), k in kinds
            @test D * (AA.factor(X, k) \ b) ≈ b
        end
        # (libSparse factors a complex symmetric matrix that is not Hermitian on macOS 26+)
        AppleAccelerate.get_macos_version() >= v"26" &&
            @test Matrix(C) * (AA.factor(transpose(CM), :ldlt) \ b) ≈ b
        # CholeskyAtA of adjoint(A) solves (Aᴴ)ᴴ Aᴴ x = A Aᴴ x = b
        G = Matrix(A) * Matrix(A)'
        @test G * AA.solve(AA.factor(adjoint(M), AA.SparseFactorizationCholeskyAtA), b) ≈ b
    end

    @testset "LU of a transpose: several right-hand sides $T" for T in (Float64, ComplexF64)
        AA = AppleAccelerate
        T <: Complex && something(AA.get_macos_version(), v"0.0.0") < v"15.5" && continue
        Random.seed!(7)
        n = 12
        A = sparse(sprandn(T, n, n, 0.3) + 10I)
        B = rand(T, n, 3)
        for k in (:lu, AA.SparseFactorizationLUUnpivoted, AA.SparseFactorizationLUSPP,
                  AA.SparseFactorizationLUTPP)
            f = AA.factor(transpose(AASparseMatrix(A)), k)
            At = transpose(Matrix(A))
            @test At * (f \ B) ≈ B
            @test At * AA.solve(f, B) ≈ B
            @test At * AA.solve!(f, copy(B)) ≈ B
            @test At * ldiv!(similar(B), f, B) ≈ B
            ws = Vector{UInt8}(undef, AA.solve_workspace_size(f, 3))
            @test At * AA.solve!(f, B, similar(B), ws) ≈ B
            @test At * AA.solve!(f, copy(B), ws) ≈ B
        end
    end

    @testset "transpose and adjoint solves $T" for T in (Float32, Float64, ComplexF32, ComplexF64)
        AA = AppleAccelerate
        T <: Complex && something(AA.get_macos_version(), v"0.0.0") < v"15.5" && continue
        Random.seed!(5)
        n = 12
        R = sprand(T, n, n, 0.3) + T(n) * I
        H = R + R' + 2n * I
        Tl = sprand(T, n + 6, n, 0.3) + [T(n) * I; spzeros(T, 6, n)]
        # (the matrix given to factor, the matrix it solves with, the kind)
        cases = Any[(AASparseMatrix(R), R, :lu), (transpose(AASparseMatrix(R)), transpose(R), :lu),
            (AASparseMatrix(R), R, :qr), (AASparseMatrix(Tl), Tl, :qr),
            (AASparseMatrix(sparse(Tl')), sparse(Tl'), :qr), (adjoint(AASparseMatrix(Tl)), Tl', :qr),
            (AASparseMatrix(Hermitian(H, :L)), H, :cholesky),
            (AASparseMatrix(Hermitian(H, :U)), H, :ldlt),
            (AASparseMatrix(Hermitian(H, :L)), H, AA.SparseFactorizationLDLTTPP),
            (AASparseMatrix(Tl), Tl' * Tl, AA.SparseFactorizationCholeskyAtA)]
        if T <: Complex
            push!(cases, (adjoint(AASparseMatrix(R)), R', :qr),
                  (adjoint(AASparseMatrix(Hermitian(H, :L))), H, :cholesky))
            # (libSparse factors a complex symmetric matrix that is not Hermitian on macOS 26+)
            if something(AA.get_macos_version(), v"0.0.0") >= v"26"
                Sy = R + transpose(R) + 2n * I
                push!(cases, (AASparseMatrix(Symmetric(Sy, :L)), Sy, :ldlt))
            end
        else
            push!(cases, (adjoint(AASparseMatrix(R)), R', :lu))
        end
        for (A, M, kind) in cases, op in (transpose, adjoint)
            f = AA.factor(A, kind)
            Mop = Matrix(op(M))
            @test size(op(f)) == size(Mop)
            for B in (rand(T, size(Mop, 1)), rand(T, size(Mop, 1), 3))
                X = Mop \ B
                @test op(f) \ B ≈ X
                @test ldiv!(similar(X), op(f), B) ≈ X
                # in place: a vector of max(size(A)...) elements, or a matrix if square
                m = max(size(Mop)..., size(f.matrixObj)...)
                if B isa Vector
                    @test ldiv!(op(f), [B; zeros(T, m - length(B))]) ≈ X
                elseif size(f.matrixObj, 1) == size(f.matrixObj, 2)
                    @test ldiv!(op(f), copy(B)) ≈ X
                else
                    @test_throws ArgumentError ldiv!(op(f), copy(B))
                end
            end
        end
        # computed on first use, and the size of the system solved
        f = AAFactorization(R)
        b = rand(T, n)
        @test transpose(R) * (transpose(f) \ b) ≈ b
        c = AA.factor(Tl, AA.SparseFactorizationCholeskyAtA)
        @test size(c) == (n, n) && size(c, 2) == n && size(c, 3) == 1
        q = AA.factor(Tl, :qr)
        @test size(q) == size(Tl) && size(q, 1) == n + 6 && size(q, 2) == n
        @test_throws DimensionMismatch AA.factor(Tl, :qr)' \ rand(T, n + 6)
        @test_throws DimensionMismatch ldiv!(zeros(T, n), AA.factor(Tl, :qr)', rand(T, n))
        # an in-place solve that throws leaves the right-hand side as it was, also when
        # it solves through the conjugate (the transpose of a complex Hermitian matrix)
        short = rand(T, n - 1)
        saved = copy(short)
        @test_throws DimensionMismatch ldiv!(transpose(AA.factor(AASparseMatrix(Hermitian(H, :L)))), short)
        @test short == saved
        # an in-place solve of a square system checks the rows of the right-hand side
        for kind in (:qr, :lu, :cholesky, :ldlt)
            g = AA.factor(kind in (:qr, :lu) ? AASparseMatrix(R) : AASparseMatrix(Hermitian(H, :L)), kind)
            for op in (identity, transpose, adjoint), xb in (rand(T, n - 1, 2), rand(T, n + 1, 2), rand(T, n + 1))
                @test_throws DimensionMismatch ldiv!(op(g), copy(xb))
            end
        end
        # a failed factorization throws, as for the solves with it
        bad = AA.factor(AASparseMatrix(Hermitian(-H, :L)), :cholesky; check = false)
        @test_throws PosDefException bad' \ b
        @test_throws PosDefException ldiv!(transpose(bad), copy(b))
    end

    @testset "rectangular solves and CholeskyAtA" begin
        AA = AppleAccelerate
        Random.seed!(11)
        W = sprandn(4, 7, 0.6) + sparse(1:4, 1:4, 5.0, 4, 7)          # wide
        Tl = sprandn(9, 5, 0.6) + sparse(1:5, 1:5, 5.0, 9, 5)         # tall
        # f \ b works wherever solve does
        q = AA.factor(W, :qr)
        bw = rand(4)
        @test Matrix(W) * (q \ bw) ≈ bw
        @test q \ bw ≈ AA.solve(q, bw)
        qt = AA.factor(Tl, :qr)
        Bt = rand(9, 2)
        @test qt \ Bt ≈ Matrix(Tl) \ Bt
        # CholeskyAtA solves AᵀA x = b, with b of length size(A, 2)
        c = AA.factor(Tl, AA.SparseFactorizationCholeskyAtA)
        G = Matrix(Tl)' * Matrix(Tl)
        b5, B5 = rand(5), rand(5, 2)
        @test G * AA.solve(c, b5) ≈ b5
        @test G * (c \ B5) ≈ B5
        @test G * ldiv!(zeros(5), c, b5) ≈ b5
        ws = Vector{UInt8}(undef, AA.solve_workspace_size(c, 2))
        @test G * AA.solve!(c, B5, zeros(5, 2), ws) ≈ B5
        @test_throws DimensionMismatch AA.solve(c, rand(9))
        # in place, as for the other factorizations of a rectangular matrix: a vector of
        # max(size(A)...) elements, and no matrix
        @test G * AA.solve!(c, [b5; zeros(4)])[1:5] ≈ b5
        @test_throws ArgumentError AA.solve!(c, copy(B5))
        @test_throws ArgumentError AA.solve!(c, copy(B5), ws)
        # a square CholeskyAtA solves in place
        S = sprandn(5, 5, 0.5) + 5I
        cs = AA.factor(S, AA.SparseFactorizationCholeskyAtA)
        GS = Matrix(S)' * Matrix(S)
        @test GS * AA.solve!(cs, copy(B5)) ≈ B5
        @test GS * AA.solve!(cs, copy(B5), Vector{UInt8}(undef, AA.solve_workspace_size(cs, 2))) ≈ B5
        # in place with the QR of a view, which libSparse analyses as the matrix viewed:
        # the solution has as many rows as the view has columns
        for T in (Float64, ComplexF64)
            Tc = sprandn(T, 9, 5, 0.6) + sparse(1:5, 1:5, T(5), 9, 5)
            Ta = AA.AASparseMatrix(Tc)
            for (A, M) in ((adjoint(Ta), Tc'), (adjoint(AA.AASparseMatrix(sparse(Tc'))), Tc), (Ta, Tc))
                qv = AA.factor(A, :qr)
                bv = rand(T, size(M, 1))
                xb = AA.solve!(qv, [bv; zeros(T, max(size(M)...) - length(bv))])
                @test length(xb) == size(M, 2)
                @test xb ≈ Matrix(M) \ bv
            end
        end
    end

    @testset "workspace solves need a computed factorization" begin
        AA = AppleAccelerate
        A = sparse(4.0I(5)) + sparse([1], [2], [1.0], 5, 5)
        f = AAFactorization(A)
        @test_throws ArgumentError AA.solve!(f, ones(5), zeros(5), UInt8[])
        @test_throws ArgumentError AA.solve!(f, ones(5), UInt8[])
        @test !issuccess(f)                                     # not computed by the call
    end

    @testset "concurrent QR solves" begin
        AA = AppleAccelerate
        Random.seed!(2)
        n = 400
        A = sprandn(n, n, 0.01) + 10I
        # libSparse gives wrong results for concurrent solves with one QR factorization,
        # so the wrapper serializes them
        @test concurrent_solves_ok(AA.factor(A, :qr), Matrix(A), 32)
        @test concurrent_solves_ok(AA.factor(A, :lu), Matrix(A), 32)
        # its subfactors share its numeric factors, and its lock
        q = AA.factor(A, :qr)
        @test concurrent_subfactor_ok(AA.subfactor(q, AA.SparseSubfactorQ), q, 32)
        @test concurrent_subfactor_ok(AA.subfactor(q, AA.SparseSubfactorR), q, 32)
    end

    @testset "orderings" begin
        AA = AppleAccelerate
        A = sprandn(30, 30, 0.1) + 10I
        H = A + A' + 40I
        b = ones(30)
        # COLAMD orders the columns of AᵀA: libSparse crashes with it for the other kinds
        @test Matrix(A) * (AA.factor(A, :qr; order = AA.SparseOrderCOLAMD) \ b) ≈ b
        c = AA.factor(A, AA.SparseFactorizationCholeskyAtA; order = AA.SparseOrderCOLAMD)
        @test Matrix(A)' * Matrix(A) * (c \ b) ≈ b
        @test_throws "SparseOrderCOLAMD" AA.factor(A, :lu; order = AA.SparseOrderCOLAMD)
        @test_throws ArgumentError AA.factor(A, AA.SparseFactorizationLUTPP; order = AA.SparseOrderCOLAMD)
        @test_throws ArgumentError AA.factor(AASparseMatrix(tril(H), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE), :cholesky; order = AA.SparseOrderCOLAMD)
        @test_throws ArgumentError AA.factor(AASparseMatrix(tril(H), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE), :ldlt; order = AA.SparseOrderCOLAMD)
    end

    # (libSparse factors a complex symmetric matrix that is not Hermitian on macOS 26+)
    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"26" &&
    @testset "inertia of a complex symmetric matrix" begin
        AA = AppleAccelerate
        C = spdiagm(-1 => fill(1.0im, 5), 0 => fill(4.0 + 1im, 6), 1 => fill(1.0im, 5))
        f = AA.factor(AASparseMatrix(tril(C), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE), :ldlt)
        @test_throws "Hermitian" AA.inertia(f)
        H = spdiagm(-1 => fill(1.0im, 5), 0 => fill(4.0 + 0im, 6), 1 => fill(-1.0im, 5))
        @test AA.inertia(AA.factor(AASparseMatrix(tril(H), AA.ATT_HERMITIAN | AA.ATT_LOWER_TRIANGLE), :ldlt)) == (positive = 6, zero = 0, negative = 0)
    end

    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
    @testset "update_partial_lu! guards" begin
        AA = AppleAccelerate
        n = 6
        A = sparse(4.0I(n)) + sparse([1], [2], [1.0], n, n)
        f = AA.factor(A, AA.SparseFactorizationLUUnpivoted)
        # positions out of range, or not stored
        @test_throws ArgumentError AA.update_partial_lu!(f, [(n + 5, 1)], AASparseMatrix(A))
        @test_throws ArgumentError AA.update_partial_lu!(f, [(3, 1)], AASparseMatrix(A))
        # another sparsity pattern
        Ad = A + sparse([3], [1], [1.0], n, n)
        @test_throws "sparsity pattern" AA.update_partial_lu!(f, [(1, 1)], AASparseMatrix(Ad))
        # f was left as it was
        b = rand(n)
        @test Matrix(A) * AA.solve(f, b) ≈ b
        # a valid update
        A2 = copy(A); A2[1, 2] = 2.0
        AA.update_partial_lu!(f, [(1, 2)], AASparseMatrix(A2))
        @test Matrix(A2) * AA.solve(f, b) ≈ b
    end

    @testset "in-place solves allocate nothing" begin
        AA = AppleAccelerate
        A = sprand(MersenneTwister(7), 30, 30, 0.1) + 10I
        S = A + A'
        for (M, kind) in ((AASparseMatrix(A), :lu), (AASparseMatrix(Symmetric(S, :L)), :ldlt),
                          (AASparseMatrix(Symmetric(S, :L)), :cholesky), (AASparseMatrix(A), :qr))
            f = AA.factor(M, kind)
            b, B = rand(30), rand(30, 2)
            ws = Vector{UInt8}(undef, AA.solve_workspace_size(f, 2))
            ldiv!(f, b); ldiv!(f, B); solve!(f, b, ws); solve!(f, B, ws)
            @test (@allocated ldiv!(f, b)) == 0
            @test (@allocated ldiv!(f, B)) == 0
            @test (@allocated solve!(f, b, ws)) == 0
            @test (@allocated solve!(f, B, ws)) == 0
            # and with the transpose (in a function, where Julia 1.11 elides the wrapper)
            transposed_ldiv!(f, b); transposed_ldiv!(f, B)
            @test (@allocated transposed_ldiv!(f, b)) == 0
            @test (@allocated transposed_ldiv!(f, B)) == 0
        end
    end

    @testset "symmetric from one triangle $T" for T in (Float32, Float64)
        AA = AppleAccelerate
        n = 40
        K = spdiagm(-1 => ones(n - 1), 0 => [(-1)^i * (2 + i / n) for i in 1:n], 1 => ones(n - 1),
                    -7 => fill(0.25, n - 7), 7 => fill(0.25, n - 7))
        K = SparseMatrixCSC{T,Int64}(K)
        b = rand(T, n)
        tol = T == Float32 ? 1e-3 : 1e-8
        half = (positive = n ÷ 2, zero = 0, negative = n ÷ 2)
        for (S, stored) in ((Symmetric(tril(K), :L), tril(K)), (Symmetric(K, :U), triu(K)),
                            (Hermitian(K, :L), tril(K)), (Symmetric(SparseMatrixCSC{T,Int32}(K), :L), tril(K)))
            A = AASparseMatrix(S)
            @test issymmetric(A)
            @test SparseMatrixCSC(A) == K                    # the logical matrix
            @test A._nzval == nonzeros(stored)               # one stored triangle
            @test A * b ≈ K * b
            f = AA.factor(A, :ldlt)
            @test AA.inertia(f) == half
            @test Matrix(K) * AA.solve(f, b) ≈ b rtol = tol
        end
        # other element types are converted
        @test SparseMatrixCSC(AASparseMatrix(Symmetric(SparseMatrixCSC{Int,Int64}(round.(Int, 4 * K)), :L))) ==
              round.(Int, 4 * K)
        # factor takes the wrappers too, stored as one triangle without testing the values
        f = AA.factor(Symmetric(K, :U), :ldlt)
        @test issymmetric(f.matrixObj) && f.matrixObj._nzval == nonzeros(triu(K))
        @test AA.inertia(f) == half
        # ... with the factorization options
        f = AA.factor(Symmetric(K, :U), :ldlt; zero_tolerance = 1e3)
        @test AA.inertia(f).zero > 0
        @test issymmetric(AA.factor(Hermitian(K + 2n * I, :L)).matrixObj)   # :auto: Cholesky
        @test Matrix(K) * AA.solve(AA.factor(Symmetric(tril(K), :L), :ldlt), b) ≈ b rtol = tol
        @test_throws ArgumentError AA.factor(Symmetric(K, :L), AA.SparseFactorizationCholeskyAtA)
        # the other triangle of the parent is ignored, as in Symmetric
        J = copy(K); J[1, n] = 99
        @test SparseMatrixCSC(AASparseMatrix(Symmetric(J, :L))) == K
        # AASparseMatrix(::SparseMatrixCSC) stores the matrix as it is
        A = AASparseMatrix(K)
        @test !issymmetric(A) && A._nzval == nonzeros(K)
        # the SparseMatrixCSC conveniences store it as one triangle for Cholesky and LDLᵀ
        f = AA.factor(K, :ldlt)
        @test issymmetric(f.matrixObj) && f.matrixObj._nzval == nonzeros(tril(K))
        @test AA.inertia(f) == half
        @test issymmetric(AA.factor(K + 2n * I).matrixObj)          # :auto: Cholesky
        @test issymmetric(AAFactorization(K).matrixObj)
        @test Matrix(K) * AA.solve(K, b; kind = :ldlt) ≈ b rtol = tol
        # and as it is for LU and QR
        f = AA.factor(K, :lu)
        @test !issymmetric(f.matrixObj)
        @test Matrix(K) * AA.solve(f, b) ≈ b rtol = tol
        @test Matrix(K) * AA.solve(K, b; kind = :lu) ≈ b rtol = tol
        @test Matrix(K) * AA.solve(AA.factor(K, :qr), b) ≈ b rtol = tol
        # LU and CholeskyAtA do not read one-triangle storage: they throw, through every
        # way of building the storage and every entry point; QR reads it
        stored_sym = (AASparseMatrix(Symmetric(K, :L)),
                      AASparseMatrix(tril(K), AA.ATT_SYMMETRIC | AA.ATT_LOWER_TRIANGLE))
        for A in stored_sym
            if something(AA.get_macos_version(), v"0.0.0") >= v"15.5"
                @test_throws ArgumentError AA.factor(A, :lu)
                @test_throws ArgumentError lu(A)
                @test_throws ArgumentError AA.factor(A, AA.SparseFactorizationLUSPP)
            end
            @test_throws ArgumentError AA.factor(A, AA.SparseFactorizationCholeskyAtA)
            g = AAFactorization(A)
            @test_throws ArgumentError factor!(g, AA.SparseFactorizationCholeskyAtA)
            @test Matrix(K) * AA.solve(AA.factor(A, :qr), b) ≈ b rtol = tol
        end
        # refactor! of an LU with a one-triangle matrix (same count only when diagonal)
        if something(AA.get_macos_version(), v"0.0.0") >= v"15.5"
            D = SparseMatrixCSC{T,Int64}(spdiagm(0 => T.(1:n)))
            f = AA.factor(D, :lu)
            @test_throws ArgumentError refactor!(f, AASparseMatrix(Symmetric(D, :L)))
            @test Matrix(D) * AA.solve(f, b) ≈ b rtol = tol            # left as it was
        end
        # refactor! with a SparseMatrixCSC stores it as the factored matrix is stored
        for (f, K2) in ((AA.factor(K, :ldlt), 2K), (AA.factor(AASparseMatrix(Symmetric(K, :U)), :ldlt), 2K),
                        (AA.factor(K, :lu), 2K))
            refactor!(f, K2)
            @test Matrix(K2) * AA.solve(f, b) ≈ b rtol = tol
        end
    end

    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" &&
    @testset "Hermitian from one triangle $T" for T in (ComplexF32, ComplexF64)
        AA = AppleAccelerate
        n = 20
        H = SparseMatrixCSC{T,Int64}(spdiagm(0 => fill(4.0, n)) + spdiagm(1 => fill(im, n - 1)) - spdiagm(-1 => fill(im, n - 1)))
        b = rand(T, n)
        tol = real(T) == Float32 ? 1e-3 : 1e-8
        A = AASparseMatrix(Hermitian(H, :L))
        @test SparseMatrixCSC(A) == H
        @test ishermitian(A)
        f = AA.factor(A)                                     # :auto: Hermitian, so Cholesky
        @test Matrix(H) * AA.solve(f, b) ≈ b rtol = tol
        @test AA.inertia(AA.factor(A, :ldlt)) == (positive = n, zero = 0, negative = 0)
        @test ishermitian(AA.factor(H).matrixObj)            # stored as one triangle
        @test_throws ArgumentError AA.factor(A, :lu)         # LU does not read it
        @test Matrix(H) * AA.solve(H, b) ≈ b rtol = tol
        # as in Hermitian, the imaginary part of the stored diagonal is ignored
        G = copy(H); for i in 1:n; G[i, i] += 0.5im; end
        A = AASparseMatrix(Hermitian(G, :L))
        @test SparseMatrixCSC(A) == sparse(Hermitian(G, :L))
        @test A * b ≈ Hermitian(Matrix(G), :L) * b
        @test Matrix(H) * AA.solve(AA.factor(A, :ldlt), b) ≈ b rtol = tol
    end

    something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"26" &&
    @testset "complex symmetric (not Hermitian) from one triangle $T" for T in (ComplexF32, ComplexF64)
        AA = AppleAccelerate
        n = 20
        C = SparseMatrixCSC{T,Int64}(spdiagm(0 => fill(4.0 + 1im, n), 1 => fill(1.0im, n - 1), -1 => fill(1.0im, n - 1)))
        @test issymmetric(C) && !ishermitian(C)
        b = rand(T, n)
        tol = real(T) == Float32 ? 1e-3 : 1e-8
        A = AASparseMatrix(Symmetric(C, :L))
        @test SparseMatrixCSC(A) == C
        @test_throws ArgumentError AA.factor(A, :lu)
        f = AA.factor(A)                                     # :auto: LDLᵀ, not LU
        @test f._factorization.symbolicFactorization.type in (AA.SparseFactorizationLDLT, AA.SparseFactorizationLDLTTPP)
        @test Matrix(C) * AA.solve(f, b) ≈ b rtol = tol
        @test Matrix(C) * AA.solve(AA.factor(A, :ldlt), b) ≈ b rtol = tol
        # through the SparseMatrixCSC conveniences: LU on the full storage for :auto,
        # one triangle for LDLᵀ
        f = AA.factor(C)
        @test !issymmetric(f.matrixObj)
        @test Matrix(C) * AA.solve(f, b) ≈ b rtol = tol
        f = AA.factor(C, :ldlt)
        @test issymmetric(f.matrixObj)
        @test Matrix(C) * AA.solve(f, b) ≈ b rtol = tol
    end
    @testset "one-triangle storage: guards and entry points" begin
        AA = AppleAccelerate
        n = 8
        K = spdiagm(-1 => ones(n - 1), 0 => fill(4.0, n), 1 => ones(n - 1))
        b = rand(n)
        # Cholesky and LDLᵀ read only one-triangle storage, and say how to get it
        for kind in (:cholesky, :ldlt)
            err = try AA.factor(AASparseMatrix(K), kind); nothing catch e; e end
            @test err isa ArgumentError && occursin("Symmetric(S, :L)", sprint(showerror, err))
        end
        # a SparseMatrixCSC that is not symmetric: say so
        N = copy(K); N[1, 2] += 1
        @test_throws "the matrix is neither" AA.factor(N, :cholesky)
        @test_throws "the matrix is neither" AA.factor(N, :ldlt)
        # a rectangular one: DimensionMismatch, as LinearAlgebra's cholesky and ldlt throw
        @test_throws DimensionMismatch AA.factor(sprand(6, 4, 0.5), :cholesky)
        @test_throws DimensionMismatch AA.factor(sprand(6, 4, 0.5), :ldlt)
        # refactor! with a SparseMatrixCSC reads one triangle only, so it tests the values
        f = AA.factor(Symmetric(K, :L), :ldlt)
        U = copy(K); U[1, 2] += 5
        @test_throws ArgumentError AA.refactor!(f, U)
        @test Matrix(K) * AA.solve(f, b) ≈ b                 # left as it was
        AA.refactor!(f, 2K)
        @test 2 * Matrix(K) * AA.solve(f, b) ≈ b
        H = spdiagm(-1 => fill(1.0im, n - 1), 0 => fill(4.0 + 0im, n), 1 => fill(-1.0im, n - 1))
        g = AA.factor(Hermitian(H, :L), :cholesky)
        @test_throws ArgumentError AA.refactor!(g, spdiagm(-1 => fill(1.0im, n - 1), 0 => fill(4.0 + 0im, n), 1 => fill(1.0im, n - 1)))  # symmetric, not Hermitian
        AA.refactor!(g, 2H)
        @test 2 * Matrix(H) * AA.solve(g, complex(b)) ≈ b
        # solve and AAFactorization take the wrappers too, as factor does
        @test Matrix(K) * AA.solve(Symmetric(K, :L), b) ≈ b
        @test 2 * Matrix(K) * AA.solve(Symmetric(sparse(Int.(K .* 2)), :U), b) ≈ b
        @test Matrix(H) * AA.solve(Hermitian(H, :U), complex(b)) ≈ b
        F = AAFactorization(Symmetric(K, :U))
        @test issymmetric(F.matrixObj)
        @test Matrix(K) * AA.solve(F, b) ≈ b
    end

    @testset "is_factored and has_inertia" begin
        AA = AppleAccelerate
        n = 10
        A = sprandn(n, n, 0.3) + 10I
        H = A + A' + 40I
        K = spdiagm(-1 => ones(n - 1), 0 => [(-1)^i * 4.0 for i in 1:n], 1 => ones(n - 1))
        f = AAFactorization(A)
        @test !AA.is_factored(f)
        factor!(f)
        @test AA.is_factored(f)
        for (k, b) in ((:cholesky, true), (:ldlt, true), (AA.SparseFactorizationLDLTTPP, true),
                       (AA.SparseFactorizationLDLTSBK, false), (AA.SparseFactorizationLDLTUnpivoted, false),
                       (:lu, false), (:qr, false), (:auto, false))
            @test AA.has_inertia(k) == b
        end
        @test_throws ArgumentError AA.has_inertia(:nope)
        # a Cholesky factorization has the inertia of a positive definite matrix
        @test AA.inertia(AA.factor(Symmetric(H, :L), :cholesky)) == (positive = n, zero = 0, negative = 0)
        @test AA.inertia(AA.factor(Symmetric(K, :L), :ldlt)) == (positive = n ÷ 2, zero = 0, negative = n ÷ 2)
        # ... a failed one is factored, but inertia throws
        c = AA.factor(Symmetric(K, :L), :cholesky; check = false)
        @test AA.is_factored(c)
        @test_throws ArgumentError AA.inertia(c)
    end

    @testset "values shared with copy_values = false" begin
        AA = AppleAccelerate
        n = 8
        K = spdiagm(-1 => ones(n - 1), 0 => [(-1)^i * 4.0 for i in 1:n], 1 => ones(n - 1))
        b = rand(n)
        # copy_values = false shares the values
        L = tril(K)
        B = AASparseMatrix(Symmetric(L, :L); copy_values = false)
        @test nonzeros(B) === nonzeros(L)
        f = AA.factor(B, :ldlt)
        nonzeros(L) .*= 2
        refactor!(f)
        @test 2K * (f \ b) ≈ b
        S = copy(K)
        @test nonzeros(AASparseMatrix(S; copy_values = false)) === nonzeros(S)
        H = sparse(ComplexF64.(K) + spdiagm(1 => fill(1im, n - 1), -1 => fill(-1im, n - 1)))
        HL = tril(H)
        @test nonzeros(AASparseMatrix(Hermitian(HL, :L); copy_values = false)) === nonzeros(HL)
        # the imaginary part of the diagonal is ignored, not written over
        HD = HL + spdiagm(0 => fill(0.5im, n))
        vals = copy(nonzeros(HD))
        AASparseMatrix(Hermitian(HD, :L); copy_values = false)
        @test nonzeros(HD) == vals
        # ... and needs an element type libSparse supports
        @test_throws "element type" AASparseMatrix(round.(Int, K); copy_values = false)
        @test_throws "element type" AASparseMatrix(Symmetric(round.(Int, tril(K)), :L); copy_values = false)
    end

    @testset "display and conversion" begin
        AA = AppleAccelerate
        rng = MersenneTwister(4)
        A = sprand(rng, 12, 12, 0.3) + I
        S = A + A'
        C = sprand(rng, ComplexF64, 12, 12, 0.3)
        H = C + C' + 12I
        x, y = rand(rng, 12), rand(rng, 12)
        for (M, K) in ((AASparseMatrix(A), A), (transpose(AASparseMatrix(A)), sparse(transpose(A))),
                       (AASparseMatrix(Symmetric(S, :L)), S), (AASparseMatrix(Symmetric(S, :U)), S),
                       (AASparseMatrix(Hermitian(H, :L)), H), (AASparseMatrix(C)', sparse(C')))
            @test SparseMatrixCSC(M) == K && Matrix(M) == Array(M) == Matrix(K)
            @test size(M) == size(K) && size(M, 1) == 12 && size(M, 3) == 1 && eltype(M) == eltype(K)
            @test all(M[i, j] == K[i, j] for i in 1:12, j in 1:12)
            @test_throws BoundsError M[13, 1]
            @test checkbounds(Bool, M, 12, 12) && !checkbounds(Bool, M, 0, 1) && !checkbounds(Bool, M, 1, 13)
            @test_throws BoundsError checkbounds(M, 13, 1)
            # display as for the SparseMatrixCSC
            body(io_f) = (b = IOBuffer(); io_f(b); String(take!(b)))
            shown = sprint(show, MIME"text/plain"(), M)
            @test startswith(shown, "12×12 ") && occursin("AASparseMatrix{$(eltype(M))}:\n", shown)
            @test endswith(shown, body(io -> Base.print_array(io, K)))
            @test sprint(show, M) == "AASparseMatrix(" * sprint(show, K) * ")"
        end
        # a rectangular one shows its rows, then its columns
        R = sprand(MersenneTwister(2), 12, 7, 0.3)
        @test startswith(sprint(show, MIME"text/plain"(), AASparseMatrix(R)), "12×7 ")
    end

    @testset "an iteration allocates nothing $T" for T in (Float32, Float64,
            (something(AppleAccelerate.get_macos_version(), v"0.0.0") >= v"15.5" ? (ComplexF32, ComplexF64) : ())...)
        AA = AppleAccelerate
        n = 40
        # Hermitian for a complex T, so that refactor! takes libSparse's Hermitian kernels
        off = T <: Complex ? -im : -1
        K = SparseMatrixCSC{T, Int}(spdiagm(-1 => fill(off, n - 1), 0 => fill(4.0, n),
                                            1 => fill(conj(off), n - 1)))
        L = tril(K)
        for (M, kind) in ((AASparseMatrix(Hermitian(L, :L); copy_values = false), :ldlt),
                          (AASparseMatrix(Hermitian(L, :L); copy_values = false), :cholesky),
                          (AASparseMatrix(K; copy_values = false), :lu),
                          (AASparseMatrix(K; copy_values = false), :qr))
            f = AA.factor(M, kind; check = false)
            b = ones(T, n)
            ws = Vector{UInt8}(undef, AA.solve_workspace_size(f))
            for options in ((; check = false), (; pivot_tolerance = 0.01, zero_tolerance = 1e-20, check = false))
                iteration_allocations(f, b, ws, options, AA.has_inertia(kind))   # the options are applied once
                @test iteration_allocations(f, b, ws, options, AA.has_inertia(kind)) == 0
            end
        end
    end

    @testset "enum values print their names" begin
        AA = AppleAccelerate
        @test string(AA.SparseFactorizationLDLTTPP) == "SparseFactorizationLDLTTPP"
        @test "$(AA.SparseStatusFailed) and $(AA.SparseOrderAMD)" == "SparseStatusFailed and SparseOrderAMD"
        @test sprint(print, AA.SparseScalingEquilibriationInf) == "SparseScalingEquilibriationInf"
        # a value without a name prints its number
        @test string(Core.bitcast(AA.SparseOrder_t, 0x63)) == "99"
        # show is Base's, with the type
        @test occursin("SparseFactorization_t", sprint(show, MIME"text/plain"(), AA.SparseFactorizationLU))
    end

    @testset "a user pivot order (perm)" begin
        AA = AppleAccelerate
        # an arrow matrix: pivoting the hub (variable 1) first fills the whole factor,
        # last fills nothing
        n = 200
        S = spdiagm(0 => fill(4.0n, n)); S[2:n, 1] .= 1.0; S[1, 2:n] .= 1.0
        b = collect(1.0:n)
        factor_size(f) = Int(f._factorization.symbolicFactorization.factorSize_Double)
        hub_last = [2:n; 1]
        hub_first = [1; n:-1:2]   # not an involution, so its inverse is a different order
        for kind in (:cholesky, :ldlt)
            last = AA.factor(Symmetric(S, :L), kind; perm = hub_last)
            first = AA.factor(Symmetric(S, :L), kind; perm = hub_first)
            @test factor_size(last) < factor_size(first) / 10
            @test S * (last \ b) ≈ b
            @test S * (first \ b) ≈ b
        end
        # the inertia of an indefinite matrix
        Sneg = copy(S); Sneg[n, n] = -4.0n
        f = AA.factor(Symmetric(Sneg, :L), :ldlt; perm = hub_last)
        @test Tuple(AA.inertia(f)) == (n - 1, 0, 1)
        @test Sneg * (f \ b) ≈ b
        # factor! on an AAFactorization, and refactor! keeps the order
        f = AA.AAFactorization(sparse(Symmetric(S, :L)))
        AA.factor!(f, AA.SparseFactorizationLDLT; perm = hub_last)
        sz = factor_size(f)
        AA.refactor!(f, sparse(Symmetric(2 .* S, :L)))
        @test factor_size(f) == sz
        @test 2 .* (S * (f \ b)) ≈ b
        # misuse
        L = Symmetric(S, :L)
        @test_throws ArgumentError AA.factor(L, :cholesky; perm = [1:n-1; 1])        # not a permutation
        @test_throws ArgumentError AA.factor(L, :cholesky; perm = collect(1:n-1))    # wrong length
        @test_throws ArgumentError AA.factor(L, :cholesky; perm = Float64.(1:n))     # not integers
        @test_throws ArgumentError AA.factor(L, :cholesky; perm = hub_last, order = AA.SparseOrderAMD)
        @test_throws ArgumentError AA.factor(S, :lu; perm = hub_last)
        @test_throws ArgumentError AA.factor(S, :qr; perm = hub_last)
        f = AA.factor(L, :ldlt)
        @test_throws ArgumentError AA.factor!(f; perm = hub_last)
        @test_throws ArgumentError AA.refactor!(f; perm = hub_last)
    end
    @testset "deepcopy" begin
        AA = AppleAccelerate
        A = sprand(MersenneTwister(1), 300, 300, 0.02) + 10I
        b = rand(300)
        # A copy of a matrix has its own arrays. (Before, it pointed to those of the
        # original, and read freed memory once the original was collected.)
        M = AASparseMatrix(A)
        C = deepcopy(M)
        @test C.matrix.data == pointer(C._nzval) && C._nzval !== M._nzval
        @test C * b == M * b
        S = AASparseMatrix(Symmetric(tril(A + A'), :L))
        @test deepcopy(S) * b ≈ (A + A') * b
        # a matrix held twice is copied once
        P = deepcopy((M, M))
        @test P[1] === P[2] && P[1] !== M
        # what libSparse computed is not copied
        f = AA.factor(S, :ldlt)
        for x in (f, AA.subfactor(f, AA.SparseSubfactorL), AA.AAPreconditioner(S))
            @test_throws ArgumentError deepcopy(x)
        end
        @test_throws "factor(A)" deepcopy(f)
        @test_throws ArgumentError deepcopy((M, f))   # also inside another object
    end
end
