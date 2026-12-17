## sparse.jl ##

using SparseArrays
using Libdl

# To find most recent header:
# "$(xcrun --show-sdk-path)/System/Library/Frameworks/Accelerate.framework/
# Versions/A/Frameworks/vecLib.framework/Versions/A/Headers/Sparse/Solve.h"

# ## How this file relates to the generated `LibAccelerate` layer
#
# Unlike vDSP/vForce/BNNS, libSparse's *public* C API (`SparseFactor`,
# `SparseSolve`, `SparseMultiply`, …) is not a set of plain C symbols. In C the
# header declares them `static inline` (SolveImplementationTyped.h) on top of
# private `_Sparse*` entry points, and the inline glue is substantial: argument
# validation, workspace malloc/free through the factor's own allocator, the
# `userFactorStorage` ownership flag, OS-availability traps. Clang.jl therefore
# only sees the private `_Sparse*` layer. libSparse.dylib *also* exports the same
# public API out-of-line as C++-mangled symbols, with all of that glue compiled
# in — those are what this file calls, so Apple's validation and allocation
# logic stays Apple's rather than being re-implemented here.
#
# What does come from the generated layer:
#   * every enum/constant value (`Integer(LibAccelerate.X)` below),
#   * the bitfield-free option structs (`SparseCGOptions`, …) — used directly,
#   * the private `_Sparse*` calls that take their structs **by pointer**.
#
# What stays hand-written, and why:
#   * the C++-mangled public entry points — absent from the C headers' symbol set;
#   * the structs containing the `SparseAttributes_t` bitfield. Clang.jl emits
#     those as opaque `NTuple{N,UInt8}` blobs with alignment 1 (the C structs are
#     8-aligned), so passing one *by value* through a generated `@ccall` hands the
#     callee a possibly misaligned copy. The field-typed mirrors here have the
#     right size, offsets and alignment, and are parametric in the element type,
#     which the dispatch below relies on. `test/sparse_tests.jl` ("libSparse ABI
#     parity") checks every mirror against the generated layout, so a regenerated
#     SDK that moves a field fails the suite instead of silently corrupting calls.

# unused. But if I can find a library that supports C-style structs
# of packed bitflags with enum fields, then I'll want them.
#=
@enum SparseTriangle_t::UInt8 begin
    SparseUpperTriangle = 0
    SparseLowerTriangle = 1
end

@enum SparseKind_t::UInt32 begin
    SparseOrdinary = 0
    SparseTriangular = 1
    SparseUnitTriangular = 2
    SparseSymmetric = 3
end=#

@enum SparseFactorization_t::UInt8 begin
    SparseFactorizationCholesky = Integer(LibAccelerate.SparseFactorizationCholesky)
    SparseFactorizationLDLT = Integer(LibAccelerate.SparseFactorizationLDLT)
    SparseFactorizationLDLTUnpivoted = Integer(LibAccelerate.SparseFactorizationLDLTUnpivoted)
    SparseFactorizationLDLTSBK = Integer(LibAccelerate.SparseFactorizationLDLTSBK)
    SparseFactorizationLDLTTPP = Integer(LibAccelerate.SparseFactorizationLDLTTPP)
    SparseFactorizationQR = Integer(LibAccelerate.SparseFactorizationQR)
    SparseFactorizationCholeskyAtA = Integer(LibAccelerate.SparseFactorizationCholeskyAtA)
    # LU variants require macOS 15.5+. Calling them on older versions returns
    # SparseParameterError from libSparse, which factor!'s status check surfaces.
    SparseFactorizationLU = Integer(LibAccelerate.SparseFactorizationLU)
    SparseFactorizationLUUnpivoted = Integer(LibAccelerate.SparseFactorizationLUUnpivoted)
    SparseFactorizationLUSPP = Integer(LibAccelerate.SparseFactorizationLUSPP)
    SparseFactorizationLUTPP = Integer(LibAccelerate.SparseFactorizationLUTPP)
    SparseFactorizationTBD = 64 # my own addition.
end

@enum SparseOrder_t::UInt8 begin
    SparseOrderDefault = Integer(LibAccelerate.SparseOrderDefault)
    SparseOrderUser = Integer(LibAccelerate.SparseOrderUser)
    SparseOrderAMD = Integer(LibAccelerate.SparseOrderAMD)
    SparseOrderMetis = Integer(LibAccelerate.SparseOrderMetis)
    SparseOrderCOLAMD = Integer(LibAccelerate.SparseOrderCOLAMD)
    SparseOrderMTMetis = Integer(LibAccelerate.SparseOrderMTMetis) # macOS 26+
end

@enum SparseScaling_t::UInt8 begin
    SparseScalingDefault = Integer(LibAccelerate.SparseScalingDefault)
    SparseScalingUser = Integer(LibAccelerate.SparseScalingUser)
    SparseScalingEquilibriationInf = Integer(LibAccelerate.SparseScalingEquilibriationInf)
    # macOS 26+. Hungarian-and-ordering is only valid in a combined
    # symbolic+numeric SparseFactor call, and only for LU. Untested.
    SparseScalingHungarianScalingOnly = Integer(LibAccelerate.SparseScalingHungarianScalingOnly)
    SparseScalingHungarianScalingAndOrdering = Integer(LibAccelerate.SparseScalingHungarianScalingAndOrdering)
end

@enum SparseStatus_t::Int32 begin
    SparseStatusOk = Integer(LibAccelerate.SparseStatusOK)
    SparseStatusFailed = Integer(LibAccelerate.SparseFactorizationFailed)
    SparseMatrixIsSingular = Integer(LibAccelerate.SparseMatrixIsSingular)
    SparseInternalError = Integer(LibAccelerate.SparseInternalError)
    SparseParameterError = Integer(LibAccelerate.SparseParameterError)
    SparseYetToBeFactored = -5 # my own addition.
    SparseStatusReleased = Integer(LibAccelerate.SparseStatusReleased)
end
# Apple renamed SparseStatusFailed to SparseFactorizationFailed in newer SDKs.
const SparseFactorizationFailed = SparseStatusFailed

@enum SparseControl_t::UInt32 begin
    SparseDefaultControl = Integer(LibAccelerate.SparseDefaultControl)
end

# Julia can't represent C bitfields directly, so we work at the bit level: define
# constants and shift to appropriate offsets. In the header, 2 separate structs:
# SparseAttributes_t and SparseAttributesComplex_t, but similar enough to treat together.
const att_type = Cuint

# Kind takes up 1 additional bit for complex (Hermitian).
const _WIDTH_KIND_REAL    = 2
const _WIDTH_KIND_COMPLEX = 3

# Bit positions.
const _SHIFT_TRANSPOSE           = 0
const _SHIFT_TRIANGLE            = 1
const _SHIFT_KIND                = 2
const _SHIFT_CONJUGATE_TRANSPOSE = _SHIFT_KIND + _WIDTH_KIND_COMPLEX
const _SHIFT_ALLOCATED           = 15

# Bitfields, lsb to msb:
# (1) bool transpose: 1 bit
const ATT_TRANSPOSE           = att_type(1) << _SHIFT_TRANSPOSE

# (2) SparseTriangle_t: 1 bit
const ATT_UPPER_TRIANGLE      = att_type(0) << _SHIFT_TRIANGLE
const ATT_LOWER_TRIANGLE      = att_type(1) << _SHIFT_TRIANGLE

# (3) SparseKind_t: 2 bits for real, 3 bits for complex (to accommodate Hermitian)
#     Ordinary=0, Triangular=1, UnitTriangular=2, Symmetric=3, Hermitian=7 (complex only).
const ATT_ORDINARY        = att_type(0) << _SHIFT_KIND
const ATT_TRIANGULAR      = att_type(1) << _SHIFT_KIND
const ATT_UNIT_TRIANGULAR = att_type(2) << _SHIFT_KIND
const ATT_SYMMETRIC       = att_type(3) << _SHIFT_KIND
const ATT_HERMITIAN       = att_type(7) << _SHIFT_KIND

# (4) bool conjugate_transpose: 1 bit, complex only
const ATT_CONJUGATE_TRANSPOSE = att_type(1) << _SHIFT_CONJUGATE_TRANSPOSE

# _reserved: middle bits "for future expansion." skip.

# (5) bool _allocatedBySparse: highest 1 bit.
const ATT_ALLOCATED_BY_SPARSE = att_type(1) << _SHIFT_ALLOCATED

# Masks for extracting fields
const ATT_TRIANGLE_MASK     = att_type(1) << _SHIFT_TRIANGLE
const ATT_KIND_MASK         = ((att_type(1) << _WIDTH_KIND_REAL)    - 1) << _SHIFT_KIND
const ATT_KIND_MASK_COMPLEX = ((att_type(1) << _WIDTH_KIND_COMPLEX) - 1) << _SHIFT_KIND
attr_mask(::Type{<:Complex}) = ATT_KIND_MASK_COMPLEX
attr_mask(::Type{<:Real})    = ATT_KIND_MASK

# Convenience combinations
const ATT_TRI_LOWER = ATT_TRIANGULAR | ATT_LOWER_TRIANGLE
const ATT_TRI_UPPER = ATT_TRIANGULAR | ATT_UPPER_TRIANGLE

const vTypes = Union{Cfloat, Cdouble, ComplexF32, ComplexF64}

struct SparseMatrixStructure
    rowCount::Cint
    columnCount::Cint
    columnStarts::Ptr{Clong} # Apple uses different types for indices
    rowIndices::Ptr{Cint} # whereas SparseMatrixCSC uses the same
    attributes::att_type
    blockSize::UInt8
end

struct SparseNumericFactorOptions
    control::SparseControl_t
    scalingMethod::SparseScaling_t
    scaling::Ptr{Cvoid}
    pivotTolerance::Float64
    zeroTolerance::Float64
end

# default tolerance parameters found in SolveImplementation.h header.
# For complex types, use the real-part's eps and precision tier.
SparseNumericFactorOptions(T::Type) = SparseNumericFactorOptions(
    SparseDefaultControl,
    SparseScalingDefault,
    C_NULL,
    real(T) == Float32 ? 0.1 : 0.01,
    eps(real(T))*1e-4
)

# malloc and free must be valid function pointers: although Solve.h says that NULL
# selects the system allocator, libSparse calls them without a null check (a NULL
# malloc segfaults in the first factorization). The defaults are the system's, as in
# Apple's `_SparseDefaultSymbolicFactorOptions` (see `SparseSymbolicFactorOptions()`).
struct SparseSymbolicFactorOptions
    control::SparseControl_t
    orderMethod::SparseOrder_t
    order::Ptr{Cvoid}
    ignoreRowsAndColumns::Ptr{Cvoid}
    malloc::Ptr{Cvoid} # arg: Csize_t
    free::Ptr{Cvoid} # arg: Ptr{Cvoid}
    reportError::Ptr{Cvoid} # arg: Cstring, assuming null-terminated.
end

# libSparse's reportError callback. libSparse calls it on the thread that made the
# call, and when it returns, the call returns with a failed status (Solve.h). Throwing
# here instead would unwind through libSparse's frames and leak what it allocated, so
# the message is recorded for the caller, which throws once back in Julia (see
# `_take_reported_error`).
function _report_error(text::Cstring)
    try
        task_local_storage(:AppleAccelerate_libsparse_error, unsafe_string(text))
    catch
    end
    return nothing
end

# the message libSparse reported during the last call on this task, if any, cleared
_take_reported_error() =
    pop!(task_local_storage(), :AppleAccelerate_libsparse_error, nothing)::Union{String,Nothing}

SparseSymbolicFactorOptions() = SparseSymbolicFactorOptions(
    SparseDefaultControl,
    SparseOrderDefault,
    C_NULL,
    C_NULL,
    # C's own malloc/free: libSparse calls them from its worker threads, where a Julia
    # @cfunction would have to join the runtime and can wait on a GC forever
    # (looked up in libSystem itself, so that no other library loaded in the process
    # that exports these names can be picked instead)
    cglobal((:malloc, "/usr/lib/libSystem.B.dylib")),
    cglobal((:free, "/usr/lib/libSystem.B.dylib")),
    @cfunction(_report_error, Cvoid, (Cstring, ))
)

struct DenseVector{T<:vTypes}
    count::Cint
    data::Ptr{T}
end

struct SparseMatrix{T<:vTypes}
    structure::SparseMatrixStructure
    data::Ptr{T}
end

struct DenseMatrix{T<:vTypes}
    rowCount::Cint
    columnCount::Cint
    columnStride::Cint
    attributes::att_type
    data::Ptr{T}
end

struct SparseOpaqueSymbolicFactorization
    status::SparseStatus_t
    rowCount::Cint
    columnCount::Cint
    attributes::att_type
    blockSize::UInt8
    type::SparseFactorization_t
    factorization::Ptr{Cvoid}
    workspaceSize_Float::Csize_t
    workspaceSize_Double::Csize_t
    factorSize_Float::Csize_t
    factorSize_Double::Csize_t
end

SparseOpaqueSymbolicFactorization() = SparseOpaqueSymbolicFactorization(
    SparseYetToBeFactored,
    0, 0,
    ATT_ORDINARY,
    0,
    SparseFactorizationQR,
    C_NULL,
    0, 0, 0, 0
)

# T isn't used in struct body, but I need it for type dispatch.
# The header has _Double, _Float variants (with identical bodies).
struct SparseOpaqueFactorization{T<:vTypes}
    status::SparseStatus_t
    attributes::att_type
    symbolicFactorization::SparseOpaqueSymbolicFactorization
    userFactorStorage::Bool
    numericFactorization::Ptr{Cvoid}
    solveWorkspaceRequiredStatic::Csize_t
    solveWorkspaceRequiredPerRHS::Csize_t
end

# placeholder object, for type stability reasons
SparseOpaqueFactorization(T::Type) = SparseOpaqueFactorization{T}(
    SparseYetToBeFactored,
    ATT_ORDINARY,
    SparseOpaqueSymbolicFactorization(),
    false,
    C_NULL,
    0, 0
)

# note: I haven't implemented anything involving Subfactor, Preconditioner, or IterativeMethod
const LIBSPARSE = "/System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/"*
                    "vecLib.framework/libSparse.dylib"

# Generated-layer name suffix per element type (`SparseMatrix_Double`, …).
const _RAW_SUFFIX = ((Cfloat, :Float), (Cdouble, :Double),
                     (ComplexF32, :Complex_Float), (ComplexF64, :Complex_Double))

# Pointer to the hand-written mirror held in `r`, typed as its generated
# counterpart `G` so it can be handed to a `LibAccelerate._Sparse*` binding.
# Only for by-pointer arguments (see the note at the top of this file); the
# caller must keep `r` rooted across the call.
function _rawptr(::Type{G}, r::Base.RefValue{H}) where {G,H}
    sizeof(G) == sizeof(H) || error("libSparse ABI mismatch: $H is $(sizeof(H)) bytes, $G is $(sizeof(G))")
    return Ptr{G}(Base.unsafe_convert(Ptr{H}, r))
end

Base.cconvert(::Type{DenseMatrix{T}}, m::StridedMatrix{T}) where T<:vTypes = m

function Base.unsafe_convert(::Type{DenseMatrix{T}}, m::StridedMatrix{T}) where T<:vTypes
    stride(m, 1) == 1 || throw(ArgumentError("Stride of first dimension must be 1"))
    # hard-coded ATT_ORDINARY
    return DenseMatrix{T}(size(m)..., stride(m, 2), ATT_ORDINARY, pointer(m))
end

# a vector as a one-column matrix, for the libSparse calls that take only matrices (a
# reshape would allocate)
Base.cconvert(::Type{DenseMatrix{T}}, v::StridedVector{T}) where T<:vTypes = v

function Base.unsafe_convert(::Type{DenseMatrix{T}}, v::StridedVector{T}) where T<:vTypes
    stride(v, 1) == 1 || throw(ArgumentError("Stride of first dimension must be 1"))
    return DenseMatrix{T}(length(v), 1, length(v), ATT_ORDINARY, pointer(v))
end

Base.cconvert(::Type{DenseVector{T}}, v::StridedVector{T}) where T<:vTypes = v

function Base.unsafe_convert(::Type{DenseVector{T}}, v::StridedVector{T}) where T<:vTypes
    stride(v, 1) == 1 || throw(ArgumentError("Stride of first dimension must be 1"))
    return DenseVector{T}(size(v)[1], pointer(v))
end

# generates jlName([args])::retType = @ccall libSparse.cName([args])::retType
# where [args] = arg1::jlArgTypes[1], etc.
# Omit parameters for parametrized types, and instead pass as param.
# e.g. don't pass SparseMatrix{Cfloat} in jlArgTypes; just SparseMatrix, and param = Cfloat.
macro generateDemangled(jlName, cName, param, retType, jlArgTypes...)
    # all the parameterized types that we'll be using as arguments,
    # where we want param to be inserted as parameter.
    local ALL_PARAM_TYPES = [:(StridedVector), :(StridedMatrix),
                                :(SparseMatrix), :(SparseOpaqueFactorization), :(Ptr)]
    # all the enums we'll be using as arguments.
    local ALL_ENUMS = [:(SparseFactorization_t), :(SparseOrder_t), :(SparseScaling_t),
                                                    :(SparseStatus_t), :(SparseControl_t)]
    # Assemble arg/ret types: put param inside type (if parametrized type),
    # and convert to type for @ccall if different from jl type.
    local jlArgTypesWParams = Vector{Any}()
    local cArgTypesWParams = Vector{Any}()
    for T in jlArgTypes
        if T in ALL_PARAM_TYPES
            push!(jlArgTypesWParams, Expr(:curly, esc(T), esc(param)))
            if T == :(StridedVector)
                push!(cArgTypesWParams, Expr(:curly, DenseVector, esc(param)))
            elseif T == :(StridedMatrix)
                push!(cArgTypesWParams, Expr(:curly, DenseMatrix,  esc(param)))
            else
                push!(cArgTypesWParams, Expr(:curly, esc(T), esc(param)))
            end
        elseif T in ALL_ENUMS
            push!(jlArgTypesWParams, esc(T))
            push!(cArgTypesWParams, Cuint)
        else
            push!(jlArgTypesWParams, esc(T))
            push!(cArgTypesWParams, esc(T))
        end
    end
    # due to my use case, I don't need to worry about return type translation.
    local retTypeWParam = retType in ALL_PARAM_TYPES ? Expr(:curly, esc(retType), esc(param)) : esc(retType)
    # assemble julia call
    local jlArgExprs = map(enumerate(jlArgTypesWParams)) do (i, T)
        Expr(:(::), esc(Symbol("arg$i")), T)
    end
    local jlCall = Expr(:(::), Expr(:call, esc(jlName), jlArgExprs...), retTypeWParam)
    # Build ccall directly instead of using @ccall macro to avoid variable name conflicts
    local cArgNames = [Symbol("arg$i") for i in 1:length(cArgTypesWParams)]
    # Construct ccall((:cName, LIBSPARSE), retType, (argTypes...), args...)
    local cCallExpr = Expr(:call, :ccall,
                          Expr(:tuple, esc(cName), LIBSPARSE),
                          retTypeWParam,
                          Expr(:tuple, cArgTypesWParams...),
                          map(esc, cArgNames)...)
    return Expr(Symbol("="), jlCall, cCallExpr)
end

# sparse * (dense matrix)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply18SparseMatrix_Float17DenseMatrix_FloatS0_,
    Cfloat,
    Cvoid,
    SparseMatrix, StridedMatrix, StridedMatrix)

@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply19SparseMatrix_Double18DenseMatrix_DoubleS0_,
    Cdouble,
    Cvoid,
    SparseMatrix, StridedMatrix, StridedMatrix)

# sparse * (dense vector)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply18SparseMatrix_Float17DenseVector_FloatS0_,
    Cfloat,
    Cvoid,
    SparseMatrix, StridedVector, StridedVector)

@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply19SparseMatrix_Double18DenseVector_DoubleS0_,
    Cdouble,
    Cvoid,
    SparseMatrix, StridedVector, StridedVector)

# scalar * sparse * (dense matrix)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyf18SparseMatrix_Float17DenseMatrix_FloatS0_,
    Cfloat,
    Cvoid,
    Cfloat, SparseMatrix, StridedMatrix, StridedMatrix)

@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyd19SparseMatrix_Double18DenseMatrix_DoubleS0_,
    Cdouble,
    Cvoid,
    Cdouble,  SparseMatrix, StridedMatrix, StridedMatrix)

# scalar * sparse * (dense vector)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyf18SparseMatrix_Float17DenseVector_FloatS0_,
    Cfloat,
    Cvoid,
    Cfloat, SparseMatrix, StridedVector, StridedVector)

@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyd19SparseMatrix_Double18DenseVector_DoubleS0_,
    Cdouble,
    Cvoid,
    Cdouble,  SparseMatrix, StridedVector, StridedVector)

# complex variants of SparseMultiply (macOS 15.5+). Note: scaled-multiply mangling
# uses Cf/Cd (not f/d) since the scalar is float/double complex.
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply26SparseMatrix_Complex_Float25DenseMatrix_Complex_FloatS0_,
    ComplexF32, Cvoid, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply27SparseMatrix_Complex_Double26DenseMatrix_Complex_DoubleS0_,
    ComplexF64, Cvoid, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply26SparseMatrix_Complex_Float25DenseVector_Complex_FloatS0_,
    ComplexF32, Cvoid, SparseMatrix, StridedVector, StridedVector)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiply27SparseMatrix_Complex_Double26DenseVector_Complex_DoubleS0_,
    ComplexF64, Cvoid, SparseMatrix, StridedVector, StridedVector)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyCf26SparseMatrix_Complex_Float25DenseMatrix_Complex_FloatS1_,
    ComplexF32, Cvoid, ComplexF32, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyCd27SparseMatrix_Complex_Double26DenseMatrix_Complex_DoubleS1_,
    ComplexF64, Cvoid, ComplexF64, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyCf26SparseMatrix_Complex_Float25DenseVector_Complex_FloatS1_,
    ComplexF32, Cvoid, ComplexF32, SparseMatrix, StridedVector, StridedVector)
@generateDemangled(SparseMultiply,
    :_Z14SparseMultiplyCd27SparseMatrix_Complex_Double26DenseVector_Complex_DoubleS1_,
    ComplexF64, Cvoid, ComplexF64, SparseMatrix, StridedVector, StridedVector)

# dense matrix += sparse * (dense matrix)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd18SparseMatrix_Float17DenseMatrix_FloatS0_,
    Cfloat,
    Cvoid,
    SparseMatrix, StridedMatrix, StridedMatrix)

@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd19SparseMatrix_Double18DenseMatrix_DoubleS0_,
    Cdouble,
    Cvoid,
    SparseMatrix, StridedMatrix, StridedMatrix)

# dense vector += sparse * (dense vector)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd18SparseMatrix_Float17DenseVector_FloatS0_,
    Cfloat,
    Cvoid,
    SparseMatrix, StridedVector, StridedVector)

@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd19SparseMatrix_Double18DenseVector_DoubleS0_,
    Cdouble,
    Cvoid,
    SparseMatrix, StridedVector, StridedVector)

# dense matrix += scalar * sparse * (dense matrix)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddf18SparseMatrix_Float17DenseMatrix_FloatS0_,
    Cfloat,
    Cvoid,
    Cfloat, SparseMatrix, StridedMatrix, StridedMatrix)

@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddd19SparseMatrix_Double18DenseMatrix_DoubleS0_,
    Cdouble,
    Cvoid,
    Cdouble, SparseMatrix, StridedMatrix, StridedMatrix)

# dense vector += scalar * sparse * (dense vector)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddf18SparseMatrix_Float17DenseVector_FloatS0_,
    Cfloat,
    Cvoid,
    Cfloat, SparseMatrix, StridedVector, StridedVector)

@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddd19SparseMatrix_Double18DenseVector_DoubleS0_,
    Cdouble,
    Cvoid,
    Cdouble, SparseMatrix, StridedVector, StridedVector)

# complex variants of SparseMultiplyAdd (macOS 15.5+). Scaled mangling uses Cf/Cd.
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd26SparseMatrix_Complex_Float25DenseMatrix_Complex_FloatS0_,
    ComplexF32, Cvoid, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd27SparseMatrix_Complex_Double26DenseMatrix_Complex_DoubleS0_,
    ComplexF64, Cvoid, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd26SparseMatrix_Complex_Float25DenseVector_Complex_FloatS0_,
    ComplexF32, Cvoid, SparseMatrix, StridedVector, StridedVector)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAdd27SparseMatrix_Complex_Double26DenseVector_Complex_DoubleS0_,
    ComplexF64, Cvoid, SparseMatrix, StridedVector, StridedVector)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddCf26SparseMatrix_Complex_Float25DenseMatrix_Complex_FloatS1_,
    ComplexF32, Cvoid, ComplexF32, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddCd27SparseMatrix_Complex_Double26DenseMatrix_Complex_DoubleS1_,
    ComplexF64, Cvoid, ComplexF64, SparseMatrix, StridedMatrix, StridedMatrix)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddCf26SparseMatrix_Complex_Float25DenseVector_Complex_FloatS1_,
    ComplexF32, Cvoid, ComplexF32, SparseMatrix, StridedVector, StridedVector)
@generateDemangled(SparseMultiplyAdd,
    :_Z17SparseMultiplyAddCd27SparseMatrix_Complex_Double26DenseVector_Complex_DoubleS1_,
    ComplexF64, Cvoid, ComplexF64, SparseMatrix, StridedVector, StridedVector)

# transpose of matrix
@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose18SparseMatrix_Float,
    Cfloat,
    SparseMatrix,
    SparseMatrix)

@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose19SparseMatrix_Double,
    Cdouble,
    SparseMatrix,
    SparseMatrix)
# (skipped: 2 subfactor transposes)
# transpose of opaque factorization
@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose31SparseOpaqueFactorization_Float,
    Cfloat,
    SparseOpaqueFactorization,
    SparseOpaqueFactorization)

@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose32SparseOpaqueFactorization_Double,
    Cdouble,
    SparseOpaqueFactorization,
    SparseOpaqueFactorization)

# complex variants of SparseGetTranspose (macOS 15.5+)
@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose26SparseMatrix_Complex_Float,
    ComplexF32, SparseMatrix, SparseMatrix)
@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose27SparseMatrix_Complex_Double,
    ComplexF64, SparseMatrix, SparseMatrix)
@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose39SparseOpaqueFactorization_Complex_Float,
    ComplexF32, SparseOpaqueFactorization, SparseOpaqueFactorization)
@generateDemangled(SparseGetTranspose,
    :_Z18SparseGetTranspose40SparseOpaqueFactorization_Complex_Double,
    ComplexF64, SparseOpaqueFactorization, SparseOpaqueFactorization)

# conjugate-transpose: complex-only (no real analogue, since for real it == transpose).
# Flips the conjugate_transpose attribute bit; underlying CSC data unchanged.
@generateDemangled(SparseGetConjugateTranspose,
    :_Z27SparseGetConjugateTranspose26SparseMatrix_Complex_Float,
    ComplexF32, SparseMatrix, SparseMatrix)
@generateDemangled(SparseGetConjugateTranspose,
    :_Z27SparseGetConjugateTranspose27SparseMatrix_Complex_Double,
    ComplexF64, SparseMatrix, SparseMatrix)
@generateDemangled(SparseGetConjugateTranspose,
    :_Z27SparseGetConjugateTranspose39SparseOpaqueFactorization_Complex_Float,
    ComplexF32, SparseOpaqueFactorization, SparseOpaqueFactorization)
@generateDemangled(SparseGetConjugateTranspose,
    :_Z27SparseGetConjugateTranspose40SparseOpaqueFactorization_Complex_Double,
    ComplexF64, SparseOpaqueFactorization, SparseOpaqueFactorization)

# SparseConvertFromCoordinate: non-workspace variant (Apple allocates internally) and
# workspace variant `SparseConvertFromCoord` (caller-owned storage). The workspace
# variant backs the COO->CSC `AASparseMatrix(I, J, V, m, n)` constructor below; the
# non-workspace pair remains available but currently has no idiomatic caller.
# (Float32/Float64 dispatch on the two workspace-taking variants below was corrected
#  so Cfloat binds the PKf symbol and Cdouble the PKd symbol.)
@generateDemangled(SparseConvertFromCoordinate,
    :_Z27SparseConvertFromCoordinateiilh18SparseAttributes_tPKiS1_PKf,
    Cfloat,
    SparseMatrix,
    Cint, Cint, Clong, Cuchar, att_type, Ptr{Cint}, Ptr{Cint}, Ptr)

@generateDemangled(SparseConvertFromCoordinate,
    :_Z27SparseConvertFromCoordinateiilh18SparseAttributes_tPKiS1_PKd,
    Cdouble,
    SparseMatrix,
    Cint, Cint, Clong, Cuchar, att_type, Ptr{Cint}, Ptr{Cint}, Ptr)

@generateDemangled(SparseConvertFromCoord,
    :_Z27SparseConvertFromCoordinateiilh18SparseAttributes_tPKiS1_PKdPvS4_,
    Cdouble,
    SparseMatrix,
    Cint, Cint, Clong, Cuchar, att_type, Ptr{Cint}, Ptr{Cint}, Ptr, Ptr{Cvoid}, Ptr{Cvoid})

@generateDemangled(SparseConvertFromCoord,
    :_Z27SparseConvertFromCoordinateiilh18SparseAttributes_tPKiS1_PKfPvS4_,
    Cfloat,
    SparseMatrix,
    Cint, Cint, Clong, Cuchar, att_type, Ptr{Cint}, Ptr{Cint}, Ptr, Ptr{Cvoid}, Ptr{Cvoid})

# complex COO->CSC workspace variants (macOS 15.5+). The library mangles the
# complex value pointer as C `float _Complex`/`double _Complex` (`PKCf`/`PKCd`),
# which adds one substitution vs the real symbols, so the trailing void* reuses
# `S5_` (not `S4_`). The attribute struct is still the plain `SparseAttributes_t`
# (18); its 3-bit Hermitian kind field fits the same 32-bit word.
@generateDemangled(SparseConvertFromCoord,
    :_Z27SparseConvertFromCoordinateiilh18SparseAttributes_tPKiS1_PKCfPvS5_,
    ComplexF32,
    SparseMatrix,
    Cint, Cint, Clong, Cuchar, att_type, Ptr{Cint}, Ptr{Cint}, Ptr, Ptr{Cvoid}, Ptr{Cvoid})

@generateDemangled(SparseConvertFromCoord,
    :_Z27SparseConvertFromCoordinateiilh18SparseAttributes_tPKiS1_PKCdPvS5_,
    ComplexF64,
    SparseMatrix,
    Cint, Cint, Clong, Cuchar, att_type, Ptr{Cint}, Ptr{Cint}, Ptr, Ptr{Cvoid}, Ptr{Cvoid})

# cleanup SparseMatrix
@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup18SparseMatrix_Float,
    Cfloat,
    Cvoid,
    SparseMatrix)

@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup19SparseMatrix_Double,
    Cdouble,
    Cvoid,
    SparseMatrix)

# cleanup OpaqueFactorization.
@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup31SparseOpaqueFactorization_Float,
    Cfloat,
    Cvoid,
    SparseOpaqueFactorization
)

@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup32SparseOpaqueFactorization_Double,
    Cdouble,
    Cvoid,
    SparseOpaqueFactorization
)

# complex variants of SparseCleanup (macOS 15.5+)
@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup26SparseMatrix_Complex_Float,
    ComplexF32, Cvoid, SparseMatrix)
@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup27SparseMatrix_Complex_Double,
    ComplexF64, Cvoid, SparseMatrix)
@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup39SparseOpaqueFactorization_Complex_Float,
    ComplexF32, Cvoid, SparseOpaqueFactorization)
@generateDemangled(SparseCleanup,
    :_Z13SparseCleanup40SparseOpaqueFactorization_Complex_Double,
    ComplexF64, Cvoid, SparseOpaqueFactorization)

# factor: factorization type, matrix
# additional outer function for error handling with the added TBD factorization type.
# The "NoErrors" part: if the call throws, Julia won't recognize the thrown
# object (it's objective-C, os_log_error) and just reports "illegal instruction"
@generateDemangled(_SparseFactorNoErrors_inner,
    :_Z12SparseFactorh18SparseMatrix_Float,
    Cfloat,
    SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix
)

@generateDemangled(_SparseFactorNoErrors_inner,
    :_Z12SparseFactorh19SparseMatrix_Double,
    Cdouble,
    SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix
)

# complex variants of _SparseFactorNoErrors_inner (macOS 15.5+)
@generateDemangled(_SparseFactorNoErrors_inner,
    :_Z12SparseFactorh26SparseMatrix_Complex_Float,
    ComplexF32, SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix)
@generateDemangled(_SparseFactorNoErrors_inner,
    :_Z12SparseFactorh27SparseMatrix_Complex_Double,
    ComplexF64, SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix)

function SparseFactorNoErrors(arg1::SparseFactorization_t,
                            arg2::SparseMatrix{T}) where T <: vTypes
    arg1 != SparseFactorizationTBD || throw(ArgumentError("Factorization type must be specified"))
    _SparseFactorNoErrors_inner(arg1, arg2)
end

# factor with non-default options
# additional outer function for error handling with the added TBD factorization type.
@generateDemangled(_SparseFactor_inner,
    :_Z12SparseFactorh18SparseMatrix_Float27SparseSymbolicFactorOptions26SparseNumericFactorOptions,
    Cfloat,
    SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix, SparseSymbolicFactorOptions, SparseNumericFactorOptions
)

@generateDemangled(_SparseFactor_inner,
    :_Z12SparseFactorh19SparseMatrix_Double27SparseSymbolicFactorOptions26SparseNumericFactorOptions,
    Cdouble,
    SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix, SparseSymbolicFactorOptions, SparseNumericFactorOptions
)

# complex variants of _SparseFactor_inner (macOS 15.5+)
@generateDemangled(_SparseFactor_inner,
    :_Z12SparseFactorh26SparseMatrix_Complex_Float27SparseSymbolicFactorOptions26SparseNumericFactorOptions,
    ComplexF32, SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix, SparseSymbolicFactorOptions, SparseNumericFactorOptions)
@generateDemangled(_SparseFactor_inner,
    :_Z12SparseFactorh27SparseMatrix_Complex_Double27SparseSymbolicFactorOptions26SparseNumericFactorOptions,
    ComplexF64, SparseOpaqueFactorization,
    SparseFactorization_t, SparseMatrix, SparseSymbolicFactorOptions, SparseNumericFactorOptions)

function SparseFactor(arg1::SparseFactorization_t,
                        arg2::SparseMatrix{T},
                        arg3::SparseSymbolicFactorOptions,
                        arg4::SparseNumericFactorOptions) where T <: vTypes
    arg1 != SparseFactorizationTBD || throw(ArgumentError("Factorization type must be specified"))
    _SparseFactor_inner(arg1, arg2, arg3, arg4)
end

# numeric factorization from an existing symbolic factorization, with new numeric
# options (libSparse reference-counts the symbolic factorization, so the previous
# numeric factorization can be released afterwards).
@generateDemangled(SparseFactor,
    :_Z12SparseFactor33SparseOpaqueSymbolicFactorization18SparseMatrix_Float26SparseNumericFactorOptions,
    Cfloat, SparseOpaqueFactorization,
    SparseOpaqueSymbolicFactorization, SparseMatrix, SparseNumericFactorOptions)

@generateDemangled(SparseFactor,
    :_Z12SparseFactor33SparseOpaqueSymbolicFactorization19SparseMatrix_Double26SparseNumericFactorOptions,
    Cdouble, SparseOpaqueFactorization,
    SparseOpaqueSymbolicFactorization, SparseMatrix, SparseNumericFactorOptions)

# complex variants (macOS 15.5+)
@generateDemangled(SparseFactor,
    :_Z12SparseFactor33SparseOpaqueSymbolicFactorization26SparseMatrix_Complex_Float26SparseNumericFactorOptions,
    ComplexF32, SparseOpaqueFactorization,
    SparseOpaqueSymbolicFactorization, SparseMatrix, SparseNumericFactorOptions)
@generateDemangled(SparseFactor,
    :_Z12SparseFactor33SparseOpaqueSymbolicFactorization27SparseMatrix_Complex_Double26SparseNumericFactorOptions,
    ComplexF64, SparseOpaqueFactorization,
    SparseOpaqueSymbolicFactorization, SparseMatrix, SparseNumericFactorOptions)

# in-place solve, matrix RHS
@generateDemangled(SparseSolve,
    :_Z11SparseSolve31SparseOpaqueFactorization_Float17DenseMatrix_Float,
    Cfloat,
    Cvoid,
    SparseOpaqueFactorization, StridedMatrix
)

@generateDemangled(SparseSolve,
    :_Z11SparseSolve32SparseOpaqueFactorization_Double18DenseMatrix_Double,
    Cdouble,
    Cvoid,
    SparseOpaqueFactorization, StridedMatrix
)

# complex variants of in-place matrix solve (macOS 15.5+)
@generateDemangled(SparseSolve,
    :_Z11SparseSolve39SparseOpaqueFactorization_Complex_Float25DenseMatrix_Complex_Float,
    ComplexF32, Cvoid, SparseOpaqueFactorization, StridedMatrix)
@generateDemangled(SparseSolve,
    :_Z11SparseSolve40SparseOpaqueFactorization_Complex_Double26DenseMatrix_Complex_Double,
    ComplexF64, Cvoid, SparseOpaqueFactorization, StridedMatrix)

# solve, matrix RHS (modifies 3nd argument instead of returning)
@generateDemangled(SparseSolve,
    :_Z11SparseSolve31SparseOpaqueFactorization_Float17DenseMatrix_FloatS0_,
    Cfloat,
    Cvoid,
    SparseOpaqueFactorization, StridedMatrix, StridedMatrix
)

@generateDemangled(SparseSolve,
    :_Z11SparseSolve32SparseOpaqueFactorization_Double18DenseMatrix_DoubleS0_,
    Cdouble,
    Cvoid,
    SparseOpaqueFactorization, StridedMatrix, StridedMatrix
)

# complex variants of solve-with-output, matrix RHS (macOS 15.5+)
@generateDemangled(SparseSolve,
    :_Z11SparseSolve39SparseOpaqueFactorization_Complex_Float25DenseMatrix_Complex_FloatS0_,
    ComplexF32, Cvoid, SparseOpaqueFactorization, StridedMatrix, StridedMatrix)
@generateDemangled(SparseSolve,
    :_Z11SparseSolve40SparseOpaqueFactorization_Complex_Double26DenseMatrix_Complex_DoubleS0_,
    ComplexF64, Cvoid, SparseOpaqueFactorization, StridedMatrix, StridedMatrix)

# in-place solve, vector RHS. The resize call prevents me from doing @generateDemangled.
const _SOLVE_VEC_INPLACE_SYM = Dict(
    Cfloat     => :_Z11SparseSolve31SparseOpaqueFactorization_Float17DenseVector_Float,
    Cdouble    => :_Z11SparseSolve32SparseOpaqueFactorization_Double18DenseVector_Double,
    ComplexF32 => :_Z11SparseSolve39SparseOpaqueFactorization_Complex_Float25DenseVector_Complex_Float,
    ComplexF64 => :_Z11SparseSolve40SparseOpaqueFactorization_Complex_Double26DenseVector_Complex_Double,
)
for (T, sym) in _SOLVE_VEC_INPLACE_SYM
    @eval function SparseSolve(arg1::SparseOpaqueFactorization{$T},
                                arg2::StridedVector{$T})
        nrows = Int(arg1.symbolicFactorization.rowCount)
        ncols = Int(arg1.symbolicFactorization.columnCount)
        # rowCount and columnCount are those of the matrix that libSparse analysed. A
        # transpose is marked in one of two places: a QR of a transposed or adjoint view
        # marks it in the attributes of its symbolic factorization, and an LU of one, like
        # a solve with transpose(f), in the attributes of the factorization. As of macOS
        # 26.6, libSparse solves with the transpose of the analysed matrix when exactly one
        # of the two is marked, so the system's rows and columns are then swapped.
        if xor((arg1.symbolicFactorization.attributes & ATT_TRANSPOSE) != 0,
               (arg1.attributes & ATT_TRANSPOSE) != 0)
            nrows, ncols = ncols, nrows
        end
        # libSparse reads the RHS and writes the solution into the same buffer,
        # which must therefore hold at least max(rows, cols) elements. Validate
        # before the ccall so an undersized buffer can't be written out of bounds.
        length(arg2) >= max(nrows, ncols) ||
            throw(DimensionMismatch(
                "in-place vector solve needs a buffer of at least " *
                "max(rows, cols) = $(max(nrows, ncols)) elements; got $(length(arg2))"))
        @ccall LIBSPARSE.$sym(arg1::SparseOpaqueFactorization{$T},
                              arg2::DenseVector{$T})::Cvoid
        if length(arg2) != ncols
            # Non-square system: trim the buffer down to the solution length.
            # Only a real Vector can be resized; a view cannot.
            arg2 isa Vector ||
                throw(ArgumentError(
                    "in-place solve of a non-square system needs a resizable " *
                    "Vector RHS (got a $(typeof(arg2))); use the allocating " *
                    "`solve`/`ldiv!(x, f, b)` instead"))
            resize!(arg2, ncols)
        end
        return arg2
    end
end

# solve, vector RHS. modifies 3rd argument instead of returning
@generateDemangled(SparseSolve,
    :_Z11SparseSolve31SparseOpaqueFactorization_Float17DenseVector_FloatS0_,
    Cfloat,
    Cvoid,
    SparseOpaqueFactorization, StridedVector,StridedVector
)

@generateDemangled(SparseSolve,
    :_Z11SparseSolve32SparseOpaqueFactorization_Double18DenseVector_DoubleS0_,
    Cdouble,
    Cvoid,
    SparseOpaqueFactorization, StridedVector,StridedVector
)

# complex variants of solve-with-output, vector RHS (macOS 15.5+)
@generateDemangled(SparseSolve,
    :_Z11SparseSolve39SparseOpaqueFactorization_Complex_Float25DenseVector_Complex_FloatS0_,
    ComplexF32, Cvoid, SparseOpaqueFactorization, StridedVector, StridedVector)
@generateDemangled(SparseSolve,
    :_Z11SparseSolve40SparseOpaqueFactorization_Complex_Double26DenseVector_Complex_DoubleS0_,
    ComplexF64, Cvoid, SparseOpaqueFactorization, StridedVector, StridedVector)

# calls to SparseFactor default to the version with error handling.
SparseFactor(arg1::SparseFactorization_t,
                        arg2::SparseMatrix{T},
                        noErrors::Bool = false) where T <: vTypes =
                noErrors ? SparseFactorNoErrors(arg1, arg2) :
                SparseFactor(arg1, arg2, SparseSymbolicFactorOptions(),
                                         SparseNumericFactorOptions(T))

# could replace with generateDemangled macrocalls, but not parametrized so not much simpler.
SparseCleanup(arg1::SparseOpaqueSymbolicFactorization) = @ccall (
        LIBSPARSE._Z13SparseCleanup33SparseOpaqueSymbolicFactorization(
                                arg1::SparseOpaqueSymbolicFactorization)::Cvoid
)

function SparseFactor(arg1::SparseFactorization_t,
        arg2::SparseMatrixStructure,
        noErrors::Bool = false)
    noErrors ? SparseFactorNoErrors(arg1, arg2) :
            SparseFactor(arg1, arg2, SparseSymbolicFactorOptions())
end

# keep just in case libSparse's default malloc/free cooperate better
# with the library code (due to being from Objective-C, not from C)
# TODO: libSparse also exposes symbolic-only SparseFactor variants taking
# `SparseMatrixStructureComplex` (e.g. _Z12SparseFactorh28SparseMatrixStructureComplex)
# for complex matrices. Not wrapped here — the symbolic-only path is barely
# used today, and adding it would require introducing a complex-attributes
# variant of SparseMatrixStructure.
function SparseFactorNoErrors(arg1::SparseFactorization_t, arg2::SparseMatrixStructure)
    @ccall LIBSPARSE._Z12SparseFactorh21SparseMatrixStructure(
        arg1::Cuint, arg2::SparseMatrixStructure
    )::SparseOpaqueSymbolicFactorization
end

function SparseFactor(arg1::SparseFactorization_t,
            arg2::SparseMatrixStructure,
            arg3::SparseSymbolicFactorOptions)
    @ccall LIBSPARSE._Z12SparseFactorh21SparseMatrixStructure27SparseSymbolicFactorOptions(
                arg1::Cuint,
                arg2::SparseMatrixStructure,
                arg3::SparseSymbolicFactorOptions
    )::SparseOpaqueSymbolicFactorization
end

# ============================================================
# AASparseMatrix
# ============================================================

@doc """
    AASparseMatrix(A::SparseMatrixCSC; copy_values = true)

Matrix wrapper, containing the Apple sparse matrix struct and the pointed-to data.
Construct from a `SparseMatrixCSC`, stored as it is (both triangles), or from a
`Symmetric` or `Hermitian` wrapper of one, stored as one triangle.
Note `AASparseMatrix` is not an `AbstractMatrix` subtype.

With `copy_values = false`, the values are those of `A`, shared rather than copied (the
element type must then be one that libSparse supports): writing to `nonzeros(A)`
changes the `AASparseMatrix`, and [`refactor!`](@ref)`(f)` refactorizes it in place.
The indices are always converted to libSparse's. Nothing else is checked: the row
indices must be sorted within each column, as SparseArrays keeps them. Only the values
may change afterwards, not the sparsity pattern: adding or dropping entries (or
`dropzeros!`, `resize!`) may move the values, which libSparse would still read where
they were.

Multiplication (`*`) and multiply-add (`muladd!`) work with both `Vector` and `Matrix`
objects. `transpose` creates a new matrix structure
with the opposite transpose flag, that references the same CSC data.
"""
struct AASparseMatrix{T<:vTypes}
    matrix::SparseMatrix{T}
    _colptr::Vector{Clong}
    _rowval::Vector{Cint}
    _nzval::Vector{T}
end

# I use StridedVector here because it allows for views/references,
# so you can do shallow copies: same pointed-to data. Better way?
"""Constructor for advanced usage: col and row here are 0-indexed CSC data.
Could allow for shared  `_colptr`, `_rowval`, `_nzval` between multiple
structs via views or references. Currently unused."""
function AASparseMatrix(n::Int, m::Int,
            col::StridedVector{Clong}, row::StridedVector{Cint},
            data::StridedVector{T},
            attributes::att_type = ATT_ORDINARY) where T<:vTypes
    (stride(col, 1) != 1 || stride(row, 1) != 1 || stride(data, 1) != 1) &&
        throw(ArgumentError("col, row, and data must have stride 1"))
    # I'm assuming here that pointer(row) == pointer(_row_inds),
    # ie that col, row, and data are passed by reference, not by value.
    s = SparseMatrixStructure(n, m, pointer(col),
                    pointer(row), attributes, 1)
    m = SparseMatrix(s, pointer(data))
    return AASparseMatrix(m, col, row, data)
end

function AASparseMatrix(sparseM::SparseMatrixCSC{T, <:Integer},
                        attributes::att_type = ATT_ORDINARY; copy_values::Bool = true) where T<:vTypes
    # NOTE: we deliberately do NOT auto-tag unit-triangular matrices. libSparse
    # treats ATT_UNIT_TRIANGULAR as an *implicit* unit diagonal, but we keep the
    # stored diagonal in the CSC data, so tagging it would double-count the
    # diagonal in both multiply and solve. The plain ATT_TRIANGULAR path is
    # correct for stored diagonals.
    c = Clong.(sparseM.colptr .+ -1)
    r = Cint.(sparseM.rowval .+ -1)
    vals = copy_values ? copy(sparseM.nzval) : sparseM.nzval
    return AASparseMatrix(size(sparseM)..., c, r, vals, attributes)
end

# libSparse element type used for a Julia element type it has no kernels for:
# other reals (integers, rationals, Float16, …) go to Float64, other complex to
# ComplexF64. The four supported types are kept as they are.
_aa_eltype(::Type{T}) where {T<:Number} =
    T <: vTypes ? T : T <: Real ? Float64 : T <: Complex ? ComplexF64 :
    throw(ArgumentError("no libSparse element type for $T"))

# Any other numeric element type: convert the values, then wrap.
function AASparseMatrix(sparseM::SparseMatrixCSC{Tv, Ti},
                        attributes::att_type = ATT_ORDINARY; copy_values::Bool = true) where {Tv<:Number, Ti<:Integer}
    copy_values || throw(ArgumentError(_no_sharing_message(Tv)))
    return AASparseMatrix(SparseMatrixCSC{_aa_eltype(Tv), Ti}(sparseM), attributes)
end

_no_sharing_message(Tv) =
    "copy_values = false requires an element type that libSparse supports " *
    "(Float32, Float64, ComplexF32, ComplexF64), not $Tv: the values must be converted"

const _SymmetricCSC = Union{Symmetric{<:Number, <:SparseMatrixCSC}, Hermitian{<:Number, <:SparseMatrixCSC}}

"""
    nonzeros(A::AASparseMatrix) -> Vector

The stored values of `A`, in compressed-column order. For a symmetric or Hermitian
matrix stored as one triangle, they are those of that triangle, in the order of
`nonzeros(tril(S))` (or `triu`) for the logical matrix `S`. The vector is `A`'s own storage,
shared with `transpose(A)` and `adjoint(A)` (whose values are not conjugated):
writing to it changes `A`, which [`refactor!`](@ref)`(f)` then refactorizes in
place, without rebuilding the matrix. The sparsity pattern cannot change.
"""
SparseArrays.nonzeros(A::AASparseMatrix) = A._nzval

"""
    AASparseMatrix(S::Symmetric{<:Number, <:SparseMatrixCSC}; copy_values = true)
    AASparseMatrix(H::Hermitian{<:Number, <:SparseMatrixCSC}; copy_values = true)

Wrap a symmetric (or Hermitian) matrix given by one triangle. Only the triangle that
`S` refers to (`:L` or `:U`) is stored, with the symmetric (Hermitian) attributes,
as libSparse expects for Cholesky and LDLᵀ factorizations; the other triangle of the
parent matrix is ignored, as in `Symmetric`. As in `Hermitian`, so is the imaginary
part of a Hermitian matrix's diagonal. A real `Hermitian` matrix is symmetric.

This is how to get symmetric storage, which Cholesky and LDLᵀ factorizations need:
`AASparseMatrix(::SparseMatrixCSC)` stores the matrix as it is. The matrix is not
tested for symmetry, so the lower triangle of a symmetric matrix can be wrapped as is.

With `copy_values = false`, the values are those of the parent, shared rather than copied
(the element type must then be one that libSparse supports). Writing to `nonzeros` of
the parent then changes the `AASparseMatrix`, and [`refactor!`](@ref)`(f)`
refactorizes it in place. The indices are always converted to libSparse's. Nothing
else is checked: the parent must hold only the triangle that `S` refers to (as
`tril(A)` or `triu(A)` does), with row indices sorted within each column, and a real
diagonal if `S` is a complex `Hermitian`. Only the values may change afterwards, not the
sparsity pattern: adding or dropping entries (or `dropzeros!`, `resize!`) may move the
values, which libSparse would still read where they were.
"""
function AASparseMatrix(S::_SymmetricCSC; copy_values::Bool = true)
    P = parent(S)
    Tv = _aa_eltype(eltype(P))
    hermitian = S isa Hermitian && Tv <: Complex
    if copy_values
        # the stored triangle, copied once into the libSparse element and index types
        stored = S.uplo == 'L' ? tril(P) : triu(P)
        vals = eltype(stored) === Tv ? nonzeros(stored) : Vector{Tv}(nonzeros(stored))
    else
        eltype(P) === Tv || throw(ArgumentError(_no_sharing_message(eltype(P))))
        stored, vals = P, nonzeros(P)
    end
    if hermitian && copy_values
        # as in `Hermitian`, the diagonal of a Hermitian matrix is real
        for j in 1:size(stored, 2), k in nzrange(stored, j)
            rowvals(stored)[k] == j && (vals[k] = real(vals[k]))
        end
    end
    kind = hermitian ? ATT_HERMITIAN : ATT_SYMMETRIC
    triangle = S.uplo == 'L' ? ATT_LOWER_TRIANGLE : ATT_UPPER_TRIANGLE
    return AASparseMatrix(size(stored)..., Clong.(stored.colptr .- 1),
                          Cint.(rowvals(stored) .- 1), vals, kind | triangle)
end

"""
    AASparseMatrix(I, J, V, m, n, attributes = ATT_ORDINARY)

Build an `m`×`n` `AASparseMatrix` from coordinate (COO) triplets: `V[k]` is the
value at row `I[k]`, column `J[k]`, with 1-based indices as in
`SparseArrays.sparse(I, J, V, m, n)`. Triplets may be given in any order (they are
sorted internally) and duplicate coordinates are summed. Uses Accelerate's
[`SparseConvertFromCoordinate`](https://developer.apple.com/documentation/accelerate/sparseconvertfromcoordinate).

`V` must be `Float32`, `Float64`, `ComplexF32`, or `ComplexF64` (complex requires
macOS 15.5+). Pass `attributes` (e.g. `ATT_SYMMETRIC | ATT_LOWER_TRIANGLE`, or
`ATT_HERMITIAN | ATT_LOWER_TRIANGLE` for complex) to build a matrix with
symmetry/triangle structure; Accelerate coerces the input to conform.
"""
function AASparseMatrix(I::AbstractVector{<:Integer}, J::AbstractVector{<:Integer},
                        V::AbstractVector{T}, m::Integer, n::Integer,
                        attributes::att_type = ATT_ORDINARY) where T<:vTypes
    length(I) == length(J) == length(V) ||
        throw(DimensionMismatch("I, J, and V must have equal lengths " *
                                "($(length(I)), $(length(J)), $(length(V)))"))
    nnz_in = length(V)
    # Accelerate's workspace SparseConvertFromCoordinate expects the coordinates in
    # column-major order (its rowCount-sized workspace only supports a single
    # column-ordered pass); sort by (column, row) so any input order works, matching
    # `SparseArrays.sparse`. Duplicate coordinates end up adjacent and Accelerate sums them.
    perm = sortperm(collect(zip(J, I)))
    # Accelerate takes 0-based Cint coordinate indices.
    rows0 = Vector{Cint}(undef, nnz_in)
    cols0 = Vector{Cint}(undef, nnz_in)
    vals  = Vector{T}(undef, nnz_in)
    @inbounds for (dst, k) in enumerate(perm)
        1 <= I[k] <= m || throw(ArgumentError("row index I[$k] = $(I[k]) out of range 1:$m"))
        1 <= J[k] <= n || throw(ArgumentError("column index J[$k] = $(J[k]) out of range 1:$n"))
        rows0[dst] = Cint(I[k] - 1)
        cols0[dst] = Cint(J[k] - 1)
        vals[dst]  = V[k]
    end
    blockSize = 1

    # Caller-owned storage/workspace, sized per Accelerate's Solve.h contract
    # (blockCount = number of input entries, an upper bound on the deduplicated result).
    storage_bytes = 48 + (Int(n) + 1) * sizeof(Clong) + nnz_in * sizeof(Cint) +
                    nnz_in * blockSize * blockSize * sizeof(T)
    storage   = Vector{UInt8}(undef, storage_bytes)
    workspace = Vector{UInt8}(undef, Int(m) * sizeof(Cint))

    colptr = Vector{Clong}(undef, Int(n) + 1)
    local rowval::Vector{Cint}
    local nzval::Vector{T}
    GC.@preserve rows0 cols0 vals storage workspace begin
        sm = SparseConvertFromCoord(Cint(m), Cint(n), Clong(nnz_in), Cuchar(blockSize),
                                    attributes, pointer(rows0), pointer(cols0), pointer(vals),
                                    Ptr{Cvoid}(pointer(storage)), Ptr{Cvoid}(pointer(workspace)))
        # The returned CSC arrays point into `storage`; copy them into owned Vectors
        # so the AASparseMatrix follows the standard lifetime model and `storage`
        # (and its scratch) can be collected. Indices come back 0-based, which is
        # exactly what the advanced AASparseMatrix constructor expects.
        copyto!(colptr, unsafe_wrap(Array, sm.structure.columnStarts, Int(n) + 1))
        nnz_out = Int(colptr[end])
        rowval = Vector{Cint}(undef, nnz_out)
        nzval  = Vector{T}(undef, nnz_out)
        copyto!(rowval, unsafe_wrap(Array, sm.structure.rowIndices, nnz_out))
        copyto!(nzval,  unsafe_wrap(Array, sm.data, nnz_out))
    end
    return AASparseMatrix(Int(m), Int(n), colptr, rowval, nzval, attributes)
end

# Apple stores the underlying CSC dimensions and uses the transpose attribute
# bit to "implicitly transpose" the matrix on subsequent ops. Julia callers
# expect `size(transpose(A))` to reverse the dimensions, so we honor the bit
# here — matching the contract of `LinearAlgebra.Adjoint` / `Transpose`.
function Base.size(M::AASparseMatrix)
    nrow = Int(M.matrix.structure.rowCount)
    ncol = Int(M.matrix.structure.columnCount)
    return (M.matrix.structure.attributes & ATT_TRANSPOSE) != 0 ?
        (ncol, nrow) : (nrow, ncol)
end
Base.size(M::AASparseMatrix, d::Integer) = d <= 2 ? size(M)[d] : 1
Base.eltype(::Type{AASparseMatrix{T}}) where T = T
Base.checkbounds(::Type{Bool}, M::AASparseMatrix, i::Integer, j::Integer) =
    1 <= i <= size(M, 1) && 1 <= j <= size(M, 2)
Base.checkbounds(M::AASparseMatrix, i::Integer, j::Integer) =
    (checkbounds(Bool, M, i, j) || throw(BoundsError(M, (i, j))); nothing)

LinearAlgebra.issymmetric(M::AASparseMatrix{T}) where T = (M.matrix.structure.attributes &
                                                attr_mask(T)) == ATT_SYMMETRIC
LinearAlgebra.ishermitian(M::AASparseMatrix{<:Complex}) = (M.matrix.structure.attributes &
                                                ATT_KIND_MASK_COMPLEX) == ATT_HERMITIAN
LinearAlgebra.ishermitian(M::AASparseMatrix{<:Real}) = issymmetric(M)
istri(M::AASparseMatrix{T}) where T = (M.matrix.structure.attributes
                                    & attr_mask(T)) == ATT_TRIANGULAR
LinearAlgebra.istriu(M::AASparseMatrix) = istri(M) && (M.matrix.structure.attributes &
                                        ATT_TRIANGLE_MASK == ATT_UPPER_TRIANGLE)
LinearAlgebra.istril(M::AASparseMatrix) = istri(M) && (M.matrix.structure.attributes &
                                        ATT_TRIANGLE_MASK == ATT_LOWER_TRIANGLE)

# Both bits encode adjoint; ct alone is the "no meaning" state that
# libSparse treats as identity (reachable via adjoint(adjoint(M))).
_maybe_conjugate(attr::att_type, ::Type{<:Complex}) =
    (attr & (ATT_TRANSPOSE | ATT_CONJUGATE_TRANSPOSE)) ==
    (ATT_TRANSPOSE | ATT_CONJUGATE_TRANSPOSE)
_maybe_conjugate(::att_type, ::Type{<:Real}) = false

# Look up a (raw_i, raw_j) entry directly in the stored CSC data, returning
# `nothing` if there is no stored value at that position.
function _csc_lookup(M::AASparseMatrix{T}, raw_i::Int, raw_j::Int) where T<:vTypes
    (startCol, endCol) = (M._colptr[raw_j], M._colptr[raw_j+1]-1) .+ 1
    rowsInCol = @view M._rowval[startCol:endCol]
    ind = searchsortedfirst(rowsInCol, raw_i-1)
    if ind <= length(rowsInCol) && rowsInCol[ind] == raw_i-1
        return M._nzval[startCol+ind-1]
    end
    return nothing
end

function Base.getindex(M::AASparseMatrix{T}, i::Int, j::Int) where T<:vTypes
    checkbounds(M, i, j)
    # (i,j) is the *logical* index; map back to the raw CSC layout.
    attrs = M.matrix.structure.attributes
    transposed = (attrs & ATT_TRANSPOSE) != 0
    raw_i, raw_j = transposed ? (j, i) : (i, j)
    val = _csc_lookup(M, raw_i, raw_j)
    if val !== nothing
        return _maybe_conjugate(attrs, T) ? conj(val) : val
    end
    # Symmetric/Hermitian matrices store only one triangle, so an element in the
    # empty triangle must be read from its mirror (j,i), conjugating for
    # Hermitian-complex.
    if issymmetric(M) || ishermitian(M)
        mirrored = _csc_lookup(M, raw_j, raw_i)
        if mirrored !== nothing
            herm = (attrs & ATT_KIND_MASK_COMPLEX) == ATT_HERMITIAN
            return herm ? conj(mirrored) : mirrored
        end
    end
    return zero(eltype(M))
end

# libSparse traps when transposing an adjoint (T,T): would land on conj(A).
function Base.transpose(M::AASparseMatrix)
    attrs = M.matrix.structure.attributes
    !((attrs & ATT_TRANSPOSE) != 0 && (attrs & ATT_CONJUGATE_TRANSPOSE) != 0) ||
        throw(ArgumentError("cannot transpose an already-adjointed AASparseMatrix " *
            "(libSparse cannot represent the resulting `conj(A)` view; " *
            "apply `conj` to the underlying data instead)"))
    # M.matrix carries raw pointers into M's CSC buffers; keep M alive for the call.
    t = GC.@preserve M SparseGetTranspose(M.matrix)
    AASparseMatrix(t, M._colptr, M._rowval, M._nzval)
end

# Real: same as transpose. Complex: flip ct (and toggle t); CSC data shared.
Base.adjoint(M::AASparseMatrix{<:Real}) = transpose(M)
function Base.adjoint(M::AASparseMatrix{T}) where T<:Complex
    attrs = M.matrix.structure.attributes
    # libSparse traps on adjoint of a transpose-only matrix.
    !((attrs & ATT_TRANSPOSE) != 0 && (attrs & ATT_CONJUGATE_TRANSPOSE) == 0) ||
        throw(ArgumentError("cannot adjoint an already-transposed AASparseMatrix " *
            "(libSparse cannot represent the resulting `conj(A)` view; " *
            "apply `conj` to the underlying data instead)"))
    ct = GC.@preserve M SparseGetConjugateTranspose(M.matrix)
    AASparseMatrix(ct, M._colptr, M._rowval, M._nzval)
end

function Base.:(*)(A::AASparseMatrix{T}, x::StridedVecOrMat{T}) where T<:vTypes
    size(x)[1] == size(A)[2] || throw(DimensionMismatch(
        "Matrix and right-hand side size mismatch: got "
        * "$(size(A)[2]) and $(size(x, 1))"))
    y = Array{T}(undef, size(A)[1], size(x)[2:end]...)
    # A.matrix is a C value struct holding raw pointers into A's CSC buffers,
    # which nothing else roots across the ccall; keep A alive for the call.
    GC.@preserve A SparseMultiply(A.matrix, x, y)
    return y
end

function Base.:(*)(alpha::T, A::AASparseMatrix{T},
                            x::StridedVecOrMat{T}) where T<:vTypes
    size(x)[1] == size(A)[2] || throw(DimensionMismatch(
        "Matrix and right-hand side size mismatch: got "
        * "$(size(A)[2]) and $(size(x, 1))"))
    y = Array{T}(undef, size(A)[1], size(x)[2:end]...)
    GC.@preserve A SparseMultiply(alpha, A.matrix, x, y)
    return y
end

"""
Computes y += A*x in place. Note that this modifies its LAST argument.
"""
function muladd!(A::AASparseMatrix{T}, x::StridedVecOrMat{T},
                    y::StridedVecOrMat{T}) where T<:vTypes
    (size(x, 1) == size(A)[2] && size(y, 1) == size(A)[1] &&
        size(x)[2:end] == size(y)[2:end]) || throw(DimensionMismatch(
        "Dimension mismatch in y += A*x: A is $(size(A)), "
        * "x is $(size(x)), y is $(size(y))"))
    GC.@preserve A SparseMultiplyAdd(A.matrix, x, y)
end

"""
Computes y += alpha*A*x in place. Note that this modifies its LAST argument.
"""
function muladd!(alpha::T, A::AASparseMatrix{T},
                x::StridedVecOrMat{T}, y::StridedVecOrMat{T}) where T<:vTypes
    (size(x, 1) == size(A)[2] && size(y, 1) == size(A)[1] &&
        size(x)[2:end] == size(y)[2:end]) || throw(DimensionMismatch(
        "Dimension mismatch in y += alpha*A*x: A is $(size(A)), "
        * "x is $(size(x)), y is $(size(y))"))
    GC.@preserve A SparseMultiplyAdd(alpha, A.matrix, x, y)
end

# ============================================================
# AAFactorization
# ============================================================

@doc """Factorization object.

Create via `f = AAFactorization(A)` for an [`AASparseMatrix`](@ref), a
`SparseMatrixCSC` (any index and element type) or a `Symmetric`/`Hermitian` wrapper of
one, or through [`factor`](@ref). On construction, it holds a placeholder
yet-to-be-factored object: the factorization is computed upon the first call to
`solve`, `\\` or `ldiv!`, or by explicitly calling [`factor!`](@ref). By default, a
matrix stored as one triangle of a Hermitian (or real symmetric) matrix gets a
Cholesky factorization, one of a complex symmetric matrix LDLᵀ; otherwise LU for a
square matrix (macOS 15.5+) and QR for others. Like [`factor`](@ref),
`AAFactorization(S::SparseMatrixCSC)` tests the values, and stores a Hermitian (or
real symmetric) `S` as its lower triangle.
"""
mutable struct AAFactorization{T<:vTypes} <: LinearAlgebra.Factorization{T}
    matrixObj::AASparseMatrix{T}
    _factorization::SparseOpaqueFactorization{T}
    # Options of the last factor! / refactor! (see `_numeric_options_with`).
    _symbolic_options::SparseSymbolicFactorOptions
    _numeric_options::SparseNumericFactorOptions
    # scratch of the in-place refactor!, kept so that repeated calls do not allocate
    const _workspace::Vector{UInt8}
    # serializes the solves of a QR factorization, which give wrong results when they run
    # concurrently (see `_solving`)
    const _solve_lock::ReentrantLock
    # passed to libSparse's in-place refactorization, kept so that it allocates nothing
    const _factorization_ref::Base.RefValue{SparseOpaqueFactorization{T}}
    const _numeric_options_ref::Base.RefValue{SparseNumericFactorOptions}
    # the 0-based order of `perm` that `_symbolic_options` points to, kept alive with it
    _user_order::Vector{Cint}
    # the scaling vector that `_numeric_options` points to, kept alive with it
    _scaling::Union{Vector{Float32},Vector{Float64}}
    # whether `_factorization`, if it failed, still holds its numeric factors (see `_release`)
    _held::Bool
end

# returns an AAFactorization containing A and a dummy "yet-to-be-factored" factorization.
function AAFactorization(A::AASparseMatrix{T}) where T<:vTypes
    obj = AAFactorization(A, SparseOpaqueFactorization(T),
                          SparseSymbolicFactorOptions(), SparseNumericFactorOptions(T), UInt8[],
                          ReentrantLock(), Ref(SparseOpaqueFactorization(T)),
                          Ref(SparseNumericFactorOptions(T)), Cint[], real(T)[], false)
    return finalizer(obj) do aa_fact
        # If it's yet-to-be-factored, then there's nothing to release
        _release(aa_fact._factorization, aa_fact._held)
    end
end

LinearAlgebra.factorize(A::AASparseMatrix{T}) where T<:vTypes = AAFactorization(A)

# julia's LinearAlgebra module doesn't provide similar constructors.
AAFactorization(M::SparseMatrixCSC) = AAFactorization(_detect_structure(M, SparseFactorizationTBD))
AAFactorization(M::_SymmetricCSC) = AAFactorization(AASparseMatrix(M))

# The `AASparseMatrix` that the `SparseMatrixCSC` conveniences (`factor`, `solve`,
# `AAFactorization`, `refactor!`) factor with `kind`: like `factorize`, they test the
# matrix, and store a Hermitian (or real symmetric) matrix as its lower triangle for the
# factorizations that use it: Cholesky and LDLᵀ, and `:auto`, which then picks Cholesky.
# A complex symmetric (not Hermitian) matrix is stored so only for an explicit LDLᵀ.
function _detect_structure(S::SparseMatrixCSC, kind::SparseFactorization_t)
    symmetric_kind = kind == SparseFactorizationTBD || _refactor_family(kind) == :Symmetric
    if symmetric_kind && ishermitian(S)
        return AASparseMatrix(eltype(S) <: Complex ? Hermitian(S, :L) : Symmetric(S, :L))
    elseif symmetric_kind && kind != SparseFactorizationTBD
        # a rectangular matrix: DimensionMismatch, as LinearAlgebra's cholesky and ldlt throw
        LinearAlgebra.checksquare(S)
        issymmetric(S) || throw(ArgumentError(
            "$kind needs a symmetric or Hermitian matrix, but the matrix is neither"))
        return AASparseMatrix(Symmetric(S, :L))
    end
    return AASparseMatrix(S)
end

# ============================================================
# Low-level numeric refactorization kernels
# ============================================================
# These call the plain-C `_SparseRefactor*` entry points through the generated
# `LibAccelerate` bindings (every struct argument is by pointer). They recompute the
# numeric factorization in place, reusing the symbolic factorization (the
# fill-reducing ordering and sparsity analysis) — the common case in Newton
# iterations, implicit time stepping, and parameter sweeps where a matrix's
# values change but its sparsity pattern does not.

# (T, generated-name suffix, kind). Complex-Hermitian Cholesky/LDLT refactor:
# libSparse's *Symmetric_Complex* kernels reject Hermitian factorizations ("only
# applies to SparseSymmetric matrices"), so a separate Hermitian family is
# required. (Real Hermitian == symmetric, so real types have no :Hermitian entry.)
const _REFACTOR_KINDS = [(T, suff, kind)
    for (T, suff) in _RAW_SUFFIX for kind in (:Symmetric, :Hermitian, :QR, :LU)
    if kind !== :Hermitian || T <: Complex]

# Map a SparseFactorization_t (read from the symbolic factorization) to the
# refactor family. Mirrors the switch in SparseRefactor (SolveImplementationTyped.h).
function _refactor_family(t::SparseFactorization_t)
    if t in (SparseFactorizationQR, SparseFactorizationCholeskyAtA)
        return :QR
    elseif t in (SparseFactorizationLU, SparseFactorizationLUUnpivoted,
                 SparseFactorizationLUSPP, SparseFactorizationLUTPP)
        return :LU
    else
        # Cholesky and the LDLT family all go through the "symmetric" refactor.
        return :Symmetric
    end
end

# libSparse's LU and CholeskyAtA factorizations do not read a symmetric (Hermitian)
# matrix stored as one triangle: they factor the stored triangle only, and give wrong
# solutions. Such storage comes only from `Symmetric`/`Hermitian` or the attributes.
# Conversely, Cholesky and LDLᵀ read only such storage.
function _check_storage(kind::SparseFactorization_t, A::AASparseMatrix)
    one_triangle = issymmetric(A) || ishermitian(A)
    if _refactor_family(kind) == :LU || kind == SparseFactorizationCholeskyAtA
        one_triangle && throw(ArgumentError(
            "$kind does not support a symmetric or Hermitian matrix stored as one triangle; " *
            "use a Cholesky, LDLᵀ or QR factorization, or store both triangles, e.g. " *
            "AASparseMatrix(S) instead of AASparseMatrix(Symmetric(S))"))
    elseif _refactor_family(kind) == :Symmetric && kind != SparseFactorizationTBD
        one_triangle || throw(ArgumentError(
            "$kind needs a symmetric or Hermitian matrix stored as one triangle: wrap it, " *
            "e.g. AASparseMatrix(Symmetric(S, :L)) or AASparseMatrix(Hermitian(S, :L)), " *
            "or pass a symmetric SparseMatrixCSC to factor, which tests the values"))
    end
    return
end

# Per-type workspace size for `SparseRefactor`. Solve.h asks for twice the
# symbolic factorization's size on the complex overloads (#233).
_refactor_workspace_size(s::SparseOpaqueSymbolicFactorization, ::Type{Cfloat}) =
    Int(s.workspaceSize_Float)
_refactor_workspace_size(s::SparseOpaqueSymbolicFactorization, ::Type{Cdouble}) =
    Int(s.workspaceSize_Double)
_refactor_workspace_size(s::SparseOpaqueSymbolicFactorization, ::Type{ComplexF32}) =
    2 * Int(s.workspaceSize_Float)
_refactor_workspace_size(s::SparseOpaqueSymbolicFactorization, ::Type{ComplexF64}) =
    2 * Int(s.workspaceSize_Double)

# Low-level refactor: recompute the numeric factorization of `fact` in place
# using the values of `matrix`. `matrix` must share the sparsity pattern of the
# matrix `fact` was originally built from. Returns the (mutated) factorization.
for (T, suff, kind) in _REFACTOR_KINDS
    sym = Symbol(:_SparseRefactor, kind, :_, suff)
    RawMatrix = Symbol(:SparseMatrix_, suff)
    RawFactor = Symbol(:SparseOpaqueFactorization_, suff)
    @eval function _sparse_refactor!(fact::Base.RefValue{SparseOpaqueFactorization{$T}},
                                     matrix::SparseMatrix{$T},
                                     nfopts::Base.RefValue{SparseNumericFactorOptions},
                                     ::Val{$(QuoteNode(kind))},
                                     workspace::Vector{UInt8})
        symb = fact[].symbolicFactorization
        # Scratch for the refactor call (libSparse does not retain it), reused across
        # calls. Julia array data is 16-byte aligned, matching the solver's expectation.
        resize!(workspace, _refactor_workspace_size(symb, $T))
        # `_SparseRefactor*` takes the matrix BY POINTER (`SparseMatrix_Double *`),
        # unlike the C++ `SparseFactor` entry point which takes it by value. A
        # hand-typed by-value signature here once crashed libSparse with SIGILL on
        # Intel macOS; the signature now comes from the generated binding.
        mref = Ref(matrix)
        GC.@preserve workspace mref fact nfopts begin
            LibAccelerate.$sym(_rawptr(LibAccelerate.$RawMatrix, mref),
                               _rawptr(LibAccelerate.$RawFactor, fact),
                               _rawptr(LibAccelerate.SparseNumericFactorOptions, nfopts),
                               pointer(workspace))
        end
        return fact[]
    end
end

# `_sparse_refactor!` for the refactor family `family`, known only at run time, with a
# constant `Val` in each branch
function _refactor_in_place!(fact::Base.RefValue{SparseOpaqueFactorization{T}},
                             matrix::SparseMatrix{T},
                             nfopts::Base.RefValue{SparseNumericFactorOptions},
                             family::Symbol, workspace::Vector{UInt8}) where T<:vTypes
    if family === :LU
        return _sparse_refactor!(fact, matrix, nfopts, Val(:LU), workspace)
    elseif family === :QR
        return _sparse_refactor!(fact, matrix, nfopts, Val(:QR), workspace)
    elseif T <: Complex && family === :Hermitian
        return _sparse_refactor!(fact, matrix, nfopts, Val(:Hermitian), workspace)
    else
        return _sparse_refactor!(fact, matrix, nfopts, Val(:Symmetric), workspace)
    end
end

# Views of a complex matrix that libSparse factors without the conjugation they need, so
# that it solves with the conjugate of the matrix: the LU factorizations read every view
# as the transpose, QR and CholeskyAtA of ordinary storage read every view as the
# adjoint, and the factorizations of one-triangle storage ignore the view.
function _check_view(kind::SparseFactorization_t, A::AASparseMatrix{T}) where T
    T <: Complex || return
    view = _view(A)
    view === :none && return
    storage = _storage(A)[1]
    wrong = storage == ATT_HERMITIAN ? view === :transpose :
            storage == ATT_SYMMETRIC ? view === :adjoint :
            _refactor_family(kind) == :LU ? view === :adjoint :
            kind in (SparseFactorizationQR, SparseFactorizationCholeskyAtA) && view === :transpose
    wrong && throw(ArgumentError(
        "libSparse factors the $view of this complex matrix without its conjugation, and " *
        "would solve with the conjugate matrix; factor SparseMatrixCSC($view(A)) instead"))
    return
end

# The symbolic options that order the matrix by `perm`: libSparse's SparseOrderUser reads
# the 0-based position of each row and column, the inverse of the pivot order.
function _symbolic_options_with_perm!(f::AAFactorization, s::SparseSymbolicFactorOptions,
                                      kind::SparseFactorization_t, order, perm)
    order === nothing || throw(ArgumentError(
        "pass either order or perm: perm replaces the fill-reducing ordering"))
    kind in _SYMMETRIC_KINDS || throw(ArgumentError(
        "perm applies to the Cholesky and LDLᵀ factorizations, not $kind"))
    perm isa AbstractVector{<:Integer} || throw(ArgumentError(
        "perm must be a vector of integers, got $(typeof(perm))"))
    n = size(f.matrixObj, 1)
    length(perm) == n && isperm(perm) || throw(ArgumentError(
        "perm must be a permutation of 1:$n"))
    f._user_order = Cint.(invperm(perm) .- 1)
    return SparseSymbolicFactorOptions(s.control, SparseOrderUser, pointer(f._user_order),
        s.ignoreRowsAndColumns, s.malloc, s.free, s.reportError)
end

# SparseOrderCOLAMD orders the columns of AᵀA: libSparse crashes with it for every kind
# but QR and CholeskyAtA
function _check_order(kind::SparseFactorization_t, order::SparseOrder_t)
    order == SparseOrderCOLAMD &&
        !(kind in (SparseFactorizationQR, SparseFactorizationCholeskyAtA)) &&
        throw(ArgumentError("SparseOrderCOLAMD applies to QR and CholeskyAtA only, not $kind"))
    return
end

# Hungarian scalings that libSparse mishandles, checked before it allocates anything:
# the scaling and ordering exists for LU and QR only (libSparse reports an error for the
# others, through a callback that leaks what it allocated), and the scaling alone gives
# NaN solutions of an LDLᵀ or Cholesky factorization of a matrix stored as its upper
# triangle.
function _check_scaling(kind::SparseFactorization_t, A::AASparseMatrix, scaling)
    scaling == SparseScalingHungarianScalingAndOrdering && _refactor_family(kind) == :Symmetric &&
        throw(ArgumentError("SparseScalingHungarianScalingAndOrdering applies to LU and QR " *
                            "factorizations only, not $kind"))
    scaling == SparseScalingHungarianScalingOnly && _refactor_family(kind) == :Symmetric &&
        (A.matrix.structure.attributes & ATT_TRIANGLE_MASK) == ATT_UPPER_TRIANGLE &&
        throw(ArgumentError("SparseScalingHungarianScalingOnly gives wrong solutions of $kind " *
                            "for a matrix stored as its upper triangle; store the lower one"))
    return
end

# A scaling vector: n entries for the Cholesky and LDLᵀ factorizations, the scaling of the
# rows and columns, and m + n for LU, of the rows then of the columns. QR and CholeskyAtA
# ignore it.
function _check_scaling_vector(kind::SparseFactorization_t, A::AASparseMatrix,
                               options::SparseNumericFactorOptions, scaling::Vector)
    options.scaling == C_NULL && return
    m, n = size(A)
    len = kind in _SYMMETRIC_KINDS ? n : _refactor_family(kind) == :LU ? m + n :
        throw(ArgumentError("$kind does not scale the matrix, so it takes no scaling vector"))
    length(scaling) == len || throw(DimensionMismatch(
        "the scaling vector of $kind for a $m×$n matrix has $len entries, got $(length(scaling))"))
    return
end

# Release a numeric factorization. As of macOS 26.6, libSparse's SparseCleanup releases
# only one whose status is Ok, but a failed factorization may still hold its numeric
# factors: one from a new factorization of a matrix, or from an in-place refactorization,
# does (`held`), and is released as if Ok; one from a numeric factorization on an existing
# symbolic factorization does not, since libSparse has already freed them, and releasing
# it would free them twice.
function _release(fact::SparseOpaqueFactorization{T}, held::Bool = false) where T<:vTypes
    if fact.status == SparseStatusOk
        SparseCleanup(fact)
    elseif held && _has_numeric(fact)
        SparseCleanup(SparseOpaqueFactorization{T}(SparseStatusOk, fact.attributes,
            fact.symbolicFactorization, fact.userFactorStorage, fact.numericFactorization,
            fact.solveWorkspaceRequiredStatic, fact.solveWorkspaceRequiredPerRHS))
    end
    return
end

# Take a reference on a numeric factorization, for an object that outlives its owner's
# current factors (a subfactor), as libSparse's SparseCreateSubfactor does.
for (T, suff) in _RAW_SUFFIX
    sym = Symbol(:_SparseRetainNumeric_, suff)
    RawFactor = Symbol(:SparseOpaqueFactorization_, suff)
    @eval function _retain(fact::SparseOpaqueFactorization{$T})
        r = Ref(fact)
        GC.@preserve r LibAccelerate.$sym(_rawptr(LibAccelerate.$RawFactor, r))
        return fact
    end
end

# How a matrix is stored: its kind (ordinary, symmetric, Hermitian, ...), and for a
# matrix stored as one triangle, which one. libSparse reads the same values through
# a different layout as a different matrix, so refactor! requires the same storage.
function _storage(A::AASparseMatrix{T}) where T
    att = A.matrix.structure.attributes
    kind = att & (T <: Complex ? ATT_KIND_MASK_COMPLEX : ATT_KIND_MASK)
    tri = kind == ATT_ORDINARY ? att_type(0) : att & ATT_TRIANGLE_MASK
    return (kind, tri, _view(A))
end
# :transpose or :adjoint for a view made by transpose or adjoint, else :none (libSparse
# reads the conjugate-transpose bit alone as the matrix itself)
function _view(A::AASparseMatrix{T}) where T
    att = A.matrix.structure.attributes
    (att & ATT_TRANSPOSE) == 0 && return :none
    return T <: Complex && (att & ATT_CONJUGATE_TRANSPOSE) != 0 ? :adjoint : :transpose
end
_with_view(A::AASparseMatrix{T}, view::Symbol) where T =
    (view === :transpose ? transpose(A) : view === :adjoint ? adjoint(A) : A)::AASparseMatrix{T}
function _storage_string(A::AASparseMatrix)
    kind, tri, view = _storage(A)
    name = kind == ATT_ORDINARY ? "ordinary (both triangles)" :
        "$(kind == ATT_SYMMETRIC ? "symmetric" : kind == ATT_HERMITIAN ? "Hermitian" : "triangular"), " *
        "$(tri == ATT_LOWER_TRIANGLE ? "lower" : "upper") triangle"
    return view === :none ? name : "the $view of an $name matrix"
end

# The options of `f` updated with the keywords given (`nothing` keeps the stored value).
# Callers store them only once libSparse has accepted them.
function _symbolic_options_with(f::AAFactorization, order)
    s = f._symbolic_options
    order === nothing && return s
    return SparseSymbolicFactorOptions(s.control, order, s.order,
        s.ignoreRowsAndColumns, s.malloc, s.free, s.reportError)
end

# The numeric options, and the scaling vector they point to: a vector given as `scaling` is
# copied (a new one, so that the stored options keep theirs until libSparse accepts it).
function _numeric_options_with(f::AAFactorization{T}, scaling, pivot_tolerance,
                               zero_tolerance) where T
    n = f._numeric_options
    pivot_tolerance === nothing || 0 <= pivot_tolerance <= 0.5 || throw(ArgumentError(
        "pivot_tolerance must be in [0, 0.5] (libSparse clamps it to that range), got $pivot_tolerance"))
    zero_tolerance === nothing || 0 <= zero_tolerance < Inf || throw(ArgumentError(
        "zero_tolerance must be finite and nonnegative, got $zero_tolerance"))
    method, vector = _scaling_with(f, scaling)
    options = SparseNumericFactorOptions(n.control, method,
        vector === f._scaling ? n.scaling : isempty(vector) ? C_NULL : Ptr{Cvoid}(pointer(vector)),
        Float64(something(pivot_tolerance, n.pivotTolerance)),
        Float64(something(zero_tolerance, n.zeroTolerance)))
    return options, vector
end
_scaling_with(f::AAFactorization, ::Nothing) = (f._numeric_options.scalingMethod, f._scaling)
_scaling_with(f::AAFactorization{T}, scaling::SparseScaling_t) where T = (scaling, real(T)[])
function _scaling_with(f::AAFactorization{T}, scaling::AbstractVector{<:Real}) where T
    isempty(scaling) && throw(ArgumentError("the scaling vector is empty"))
    return SparseScalingUser, Vector{real(T)}(scaling)
end

const _OPTIONS_DOC = """
# Options

  - `order::SparseOrder_t`: fill-reducing ordering (`SparseOrderDefault`,
    `SparseOrderAMD`, `SparseOrderMetis`, and for QR and CholeskyAtA only,
    `SparseOrderCOLAMD`).
  - `perm`: the pivot order of a Cholesky or LDLᵀ factorization, in place of
    `order`, as for CHOLMOD's `cholesky(A; perm)`: a permutation of `1:n`; row and
    column `perm[i]` of `A` are pivoted `i`-th. [`factor`](@ref) and `factor!` only.
  - `scaling`: matrix scaling, a `SparseScaling_t` (`SparseScalingDefault`,
    `SparseScalingUser`, i.e. no scaling, `SparseScalingEquilibriationInf`, and on
    macOS 26+ `SparseScalingHungarianScalingOnly` and, for LU only,
    `SparseScalingHungarianScalingAndOrdering`, which [`refactor!`](@ref) cannot
    reuse), or a vector of real scaling factors (`SparseScalingUser` with them): `n`
    for Cholesky and LDLᵀ, of the rows and columns, and `m + n` for LU, of the rows
    then of the columns; another length throws a `DimensionMismatch`. QR and
    CholeskyAtA do not scale the matrix, so a vector throws an `ArgumentError` there,
    as does an empty one. The vector is copied.
  - `pivot_tolerance`: relative pivot threshold of the pivoting factorizations
    (TPP, SPP), in `[0, 0.5]`; libSparse's default is `0.1` for `Float32` and
    `0.01` for `Float64`.
  - `zero_tolerance`: pivots smaller in absolute value are treated as zero;
    libSparse's default is `eps(real(T)) * 1e-4`.

The options apply to the factorization computed by this call; options that are not
given keep their current value, so they persist across calls on the same
factorization.
"""

# easiest way to make this follow the defaults and naming conventions of LinearAlgebra?
"""
    factor!(f::AAFactorization, [type::SparseFactorization_t]; options...)

Explicitly compute the factorization. If `type` is not specified, the default
is chosen from the matrix's kind attribute:

  - stored as one triangle of a Hermitian (real symmetric or complex Hermitian)
    matrix → Cholesky
  - stored as one triangle of a complex symmetric matrix → LDLᵀ
  - otherwise square → LU (macOS 15.5+; falls back to QR on older systems)
  - rectangular → QR

Called automatically by [`solve`](@ref) if the factorization has not yet been
computed. A factorization that is already computed is left as is; use
[`refactor!`](@ref) to recompute it (passing options to `factor!` then throws, as
they would not apply).

If the factorization fails numerically, `factor!` throws the exception of the
corresponding `LinearAlgebra` factorization, unless `check = false`:

  - Cholesky (and CholeskyAtA) of a matrix that is not positive definite:
    `PosDefException`;
  - unpivoted LDLᵀ or LU with a zero pivot: `ZeroPivotException`;
  - QR of a singular matrix, or any factorization of a structurally singular matrix:
    `SingularException`.

libSparse does not report where the factorization failed, so the index these
exceptions hold is `0`. With `check = false`, `factor!` keeps the failed
factorization instead, and `issuccess` returns `false`; [`refactor!`](@ref) can
reuse its symbolic part once the values change, except for a structurally singular
matrix, which has none (build a new factorization with [`factor`](@ref)). Solving
with a failed factorization throws the exception of its failure.

These are the exceptions of SparseArrays' CHOLMOD and UMFPACK factorizations,
which also report the index `0` and also throw when solving with a failed
factorization.

Invalid arguments throw an `ArgumentError`, even with `check = false`: for
example, Cholesky or LDLᵀ of a matrix that is not symmetric or Hermitian, as with
CHOLMOD. A rectangular matrix throws a `DimensionMismatch`, as with `cholesky` and
`ldlt`.

$(_OPTIONS_DOC)

!!! note "Complex symmetric (not Hermitian)"
    When the user leaves the factorization type unspecified and passes
    a complex symmetric (but not Hermitian) matrix, we default to LU factorization,
    unless the matrix is stored as one triangle (`AASparseMatrix(Symmetric(S))`):
    libSparse's LU does not read that storage correctly, so it gets `LDLᵀ`.
    
    On older versions of MacOS, Apple's `SparseFactorizationLDLT` errors on complex
    symmetric (non-Hermitian) matrices, reporting "Cannot
    perform Hermitian matrix factorization of non-Hermitian matrix."
    On newer versions, it accepts the call and performs a true `LDLᵀ` (not `LDLᴴ`).
    This behavior isn't documented by Apple; the exact version threshold is
    unknown.
"""
function factor!(aa_fact::AAFactorization{T},
            kind::SparseFactorization_t = SparseFactorizationTBD;
            order = nothing, perm = nothing, scaling = nothing, pivot_tolerance = nothing,
            zero_tolerance = nothing, check::Bool = true) where T<:vTypes
    if aa_fact._factorization.status != SparseYetToBeFactored
        all(isnothing, (order, perm, scaling, pivot_tolerance, zero_tolerance)) || throw(ArgumentError(
            "factor! does not recompute an existing factorization, so its options would " *
            "not apply; pass the numeric options to refactor! instead"))
        # a factorization kept after a failure (check = false) is not recomputed either;
        # the solves call factor!, so this is also what makes them throw on one
        check && _throw_failure(aa_fact._factorization, "factor")
    end
    if aa_fact._factorization.status == SparseYetToBeFactored
        sfopts = _symbolic_options_with(aa_fact, order)
        nfopts, scaling_vector = _numeric_options_with(aa_fact, scaling, pivot_tolerance,
                                                       zero_tolerance)
        if kind == SparseFactorizationTBD
            # Cholesky for Hermitian (incl. real symmetric); LU for square
            # non-Hermitian (macOS 15.5+); QR otherwise.
            nrow, ncol = size(aa_fact.matrixObj)
            lu_ok = something(_macos_version[], v"0.0.0") >= v"15.5"
            # A complex symmetric (not Hermitian) matrix stored as one triangle goes
            # to LDLᵀ: libSparse's LU does not read the symmetric storage correctly.
            kind = ishermitian(aa_fact.matrixObj) ? SparseFactorizationCholesky :
                   issymmetric(aa_fact.matrixObj) ? SparseFactorizationLDLT :
                   (nrow == ncol && lu_ok)        ? SparseFactorizationLU :
                                                    SparseFactorizationQR
        end
        # a symmetric factorization of a rectangular matrix: DimensionMismatch, as
        # LinearAlgebra's cholesky and ldlt throw (libSparse reports a parameter error)
        kind in _SYMMETRIC_KINDS && LinearAlgebra.checksquare(aa_fact.matrixObj)
        _check_storage(kind, aa_fact.matrixObj)
        _check_scaling(kind, aa_fact.matrixObj, nfopts.scalingMethod)
        _check_scaling_vector(kind, aa_fact.matrixObj, nfopts, scaling_vector)
        _check_view(kind, aa_fact.matrixObj)
        _check_order(kind, sfopts.orderMethod)
        if perm !== nothing
            sfopts = _symbolic_options_with_perm!(aa_fact, sfopts, kind, order, perm)
        end
        # matrixObj.matrix holds raw pointers into the CSC buffers; keep the
        # owning wrapper alive across the factorization call.
        fact = GC.@preserve aa_fact scaling_vector SparseFactor(kind, aa_fact.matrixObj.matrix,
                                                                sfopts, nfopts)
        message = _take_reported_error()
        if fact.status == SparseStatusOk || (!check && _numerical_failure(fact))
            # with check = false, a failed factorization is kept; its symbolic
            # factorization, if any, stays valid for refactor!
            aa_fact._symbolic_options, aa_fact._numeric_options = sfopts, nfopts
            aa_fact._scaling = scaling_vector
            aa_fact._factorization = fact
            aa_fact._held = true
        else
            # Leave the yet-to-be-factored placeholder in place, so that a later
            # factor! retries instead of reusing a broken factorization.
            _release(fact, true)
            _libsparse_throw(fact.status, "factor", kind, message)
        end
    end
    return aa_fact
end

# whether `f` holds a valid symbolic factorization and numeric factors, possibly
# from a failed numeric factorization (that refactor! can recompute)
_has_numeric(f::SparseOpaqueFactorization) =
    f.symbolicFactorization.status == SparseStatusOk && f.numericFactorization != C_NULL

# the factorizations of a symmetric or Hermitian matrix, which must be square
const _SYMMETRIC_KINDS = (SparseFactorizationCholesky, SparseFactorizationLDLT,
    SparseFactorizationLDLTUnpivoted, SparseFactorizationLDLTSBK, SparseFactorizationLDLTTPP)

# a failure of the matrix's values or structure that `check = false` keeps, as opposed to
# an argument error or an internal error
_numerical_failure(f::SparseOpaqueFactorization) =
    f.status == SparseStatusFailed || f.status == SparseMatrixIsSingular

"""
    issuccess(f::AAFactorization) -> Bool

Whether `f` holds a successful factorization. `false` before the first
factorization, and after one that failed with `check = false`.

Only some factorizations detect failure: Cholesky (a matrix that is not positive
definite), unpivoted LDLᵀ (a zero pivot) and QR (a singular matrix). The pivoting
LDLᵀ and LU factorizations succeed on singular matrices, so `issuccess` is `true`
for them; for LDLᵀ, [`inertia`](@ref) counts the zero pivots.
"""
LinearAlgebra.issuccess(f::AAFactorization) = f._factorization.status == SparseStatusOk

"""
    is_factored(f::AAFactorization) -> Bool

Whether `f` has been factorized, with [`factor!`](@ref) or a solve: then
[`refactor!`](@ref) recomputes it, and `factor!` leaves it as is. A factorization that
failed with `check = false` is factorized too;
[`issuccess`](@ref LinearAlgebra.issuccess(::AAFactorization)) tells whether it
succeeded. `refactor!` cannot recompute one that failed on a structurally singular
matrix, which has no symbolic factorization to reuse.
"""
is_factored(f::AAFactorization) = f._factorization.status != SparseYetToBeFactored

"""
    has_inertia(kind) -> Bool

Whether a factorization of kind `kind` (a `SparseFactorization_t`, or a `Symbol` as
[`factor`](@ref) takes) tells the inertia of the factored matrix through
[`inertia`](@ref): Cholesky (once it succeeds, the matrix is positive definite), and
LDLᵀ with threshold partial pivoting (`SparseFactorizationLDLTTPP`, which `:ldlt` and
`SparseFactorizationLDLT` resolve to). It depends on the kind only, so it can be asked
before factorizing; `:auto` gives `false`, since its kind depends on the matrix.
`inertia` still throws for a factorization that failed, and for a complex symmetric (not
Hermitian) matrix, which has no inertia.
"""
has_inertia(kind::SparseFactorization_t) =
    kind in (SparseFactorizationCholesky, SparseFactorizationLDLT, SparseFactorizationLDLTTPP)
has_inertia(kind::Symbol) = has_inertia(_factor_kind(kind))

# Throw the exception for a libSparse status. SparseStatusOk is a no-op, so callers can
# write `_libsparse_throw(result.status, ...)` after every libSparse call. `kind` is the
# factorization kind, which selects the LinearAlgebra exception for a numerical
# failure; `message` is what libSparse reported through its reportError callback.
function _libsparse_throw(status::SparseStatus_t, op::AbstractString,
                          kind::Union{SparseFactorization_t,Nothing} = nothing,
                          message::Union{String,Nothing} = nothing)
    status == SparseStatusOk && return
    status == SparseMatrixIsSingular && throw(LinearAlgebra.SingularException(0))
    if status == SparseStatusFailed
        kind in (SparseFactorizationCholesky, SparseFactorizationCholeskyAtA) &&
            throw(LinearAlgebra.PosDefException(0))
        kind in (SparseFactorizationLDLTUnpivoted, SparseFactorizationLUUnpivoted) &&
            throw(LinearAlgebra.ZeroPivotException(0))
    end
    detail = message === nothing ? "" : ": $message"
    status == SparseParameterError && throw(ArgumentError(
        "libSparse $(op) failed: parameter error" *
        (message === nothing ? " (possibly: the matrix lacks the properties required " *
         "by this factorization, or the factorization is unavailable on this macOS " *
         "version)" : detail)))
    status == SparseStatusFailed && error("libSparse $(op) failed$(detail)")
    status == SparseInternalError && error("libSparse $(op) failed: internal error$(detail)")
    error("libSparse $(op) failed: status=$(status)$(detail)")
end

# the exception for the failure of the factorization `f`
_throw_failure(f::SparseOpaqueFactorization, op::AbstractString,
               message::Union{String,Nothing} = nothing) =
    _libsparse_throw(f.status, op, f.symbolicFactorization.type, message)

# the kind of the computed factorization of `f`
_kind(f::AAFactorization) = f._factorization.symbolicFactorization.type

# The rows of the right-hand side and of the solution: CholeskyAtA solves AᵀA x = b.
function _solve_dims(f::AAFactorization)::Tuple{Int,Int}
    m, n = size(f.matrixObj)::Tuple{Int,Int}
    f._factorization.status != SparseYetToBeFactored &&
        _kind(f) == SparseFactorizationCholeskyAtA && return (n, n)
    return (m, n)
end

function _check_solve_dims(f::AAFactorization, b, x = nothing)
    rows, cols = _solve_dims(f)
    size(b, 1) == rows || throw(DimensionMismatch(
        "the right-hand side has $(size(b, 1)) rows; the factorization needs $rows"))
    x === nothing || size(x, 1) == cols || throw(DimensionMismatch(
        "the solution has $(size(x, 1)) rows; the factorization gives $cols"))
    return rows, cols
end

# Call `solve(fact, args...)`, a libSparse solve with `fact`, the factorization of `f` or
# its transpose (see `_transposed`), with `f` kept alive: the factorization is passed by
# value, and the finalizer of `f` releases it. For QR, hold the lock of `f`: concurrent
# solves with one QR factorization give wrong results.
function _solving(solve::F, f::AAFactorization{T}, fact::SparseOpaqueFactorization{T},
                  args::Vararg{Any,N}) where {F,T,N}
    GC.@preserve f begin
        if _kind(f) == SparseFactorizationQR
            # lock and unlock rather than a closure, which would allocate on every solve
            lock(f._solve_lock)
            try
                solve(fact, args...)
            finally
                unlock(f._solve_lock)
            end
        else
            solve(fact, args...)
        end
    end
    return nothing
end

# As of macOS 26.6, libSparse's LU factorizations of a transpose or an adjoint, and their
# transposes, give wrong solutions for several right-hand sides at once, and right ones
# for one at a time
_by_column(f::AAFactorization, fact::SparseOpaqueFactorization, B::AbstractVecOrMat) =
    size(B, 2) > 1 && _refactor_family(_kind(f)) == :LU && (fact.attributes & ATT_TRANSPOSE) != 0

# x = A \ b, and in place, with the computed factorization `f` of A, or with `fact`, the
# factorization of its transpose or adjoint
function _solve!(f::AAFactorization{T}, b::StridedVecOrMat{T}, x::StridedVecOrMat{T},
                 fact::SparseOpaqueFactorization{T} = f._factorization) where T
    if _by_column(f, fact, b)
        for j in axes(b, 2)
            _solve!(f, view(b, :, j), view(x, :, j), fact)
        end
    else
        _solving(SparseSolve, f, fact, b, x)
    end
    return x
end
function _solve!(f::AAFactorization{T}, xb::StridedVecOrMat{T},
                 fact::SparseOpaqueFactorization{T} = f._factorization) where T
    if _by_column(f, fact, xb)
        for j in axes(xb, 2)
            _solve!(f, view(xb, :, j), fact)
        end
    else
        _solving(SparseSolve, f, fact, xb)
    end
    return xb
end

"""
    solve(f::AAFactorization, b::StridedVecOrMat)

Solve the linear system `Ax = b` using Apple's Sparse Solvers, returning the solution `x`.
The factorization is computed lazily on the first call if not already factored.
Equivalent to `f \\ b`.

For a rectangular `A`, `x` is the least-squares solution (QR, for a tall `A`) or the
minimum-norm solution (QR, for a wide `A`). A CholeskyAtA factorization solves
`AᵀA x = b` (`AᴴA x = b` for complex `A`), so `b` has as many rows as `A` has columns.

`transpose(f) \\ b` and `f' \\ b` (and `ldiv!` with them) solve `Aᵀx = b` and
`Aᴴx = b` with the same factorization.
"""
function solve(aa_fact::AAFactorization{T}, b::StridedVecOrMat{T}) where T<:vTypes
    _check_solve_dims(aa_fact, b)
    factor!(aa_fact)
    _, cols = _check_solve_dims(aa_fact, b)   # the kind is known now
    return _solve!(aa_fact, b, Array{T}(undef, cols, size(b)[2:end]...))
end

Base.:(\)(aa_fact::AAFactorization{T}, b::StridedVecOrMat{T}) where T<:vTypes = solve(aa_fact, b)

"""
    solve!(f::AAFactorization, xb::StridedVecOrMat)

Solve the linear system `Ax = b` in-place, overwriting `xb` with the solution.
On input `xb` contains the right-hand side `b`; on output it contains the solution `x`.
Equivalent to `ldiv!(f, xb)`. For a rectangular `A`, `xb` is a vector of
`max(size(A)...)` elements (a matrix cannot hold both `b` and `x`).
"""
function solve!(aa_fact::AAFactorization{T}, xb::StridedVecOrMat{T}) where T<:vTypes
    factor!(aa_fact)
    m, n = size(aa_fact.matrixObj)
    # (libSparse treats a CholeskyAtA of a rectangular matrix as the other rectangular
    # factorizations here)
    xb isa StridedMatrix && m != n && throw(ArgumentError(
        "an in-place solve with a rectangular factorization needs a vector: a matrix " *
        "cannot hold both the right-hand side and the solution"))
    # (a rectangular system takes a vector of max(m, n) elements, which the solve checks)
    m == n && _check_solve_dims(aa_fact, xb)
    return _solve!(aa_fact, xb) # written in imitation of KLU.jl, which also returns
end

LinearAlgebra.ldiv!(aa_fact::AAFactorization{T}, xb::StridedVecOrMat{T}) where T<:vTypes =
        solve!(aa_fact, xb)

function LinearAlgebra.ldiv!(x::StridedVecOrMat{T},
                            aa_fact::AAFactorization{T},
                            b::StridedVecOrMat{T}) where T<:vTypes
    _check_solve_dims(aa_fact, b, x)
    factor!(aa_fact)
    _check_solve_dims(aa_fact, b, x)
    return _solve!(aa_fact, b, x)
end

"""
    size(f::AAFactorization)

The size of the system that `f` solves: that of its matrix `A`, or of `AᵀA` (`AᴴA`) for
a CholeskyAtA factorization.
"""
Base.size(f::AAFactorization) = _solve_dims(f)
Base.size(f::AAFactorization, d::Integer) = d <= 2 ? size(f)[d] : 1

# ============================================================
# Solves with the transpose and the adjoint (transpose(f) \ b, f' \ b)
# ============================================================

const _AATransposed{T} = Union{LinearAlgebra.TransposeFactorization{T,<:AAFactorization{T}},
                               LinearAlgebra.AdjointFactorization{T,<:AAFactorization{T}}}

# The factorization that solves with the transpose or the adjoint (`adjoint`) of the
# matrix of `f`, and whether to solve with its conjugate instead, since conj(M) x = b
# where M conj(x) = conj(b). libSparse marks the transpose and the adjoint in the
# attributes of a factorization, but as of macOS 26.6 reads them by kind: LU reads either as the
# transpose, and a complex QR either as the adjoint; Cholesky and LDLᵀ ignore them, and
# CholeskyAtA gives wrong solutions with them. Each solve is one of those the kind
# reads, or the conjugate of one.
function _transposed(f::AAFactorization{T}, adjoint::Bool) where T
    fact = f._factorization
    kind = _kind(f)
    if kind in _SYMMETRIC_KINDS || kind == SparseFactorizationCholeskyAtA
        # the transpose of a Hermitian matrix is its conjugate, and the adjoint of a
        # complex symmetric one; libSparse solves with the matrix itself
        hermitian = kind == SparseFactorizationCholeskyAtA || ishermitian(f.matrixObj)
        return fact, T <: Complex && hermitian != adjoint
    end
    # the view that libSparse solves with now: the matrix it factored (an LU of a view
    # marks the view), transposed, and conjugated
    att = fact.attributes
    t = (att & ATT_TRANSPOSE) != 0
    c = T <: Complex && t && (att & ATT_CONJUGATE_TRANSPOSE) != 0
    # transposed, and for the adjoint conjugated
    t, c = !t, T <: Complex && xor(c, adjoint)
    # a complex QR marks the adjoint; the others the transpose
    adjoint_mark = T <: Complex && kind == SparseFactorizationQR
    mark = !t ? att_type(0) : adjoint_mark ? ATT_TRANSPOSE | ATT_CONJUGATE_TRANSPOSE : ATT_TRANSPOSE
    marked = SparseOpaqueFactorization{T}(fact.status,
        (att & ~(ATT_TRANSPOSE | ATT_CONJUGATE_TRANSPOSE)) | mark, fact.symbolicFactorization,
        fact.userFactorStorage, fact.numericFactorization, fact.solveWorkspaceRequiredStatic,
        fact.solveWorkspaceRequiredPerRHS)
    return marked, t && adjoint_mark ? !c : c
end

# the transposed system: its right-hand side has as many rows as the solution of `f`
function _check_transposed_dims(F::_AATransposed, b, x = nothing)
    cols, rows = _solve_dims(parent(F))
    size(b, 1) == rows || throw(DimensionMismatch(
        "the right-hand side has $(size(b, 1)) rows; the factorization needs $rows"))
    x === nothing || size(x, 1) == cols || throw(DimensionMismatch(
        "the solution has $(size(x, 1)) rows; the factorization gives $cols"))
    return rows, cols
end

function LinearAlgebra.ldiv!(x::StridedVecOrMat{T}, F::_AATransposed{T},
                             b::StridedVecOrMat{T}) where T<:vTypes
    f = parent(F)
    _check_transposed_dims(F, b, x)
    factor!(f)
    _check_transposed_dims(F, b, x)   # the kind is known now
    fact, conjugate = _transposed(f, F isa LinearAlgebra.AdjointFactorization)
    conjugate || return _solve!(f, b, x, fact)
    _solve!(f, conj(b), x, fact)
    return conj!(x)
end

function LinearAlgebra.ldiv!(F::_AATransposed{T}, xb::StridedVecOrMat{T}) where T<:vTypes
    f = parent(F)
    factor!(f)
    m, n = size(f.matrixObj)
    xb isa StridedMatrix && m != n && throw(ArgumentError(
        "an in-place solve with a rectangular factorization needs a vector: a matrix " *
        "cannot hold both the right-hand side and the solution"))
    m == n && _check_transposed_dims(F, xb)
    fact, conjugate = _transposed(f, F isa LinearAlgebra.AdjointFactorization)
    conjugate && conj!(xb)
    try
        _solve!(f, xb, fact)
    finally
        # conjugates the solution back, or the right-hand side if the solve threw
        conjugate && conj!(xb)
    end
    return xb
end

function Base.:(\)(F::_AATransposed{T}, b::StridedVecOrMat{T}) where T<:vTypes
    _check_transposed_dims(F, b)
    factor!(parent(F))
    _, cols = _check_transposed_dims(F, b)
    return ldiv!(Array{T}(undef, cols, size(b)[2:end]...), F, b)
end

# ============================================================
# refactor! (numeric refactor reusing a symbolic factorization)
# ============================================================

"""
    refactor!(f::AAFactorization, A::AASparseMatrix; options...)
    refactor!(f::AAFactorization, A::SparseMatrixCSC; options...)
    refactor!(f::AAFactorization; options...)

Recompute the numeric factorization stored in `f` using the values of `A`,
**reusing the existing symbolic factorization** (the fill-reducing ordering and
sparsity analysis). `A` must have the **same sparsity pattern** and be stored the same way (both
triangles, or the same one triangle of a symmetric or Hermitian matrix) as the
matrix `f` was originally factored from; only its numeric values may differ.

Without `A`, `f` is refactorized from the current values of the matrix it holds:
the `AASparseMatrix` it was built from, or the last one passed to `refactor!` (a
`SparseMatrixCSC` is copied into a new one, which `f` holds). Its values can be
updated in place through `nonzeros`, without building a new matrix.

This is substantially cheaper than building a fresh [`AAFactorization`](@ref)
whenever a matrix changes values but not structure — the common case in Newton
iterations, implicit time stepping, and parameter sweeps.

For LU/Cholesky/LDLᵀ factorizations you can equivalently use the
`LinearAlgebra`-style spellings `lu!(f, A)`, `cholesky!(f, A)`, and `ldlt!(f, A)`
(matching `SparseArrays`' symbolic-reuse API); they require `f` to already hold a
factorization of the matching kind and delegate here. QR reuse has no stdlib
spelling, so use `refactor!` directly for it.

The numeric options `scaling`, `pivot_tolerance` and `zero_tolerance` (see
[`factor!`](@ref)) can be changed for this and later refactorizations, e.g. to
raise the pivot threshold after an inaccurate solve; the ordering is part of the
symbolic factorization and cannot change, nor can `SparseScalingHungarianScalingAndOrdering`
be used, or changed from: a factorization that uses it can only be refactorized with
its options unchanged. libSparse's in-place refactorization keeps the options of the
original factorization, so when the numeric options differ from those of the current
factorization, or when that factorization failed (see `check` below), `refactor!`
instead computes a new numeric factorization from the existing symbolic one (which
also reuses the ordering and analysis, but allocates new factor storage).

`f` must already hold a completed factorization (call [`factor!`](@ref) or
[`solve`](@ref) at least once first); otherwise an `ArgumentError` is thrown. The
last numeric factorization may have failed (with `check = false`): its symbolic
factorization is reused (except with `SparseScalingHungarianScalingAndOrdering`,
which libSparse applies only when it also builds the symbolic factorization: build a
new one with [`factor`](@ref)). If the refactorization fails, `refactor!` throws, unless
`check = false`, and `issuccess` tells the outcome.
The factorization object `f` is mutated in place and returned. After
`refactor!`, `f` references `A`'s data, so keep `A` alive as long as `f` is used.

!!! warning
    Apple's libSparse does not validate that the new pattern matches the old
    one. Passing a matrix with a different sparsity pattern is undefined
    behavior. The dimensions and stored nonzero count are checked here as a
    cheap guard, but an identical count with a different pattern will not be
    caught.
"""
function refactor!(aa_fact::AAFactorization{T}, A::AASparseMatrix{T};
                   scaling = nothing, pivot_tolerance = nothing,
                   zero_tolerance = nothing, order = nothing, perm = nothing,
                   check::Bool = true) where T<:vTypes
    order === nothing && perm === nothing || throw(ArgumentError(
        "refactor! cannot change the ordering, which belongs to the symbolic " *
        "factorization; build a new factorization with factor instead"))
    scaling == SparseScalingHungarianScalingAndOrdering && throw(ArgumentError(
        "SparseScalingHungarianScalingAndOrdering also orders the matrix, so " *
        "refactor! cannot use it"))
    status = aa_fact._factorization.status
    status == SparseYetToBeFactored && throw(ArgumentError(
        "refactor! requires an already-computed factorization; call factor! or " *
        "solve first"))
    _has_numeric(aa_fact._factorization) || throw(ArgumentError(
        "the failed factorization ($status) has no symbolic factorization to reuse " *
        "(the matrix is structurally singular); build a new factorization with factor"))
    _check_storage(aa_fact._factorization.symbolicFactorization.type, A)
    old = aa_fact.matrixObj
    size(old) == size(A) || throw(DimensionMismatch(
        "refactor! requires matching dimensions: factored matrix is $(size(old)), " *
        "new matrix is $(size(A))"))
    length(old._nzval) == length(A._nzval) || throw(ArgumentError(
        "refactor! requires the same number of stored nonzeros (same sparsity " *
        "pattern): factored matrix has $(length(old._nzval)), new matrix has " *
        "$(length(A._nzval))"))
    _storage(old) == _storage(A) || throw(ArgumentError(
        "refactor! requires the new matrix to be stored as the factored one (ordinary, " *
        "symmetric or Hermitian, and the same triangle): the factored matrix is " *
        "$(_storage_string(old)), the new matrix is $(_storage_string(A))"))

    # The symbolic factorization's `attributes` field is zeroed, so the
    # Hermitian-vs-symmetric distinction (needed only for complex Cholesky/LDLT
    # refactor, which has dedicated Hermitian kernels) must come from the NEW
    # matrix `A`. Real Hermitian == symmetric, so real types stay :Symmetric.
    # Only the Cholesky and LDLᵀ family has Hermitian kernels: a QR or LU of a
    # Hermitian matrix keeps its own.
    family = _refactor_family(aa_fact._factorization.symbolicFactorization.type)
    family == :Symmetric && T <: Complex && ishermitian(A) && (family = :Hermitian)
    new_options, scaling_vector = _numeric_options_with(aa_fact, scaling, pivot_tolerance,
                                                        zero_tolerance)
    _check_scaling(aa_fact._factorization.symbolicFactorization.type, A, new_options.scalingMethod)
    _check_scaling_vector(aa_fact._factorization.symbolicFactorization.type, A, new_options,
                          scaling_vector)
    # The stored options are those libSparse applied to the current numeric factors
    # (they are stored only once applied), which its in-place refactorization keeps.
    # After a failed numeric factorization, libSparse's record of the options is not
    # valid, and an in-place refactorization does not restore it, so recovering from a
    # failure goes through a new numeric factorization too.
    stored = aa_fact._numeric_options
    if issuccess(aa_fact) &&
            (new_options.scalingMethod, new_options.pivotTolerance, new_options.zeroTolerance) ==
            (stored.scalingMethod, stored.pivotTolerance, stored.zeroTolerance)
        nfopts = aa_fact._numeric_options_ref
        nfopts[] = new_options
        factref = aa_fact._factorization_ref
        factref[] = aa_fact._factorization
        GC.@preserve A scaling_vector begin
            _refactor_in_place!(factref, A.matrix, nfopts, family, aa_fact._workspace)
        end
        new_fact = factref[]
        # updated in place: holds its numeric factors even if it failed
        held = true
        message = _take_reported_error()
    else
        # libSparse applies this scaling only in a combined symbolic and numeric
        # factorization, and reports an error otherwise
        stored.scalingMethod == SparseScalingHungarianScalingAndOrdering && throw(ArgumentError(
            issuccess(aa_fact) ?
            "a factorization that uses SparseScalingHungarianScalingAndOrdering can only " *
            "be refactorized with its options unchanged; build a new factorization with " *
            "factor to change them" :
            "a failed factorization that uses SparseScalingHungarianScalingAndOrdering " *
            "cannot be refactorized; build a new factorization with factor"))
        old_fact = aa_fact._factorization
        new_fact = GC.@preserve A scaling_vector SparseFactor(old_fact.symbolicFactorization,
                                                              A.matrix, new_options)
        message = _take_reported_error()
        if !(new_fact.status == SparseStatusOk || _numerical_failure(new_fact))
            # an argument error: keep the current factorization
            _release(new_fact, false)
            _throw_failure(new_fact, "refactor", message)
        end
        _release(old_fact, aa_fact._held)
        # a failure here has freed its numeric factors
        held = new_fact.status == SparseStatusOk
    end
    aa_fact._numeric_options = new_options
    aa_fact._scaling = scaling_vector
    # store the result even if it failed: libSparse has overwritten the numeric factors
    aa_fact._factorization = new_fact
    aa_fact._held = held
    # Keep the new matrix alive: its CSC buffers now back the numeric factors'
    # input, and dropping the old wrapper avoids confusion about which values
    # the factorization reflects.
    aa_fact.matrixObj = A
    # an argument error throws even with check = false
    (check || !_numerical_failure(new_fact)) && _throw_failure(new_fact, "refactor", message)
    return aa_fact
end

# any index type, and any element type, converted to that of the factorization; stored as
# the matrix that `aa_fact` holds: one triangle of a symmetric (Hermitian) matrix, or both
function refactor!(aa_fact::AAFactorization{T}, A::SparseMatrixCSC; options...) where T<:vTypes
    S = eltype(A) === T ? A : SparseMatrixCSC{T}(A)
    old = aa_fact.matrixObj
    uplo = (old.matrix.structure.attributes & ATT_TRIANGLE_MASK) == ATT_UPPER_TRIANGLE ? :U : :L
    # only one triangle is read: test the values, as factor does
    ishermitian(old) && T <: Complex && !ishermitian(S) && throw(ArgumentError(
        "the factorization holds a Hermitian matrix stored as one triangle, but A is " *
        "not Hermitian"))
    issymmetric(old) && !(T <: Complex && ishermitian(old)) && !issymmetric(S) && throw(ArgumentError(
        "the factorization holds a symmetric matrix stored as one triangle, but A is " *
        "not symmetric"))
    B = (ishermitian(old) && T <: Complex ? AASparseMatrix(Hermitian(S, uplo)) :
         issymmetric(old)                 ? AASparseMatrix(Symmetric(S, uplo)) :
                                            AASparseMatrix(S))::AASparseMatrix{T}
    # read through the same transpose or adjoint as the factored matrix
    return refactor!(aa_fact, _with_view(B, _view(old)); options...)
end

refactor!(aa_fact::AAFactorization; options...) = refactor!(aa_fact, aa_fact.matrixObj; options...)

# LinearAlgebra-style spellings of `refactor!`, matching how SparseArrays exposes
# symbolic-factorization reuse (`lu!(F, A)` for UMFPACK, `cholesky!(F, A)` /
# `ldlt!(F, A)` for CHOLMOD). They dispatch on our own `AAFactorization`, so they
# are not type piracy and do not touch Julia's `SparseMatrixCSC` factorizations.
# Each requires `F` to already hold a factorization of the matching kind, then
# delegates to `refactor!`. (QR reuse has no stdlib spelling — use `refactor!`.)
_is_lu_kind(t::SparseFactorization_t) = _refactor_family(t) == :LU
_is_cholesky_kind(t::SparseFactorization_t) = t == SparseFactorizationCholesky
_is_ldlt_kind(t::SparseFactorization_t) =
    t in (SparseFactorizationLDLT, SparseFactorizationLDLTUnpivoted,
          SparseFactorizationLDLTSBK, SparseFactorizationLDLTTPP)

function _assert_refactor_kind(aa_fact::AAFactorization, pred, name::AbstractString)
    f = aa_fact._factorization
    # If F isn't factored yet, let refactor! raise the clearer "call factor! first";
    # a failed factorization (check = false) still has a kind to check.
    _has_numeric(f) || return
    pred(f.symbolicFactorization.type) || throw(ArgumentError(
        "$name requires F to hold the matching factorization kind; it holds " *
        "$(f.symbolicFactorization.type). Build F with that factorization first."))
    return
end

for (fn, pred) in ((:lu!, :_is_lu_kind),
                   (:cholesky!, :_is_cholesky_kind),
                   (:ldlt!, :_is_ldlt_kind))
    for AT in (:(AASparseMatrix{T}), :SparseMatrixCSC)
        @eval LinearAlgebra.$fn(aa_fact::AAFactorization{T}, A::$AT; kwargs...) where T<:vTypes =
            (_assert_refactor_kind(aa_fact, $pred, $(string(fn))); refactor!(aa_fact, A; kwargs...))
    end
end

# ============================================================
# AASparseMatrix -> SparseMatrixCSC round-trip
# ============================================================

"""
    SparseMatrixCSC(A::AASparseMatrix)

Materialize an Accelerate `AASparseMatrix` back into a standard Julia
`SparseMatrixCSC`. The transpose/adjoint/symmetric/Hermitian/triangular
attribute bits are honored, so the result equals the logical matrix `A`
represents (`size`, `getindex`).
"""
function SparseArrays.SparseMatrixCSC(A::AASparseMatrix{T}) where {T<:vTypes}
    attrs = A.matrix.structure.attributes
    transposed = (attrs & ATT_TRANSPOSE) != 0
    conj_t     = (attrs & ATT_CONJUGATE_TRANSPOSE) != 0
    # Rebuild the raw *stored* CSC from the underlying buffers. These describe
    # the matrix in libSparse's own (untransposed, lower/upper-as-stored) layout.
    rawrows = Int(A.matrix.structure.rowCount)
    rawcols = Int(A.matrix.structure.columnCount)
    raw = SparseMatrixCSC{T,Int64}(rawrows, rawcols,
                                   Int64.(A._colptr) .+ 1,
                                   Int64.(A._rowval) .+ 1,
                                   copy(A._nzval))

    sym  = issymmetric(A)
    herm = T <: Complex && ishermitian(A)
    if sym || herm
        # Stored as one triangle (plus diagonal); reflect to the full matrix.
        # For symmetric/Hermitian kind, istril/istriu return false (they only
        # report the *triangular* kind), so read the triangle bit directly.
        lower = (attrs & ATT_TRIANGLE_MASK) == ATT_LOWER_TRIANGLE
        tri = lower ? tril(raw) : triu(raw)
        offdiag = lower ? tril(raw, -1) : triu(raw, 1)
        full = tri + (herm ? adjoint(offdiag) : transpose(offdiag))
        return SparseMatrixCSC{T,Int64}(full)
    end

    # Ordinary / triangular matrices: apply the view bits to the raw CSC.
    out = raw
    if transposed
        out = conj_t ? SparseMatrixCSC{T,Int64}(copy(adjoint(out))) :
                       SparseMatrixCSC{T,Int64}(copy(transpose(out)))
    end
    return out
end

# ============================================================
# Display and conversion
# ============================================================
# AASparseMatrix is the storage libSparse factorizes, not an AbstractMatrix: anything
# else goes through SparseMatrixCSC(M).

function Base.show(io::IO, M::AASparseMatrix)
    print(io, "AASparseMatrix(")
    show(io, SparseMatrixCSC(M))
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", M::AASparseMatrix)
    m, n = size(M)
    print(io, m, "×", n, " ")
    show(io, typeof(M))
    println(io, ":")
    Base.print_array(io, SparseMatrixCSC(M))
end

"""
    Matrix(A::AASparseMatrix)
    Array(A::AASparseMatrix)

Copy an `AASparseMatrix` into a dense `Matrix`, as the logical matrix it represents.
"""
Base.Matrix(M::AASparseMatrix) = Matrix(SparseMatrixCSC(M))
Base.Array(M::AASparseMatrix) = Matrix(M)

# ============================================================
# Factorization entry points on AASparseMatrix
# ============================================================
# These dispatch on our own `AASparseMatrix`, NOT on `SparseMatrixCSC`, so they
# do not pirate or override Julia's UMFPACK/CHOLMOD sparse solvers. The explicit
# path for a Julia sparse matrix is e.g. `lu(AASparseMatrix(A))`.

"""
    lu(A::AASparseMatrix) -> AAFactorization

LU factorization of `A` via Apple's Sparse solvers (requires macOS 15.5+ for the
libSparse LU path). Dispatches on `AASparseMatrix`, so it does not override
Julia's `lu(::SparseMatrixCSC)`.
"""
LinearAlgebra.lu(A::AASparseMatrix; kwargs...) = (f = AAFactorization(A); factor!(f, SparseFactorizationLU; kwargs...); f)

"""
    cholesky(A::AASparseMatrix) -> AAFactorization

Cholesky factorization of `A` via Apple's Sparse solvers. `A` must be symmetric
(real) or Hermitian (complex) and positive definite. Dispatches on
`AASparseMatrix`, so it does not override Julia's `cholesky(::SparseMatrixCSC)`.
"""
LinearAlgebra.cholesky(A::AASparseMatrix; kwargs...) = (f = AAFactorization(A); factor!(f, SparseFactorizationCholesky; kwargs...); f)

"""
    qr(A::AASparseMatrix) -> AAFactorization

QR factorization of `A` via Apple's Sparse solvers. Works for rectangular
matrices and solves least-squares systems through `\\`. Dispatches on
`AASparseMatrix`, so it does not override Julia's `qr(::SparseMatrixCSC)`.
"""
LinearAlgebra.qr(A::AASparseMatrix; kwargs...) = (f = AAFactorization(A); factor!(f, SparseFactorizationQR; kwargs...); f)

"""
    ldlt(A::AASparseMatrix) -> AAFactorization

LDLᵀ factorization of `A` via Apple's Sparse solvers, for symmetric/Hermitian
(indefinite) matrices. Dispatches on `AASparseMatrix`, so it does not override
Julia's `ldlt(::SparseMatrixCSC)`.
"""
LinearAlgebra.ldlt(A::AASparseMatrix; kwargs...) = (f = AAFactorization(A); factor!(f, SparseFactorizationLDLT; kwargs...); f)

# ============================================================
# Iterative-solver option structs
# ============================================================
# libSparse's option structs have no bitfields, so Clang.jl emits them field-typed
# and we use the generated `LibAccelerate` definitions directly. A zeroed field selects the library
# default (e.g. maxIterations 0 → 100, rtol 0 → sqrt(eps)).

"""Options for the conjugate-gradient iterative solver. Zeroed fields select
libSparse defaults (`maxIterations` 0 → 100, `rtol` 0 → `sqrt(eps)`)."""
const SparseCGOptions = LibAccelerate.SparseCGOptions
SparseCGOptions(; maxIterations::Integer = 0, atol::Real = 0.0, rtol::Real = 0.0) =
    SparseCGOptions(C_NULL, Cint(maxIterations), Float64(atol), Float64(rtol), C_NULL)

"""Options for the GMRES iterative solver. `variant` is `0`=DQGMRES (default),
`1`=GMRES, `2`=FGMRES; `nvec` is the number of orthogonalization vectors."""
const SparseGMRESOptions = LibAccelerate.SparseGMRESOptions
SparseGMRESOptions(; variant::Integer = 0, nvec::Integer = 0, maxIterations::Integer = 0,
                   atol::Real = 0.0, rtol::Real = 0.0) =
    SparseGMRESOptions(C_NULL, UInt8(variant), Cint(nvec), Cint(maxIterations),
                       Float64(atol), Float64(rtol), C_NULL)

"""Options for the LSMR least-squares iterative solver. `lambda` is the
(Tikhonov) damping factor; `nvec` the number of local-reorthogonalization
vectors; `convergenceTest` `0`=default, `1`=Fong-Saunders."""
const SparseLSMROptions = LibAccelerate.SparseLSMROptions
SparseLSMROptions(; lambda::Real = 0.0, nvec::Integer = 0, convergenceTest::Integer = 0,
                  atol::Real = 0.0, rtol::Real = 0.0, btol::Real = 0.0,
                  conditionLimit::Real = 0.0, maxIterations::Integer = 0) =
    SparseLSMROptions(C_NULL, Float64(lambda), Cint(nvec), Cint(convergenceTest),
                      Float64(atol), Float64(rtol), Float64(btol),
                      Float64(conditionLimit), Cint(maxIterations), C_NULL)

# The 264-byte `SparseIterativeMethod`: a method tag (CG=0, GMRES=1, LSMR=2) at
# offset 0 and a 256-byte options union at offset 8. We pack the chosen option
# struct's bytes into the union payload.
struct SparseIterativeMethod
    method::Cint
    _reserved::Cint
    options::NTuple{256,UInt8}
end

function _pack_iter_options(opt)::NTuple{256,UInt8}
    buf = zeros(UInt8, 256)
    r = Ref(opt)
    GC.@preserve r buf begin
        unsafe_copyto!(pointer(buf),
                       Ptr{UInt8}(Base.unsafe_convert(Ptr{typeof(opt)}, r)),
                       sizeof(opt))
        return unsafe_load(Ptr{NTuple{256,UInt8}}(pointer(buf)))
    end
end

_iter_method(::Val{:cg},    o::SparseCGOptions)    = SparseIterativeMethod(Cint(0), Cint(0), _pack_iter_options(o))
_iter_method(::Val{:gmres}, o::SparseGMRESOptions) = SparseIterativeMethod(Cint(1), Cint(0), _pack_iter_options(o))
_iter_method(::Val{:lsmr},  o::SparseLSMROptions)  = SparseIterativeMethod(Cint(2), Cint(0), _pack_iter_options(o))

@enum SparseIterativeStatus_t::Int32 begin
    SparseIterativeConverged = Integer(LibAccelerate.SparseIterativeConverged)
    SparseIterativeMaxIterations = Integer(LibAccelerate.SparseIterativeMaxIterations)
    SparseIterativeParameterError = Integer(LibAccelerate.SparseIterativeParameterError)
    SparseIterativeIllConditioned = Integer(LibAccelerate.SparseIterativeIllConditioned)
    SparseIterativeInternalError = Integer(LibAccelerate.SparseIterativeInternalError)
end

# The package's enums print their names from a table.
function _print_enum(io::IO, x, names)
    for (v, name) in names
        v == x && return print(io, name)
    end
    return print(io, Integer(x))
end

for E in (SparseFactorization_t, SparseOrder_t,
          SparseScaling_t, SparseStatus_t, SparseControl_t, SparseIterativeStatus_t)
    names = Tuple(v => String(Symbol(v)) for v in instances(E))
    @eval Base.print(io::IO, x::$E) = _print_enum(io, x, $names)
end

# ============================================================
# Preconditioners (opaque handle)
# ============================================================

const SparsePreconditioner_t = LibAccelerate.SparsePreconditioner_t
const SparsePreconditionerNone       = SparsePreconditioner_t(LibAccelerate.SparsePreconditionerNone)
const SparsePreconditionerUser       = SparsePreconditioner_t(LibAccelerate.SparsePreconditionerUser)
const SparsePreconditionerDiagonal   = SparsePreconditioner_t(LibAccelerate.SparsePreconditionerDiagonal)
const SparsePreconditionerDiagScaling = SparsePreconditioner_t(LibAccelerate.SparsePreconditionerDiagScaling)

# Layout mirrors libSparse's SparseOpaquePreconditioner_* (type, mem, apply).
# All fields are pointers/ints, so the layout is identical for real and complex T
# (T is a phantom used only for dispatch).
struct SparseOpaquePreconditioner{T<:vTypes}
    type::SparsePreconditioner_t
    mem::Ptr{Cvoid}
    apply::Ptr{Cvoid}
end

"""Opaque preconditioner handle for the iterative solvers. Build with
[`AAPreconditioner`](@ref). Wraps a libSparse `SparseOpaquePreconditioner`; the
backing memory is released by a finalizer."""
mutable struct AAPreconditioner{T<:vTypes}
    const _p::SparseOpaquePreconditioner{T}
    const _matrix::AASparseMatrix{T}   # keep the source matrix rooted for the handle's life
end

function _precond_symbol(p::Symbol)
    p === :diagonal    && return SparsePreconditionerDiagonal
    p === :diagscaling && return SparsePreconditionerDiagScaling
    throw(ArgumentError("unknown preconditioner :$(p); use :diagonal or :diagscaling"))
end

for (T, suff) in _RAW_SUFFIX
    create  = Symbol(:_SparseCreatePreconditioner_, suff)
    release = Symbol(:_SparseReleaseOpaquePreconditioner_, suff)
    RawMatrix  = Symbol(:SparseMatrix_, suff)
    RawPrecond = Symbol(:SparseOpaquePreconditioner_, suff)
    @eval function _create_preconditioner(type::SparsePreconditioner_t, A::AASparseMatrix{$T})
        # `_SparseCreatePreconditioner` reads A's structure/data (raw pointers into
        # A's CSC buffers), so keep A rooted across the call.
        mref = Ref(A.matrix)
        raw = GC.@preserve A mref begin
            LibAccelerate.$create(type, _rawptr(LibAccelerate.$RawMatrix, mref))
        end
        obj = AAPreconditioner{$T}(SparseOpaquePreconditioner{$T}(raw.type, raw.mem, raw.apply), A)
        finalizer(obj) do o
            if o._p.type != SparsePreconditionerNone
                # Release the internally-allocated backing store. A stack `Ref`
                # copy is fine: the C call frees `->mem`, which is shared by the
                # copy. The finalizer runs once, so there is no double free.
                pref = Ref(o._p)
                GC.@preserve pref begin
                    LibAccelerate.$release(_rawptr(LibAccelerate.$RawPrecond, pref))
                end
            end
        end
        return obj
    end
end

"""
    AAPreconditioner(A::AASparseMatrix; kind = :diagonal)

Construct a preconditioner for `A` to accelerate the iterative solvers
([`solve`](@ref) with a `method` keyword). `kind` is `:diagonal` (Jacobi) or
`:diagscaling`. `Float32`/`Float64`, and (macOS 15.5+) `ComplexF32`/`ComplexF64`.
"""
function AAPreconditioner(A::AASparseMatrix{T}; kind::Symbol = :diagonal) where {T<:vTypes}
    return _create_preconditioner(_precond_symbol(kind), A)
end

# ============================================================
# Iterative solve (CG / GMRES / LSMR)
# ============================================================
# The public iterative `SparseSolve(method, A, B, X[, precond])` entry points are
# exported (mangled) symbols; they build the operator-apply block internally, so
# we call them directly. A is passed by value (raw pointers into the CSC buffers
# → GC.@preserve the wrapper); B/X convert to DenseMatrix (rooting their arrays).

const _ITER_SOLVE_SYMS = Dict(
    # T => (base, enumPrecond, opaquePrecond)
    Cfloat => (
        :_Z11SparseSolve21SparseIterativeMethod18SparseMatrix_Float17DenseMatrix_FloatS1_,
        :_Z11SparseSolve21SparseIterativeMethod18SparseMatrix_Float17DenseMatrix_FloatS1_i,
        :_Z11SparseSolve21SparseIterativeMethod18SparseMatrix_Float17DenseMatrix_FloatS1_32SparseOpaquePreconditioner_Float),
    Cdouble => (
        :_Z11SparseSolve21SparseIterativeMethod19SparseMatrix_Double18DenseMatrix_DoubleS1_,
        :_Z11SparseSolve21SparseIterativeMethod19SparseMatrix_Double18DenseMatrix_DoubleS1_i,
        :_Z11SparseSolve21SparseIterativeMethod19SparseMatrix_Double18DenseMatrix_DoubleS1_33SparseOpaquePreconditioner_Double),
    # complex variants (macOS 15.5+). CG requires a Hermitian(-positive-definite)
    # matrix; GMRES/LSMR are general.
    ComplexF32 => (
        :_Z11SparseSolve21SparseIterativeMethod26SparseMatrix_Complex_Float25DenseMatrix_Complex_FloatS1_,
        :_Z11SparseSolve21SparseIterativeMethod26SparseMatrix_Complex_Float25DenseMatrix_Complex_FloatS1_i,
        :_Z11SparseSolve21SparseIterativeMethod26SparseMatrix_Complex_Float25DenseMatrix_Complex_FloatS1_40SparseOpaquePreconditioner_Complex_Float),
    ComplexF64 => (
        :_Z11SparseSolve21SparseIterativeMethod27SparseMatrix_Complex_Double26DenseMatrix_Complex_DoubleS1_,
        :_Z11SparseSolve21SparseIterativeMethod27SparseMatrix_Complex_Double26DenseMatrix_Complex_DoubleS1_i,
        :_Z11SparseSolve21SparseIterativeMethod27SparseMatrix_Complex_Double26DenseMatrix_Complex_DoubleS1_41SparseOpaquePreconditioner_Complex_Double),
)
for (T, (base, enumsym, opaquesym)) in _ITER_SOLVE_SYMS
    @eval _iter_solve!(m::SparseIterativeMethod, A::SparseMatrix{$T},
            B::StridedMatrix{$T}, X::StridedMatrix{$T}) =
        @ccall LIBSPARSE.$base(m::SparseIterativeMethod, A::SparseMatrix{$T},
            B::DenseMatrix{$T}, X::DenseMatrix{$T})::SparseIterativeStatus_t
    @eval _iter_solve!(m::SparseIterativeMethod, A::SparseMatrix{$T},
            B::StridedMatrix{$T}, X::StridedMatrix{$T}, pre::SparsePreconditioner_t) =
        @ccall LIBSPARSE.$enumsym(m::SparseIterativeMethod, A::SparseMatrix{$T},
            B::DenseMatrix{$T}, X::DenseMatrix{$T}, pre::SparsePreconditioner_t)::SparseIterativeStatus_t
    @eval _iter_solve!(m::SparseIterativeMethod, A::SparseMatrix{$T},
            B::StridedMatrix{$T}, X::StridedMatrix{$T}, pre::SparseOpaquePreconditioner{$T}) =
        @ccall LIBSPARSE.$opaquesym(m::SparseIterativeMethod, A::SparseMatrix{$T},
            B::DenseMatrix{$T}, X::DenseMatrix{$T}, pre::SparseOpaquePreconditioner{$T})::SparseIterativeStatus_t
end

function _check_iter_status(status::SparseIterativeStatus_t)
    status == SparseIterativeConverged && return
    status == SparseIterativeMaxIterations &&
        (@warn "iterative solver reached its iteration limit without converging"; return)
    status == SparseIterativeParameterError &&
        throw(ArgumentError("iterative solve failed: parameter error " *
            "(check the matrix/RHS dimensions and that CG's matrix is symmetric)"))
    status == SparseIterativeIllConditioned &&
        error("iterative solve failed: matrix is ill-conditioned")
    error("iterative solve failed: status = $status")
end

"""
    solve(A, b; method = :direct, kind = :auto, preconditioner = :none,
          atol = 0, rtol = 0, maxiter = 0, nvec = 0, variant = :dqgmres, lambda = 0)

Solve `A x = b`, returning `x`. `A` is an [`AASparseMatrix`](@ref) or a plain
`SparseMatrixCSC` (any index type; element and right-hand-side types are
promoted to the nearest of `Float32`/`Float64`/`ComplexF32`/`ComplexF64`).

With the default `method = :direct`, `A` is factorized with
[`factor`](@ref)`(A, kind)` and solved directly — to solve repeatedly against the
same matrix, keep the factorization instead: `f = factor(A); solve(f, b)`.
Otherwise `method` selects an iterative Krylov method:

  - `:cg`    — conjugate gradient; `A` must be symmetric positive-definite.
  - `:gmres` — GMRES; for square non-symmetric / indefinite systems. `variant`
    is `:dqgmres` (default), `:gmres`, or `:fgmres`; `nvec` sets the number of
    orthogonalization vectors.
  - `:lsmr`  — LSMR least-squares; for rectangular or singular systems.
    `lambda` applies Tikhonov damping.

`atol`/`rtol` are the absolute/relative convergence tolerances (0 selects the
library default), `maxiter` the iteration cap (0 → 100). `preconditioner` may be
`:none`, `:diagonal`, `:diagscaling`, or an [`AAPreconditioner`](@ref). `b` may
be a vector or a matrix (multiple right-hand sides). `Float32`/`Float64`, and
(macOS 15.5+) `ComplexF32`/`ComplexF64` — for complex, `:cg` requires a Hermitian
positive-definite matrix.
"""
function solve(A::AASparseMatrix{T}, b::StridedVecOrMat{T};
               method::Symbol = :direct, kind = :auto,
               preconditioner::Union{Symbol,AAPreconditioner} = :none,
               atol::Real = 0, rtol::Real = 0, maxiter::Integer = 0,
               nvec::Integer = 0, variant::Symbol = :dqgmres,
               lambda::Real = 0) where {T<:vTypes}
    method === :direct && return solve(factor(A, kind), b)
    m, n = size(A)
    size(b, 1) == m || throw(DimensionMismatch(
        "right-hand side has $(size(b, 1)) rows; A has $m rows"))
    if method === :cg
        meth = _iter_method(Val(:cg), SparseCGOptions(; maxIterations = maxiter, atol, rtol))
    elseif method === :gmres
        variantcode = variant === :dqgmres ? 0 : variant === :gmres ? 1 :
                      variant === :fgmres ? 2 :
                      throw(ArgumentError("unknown GMRES variant :$(variant)"))
        meth = _iter_method(Val(:gmres),
            SparseGMRESOptions(; variant = variantcode, nvec, maxIterations = maxiter, atol, rtol))
    elseif method === :lsmr
        meth = _iter_method(Val(:lsmr),
            SparseLSMROptions(; lambda, nvec, maxIterations = maxiter, atol, rtol))
    else
        throw(ArgumentError("unknown method :$(method); use :direct, :cg, :gmres, or :lsmr"))
    end
    nrhs = b isa AbstractVector ? 1 : size(b, 2)
    B = reshape(b, m, nrhs)
    X = zeros(T, n, nrhs)          # zero initial guess (also the output buffer)
    status = GC.@preserve A begin
        if preconditioner isa AAPreconditioner
            preconditioner isa AAPreconditioner{T} ||
                throw(ArgumentError("preconditioner eltype does not match A"))
            GC.@preserve preconditioner _iter_solve!(meth, A.matrix, B, X, preconditioner._p)
        elseif preconditioner === :none
            _iter_solve!(meth, A.matrix, B, X)
        else
            _iter_solve!(meth, A.matrix, B, X, _precond_symbol(preconditioner))
        end
    end
    _check_iter_status(status)
    return b isa AbstractVector ? vec(X) : X
end

function solve(A::_SymmetricCSC, b::AbstractVecOrMat{<:Number}; kw...)
    M = AASparseMatrix(A)
    T = eltype(M)
    return solve(M, b isa StridedVecOrMat{T} ? b : Array{T}(b); kw...)
end

function solve(A::SparseMatrixCSC{Tv,Ti}, b::AbstractVecOrMat{<:Number}; kw...) where {Tv<:Number, Ti<:Integer}
    T = _aa_eltype(promote_type(Tv, eltype(b)))
    S = Tv === T ? A : SparseMatrixCSC{T,Ti}(A)
    # the storage of the factorization for a direct solve; for an iterative one, as for `:auto`
    kind = get(kw, :method, :direct) === :direct ? _factor_kind(get(kw, :kind, :auto)) :
                                                   SparseFactorizationTBD
    AA = _detect_structure(S, kind)
    return solve(AA, b isa StridedVecOrMat{T} ? b : Array{T}(b); kw...)
end

# ============================================================
# Preallocated / thread-safe factorization solve workspace
# ============================================================
# The direct-solve C++ entry points have overloads taking a caller-owned
# `void* workspace`, letting repeated/concurrent solves avoid the per-call
# internal allocation. Size the buffer with `solve_workspace_size`.

const _SOLVE_WS_SYMS = Dict(
    # T => (outOfPlace(B,X,ws), inPlace(XB,ws))
    Cfloat  => (:_Z11SparseSolve31SparseOpaqueFactorization_Float17DenseMatrix_FloatS0_Pv,
                :_Z11SparseSolve31SparseOpaqueFactorization_Float17DenseMatrix_FloatPv),
    Cdouble => (:_Z11SparseSolve32SparseOpaqueFactorization_Double18DenseMatrix_DoubleS0_Pv,
                :_Z11SparseSolve32SparseOpaqueFactorization_Double18DenseMatrix_DoublePv),
    # complex variants (macOS 15.5+)
    ComplexF32 => (:_Z11SparseSolve39SparseOpaqueFactorization_Complex_Float25DenseMatrix_Complex_FloatS0_Pv,
                   :_Z11SparseSolve39SparseOpaqueFactorization_Complex_Float25DenseMatrix_Complex_FloatPv),
    ComplexF64 => (:_Z11SparseSolve40SparseOpaqueFactorization_Complex_Double26DenseMatrix_Complex_DoubleS0_Pv,
                   :_Z11SparseSolve40SparseOpaqueFactorization_Complex_Double26DenseMatrix_Complex_DoublePv),
)
for (T, (outsym, insym)) in _SOLVE_WS_SYMS
    @eval _solve_ws!(f::SparseOpaqueFactorization{$T}, B::StridedVecOrMat{$T},
            X::StridedVecOrMat{$T}, ws::Vector{UInt8}) =
        GC.@preserve ws (@ccall LIBSPARSE.$outsym(f::SparseOpaqueFactorization{$T},
            B::DenseMatrix{$T}, X::DenseMatrix{$T}, pointer(ws)::Ptr{Cvoid})::Cvoid)
    @eval _solve_ws!(f::SparseOpaqueFactorization{$T}, XB::StridedVecOrMat{$T},
            ws::Vector{UInt8}) =
        GC.@preserve ws (@ccall LIBSPARSE.$insym(f::SparseOpaqueFactorization{$T},
            XB::DenseMatrix{$T}, pointer(ws)::Ptr{Cvoid})::Cvoid)
end

"""
    solve_workspace_size(f::AAFactorization, nrhs = 1) -> Int

Number of bytes of scratch a workspace buffer must hold for a
[`solve!`](@ref)-with-workspace call on `f` with `nrhs` right-hand sides. The
factorization must already be computed (call [`factor!`](@ref) first). Use to
size the `workspace` argument of the preallocated-workspace `solve!`.
"""
function solve_workspace_size(f::AAFactorization{T}, nrhs::Integer = 1) where {T}
    fac = f._factorization
    fac.status == SparseStatusOk || throw(ArgumentError(
        "solve_workspace_size requires a computed factorization; call factor! first"))
    # Solve.h asks for twice the per-right-hand-side workspace on most complex
    # overloads; use it for all of them, since a larger buffer is always safe.
    perrhs = (T <: Complex ? 2 : 1) * Int(fac.solveWorkspaceRequiredPerRHS)
    return Int(fac.solveWorkspaceRequiredStatic) + Int(nrhs) * perrhs
end

"""
    solve!(f::AAFactorization, b, x, workspace::Vector{UInt8})

Solve `A x = b` writing the result into `x`, using the caller-supplied
`workspace` scratch buffer instead of allocating internally — for repeated or
concurrent solves that reuse a factorization without per-call allocation. Size
`workspace` with [`solve_workspace_size`](@ref)`(f, size(b, 2))`. The factorization
must be computed already (with [`factor!`](@ref) or [`factor`](@ref)): unlike the other
solves, this one does not compute it, so concurrent solves only read `f`. Each
concurrent thread must use its **own** workspace and its own `x`; the solves of a QR
factorization are serialized, since libSparse gives wrong results for concurrent ones.
Returns `x`.

    solve!(f::AAFactorization, xb, workspace::Vector{UInt8})

In-place variant: `xb` holds the right-hand side on input and the solution on
output (square systems only).
"""
function solve!(aa_fact::AAFactorization{T}, b::StridedVecOrMat{T},
                x::StridedVecOrMat{T}, workspace::Vector{UInt8}) where {T<:vTypes}
    _check_factored(aa_fact)
    _check_solve_dims(aa_fact, b, x)
    nrhs = b isa AbstractVector ? 1 : size(b, 2)
    _check_workspace(aa_fact, workspace, nrhs)
    # (a vector goes to libSparse as a one-column matrix)
    fact = aa_fact._factorization
    if _by_column(aa_fact, fact, b)
        for j in 1:nrhs
            bj, xj = view(b, :, j:j), view(x, :, j:j)
            _solving(_solve_ws!, aa_fact, fact, bj, xj, workspace)
        end
    else
        _solving(_solve_ws!, aa_fact, fact, b, x, workspace)
    end
    return x
end

function solve!(aa_fact::AAFactorization{T}, xb::StridedVecOrMat{T},
                workspace::Vector{UInt8}) where {T<:vTypes}
    _check_factored(aa_fact)
    m, n = size(aa_fact.matrixObj)
    m == n || throw(ArgumentError("an in-place workspace solve requires a square system"))
    _check_solve_dims(aa_fact, xb)
    nrhs = xb isa AbstractVector ? 1 : size(xb, 2)
    _check_workspace(aa_fact, workspace, nrhs)
    fact = aa_fact._factorization
    if _by_column(aa_fact, fact, xb)
        for j in 1:nrhs
            _solving(_solve_ws!, aa_fact, fact, view(xb, :, j:j), workspace)
        end
    else
        _solving(_solve_ws!, aa_fact, fact, xb, workspace)
    end
    return xb
end

# A workspace solve does not compute the factorization, so that concurrent solves only
# read `f`: it must be computed already.
function _check_factored(f::AAFactorization)
    f._factorization.status == SparseYetToBeFactored && throw(ArgumentError(
        "a workspace solve requires a computed factorization; call factor! first"))
    _throw_failure(f._factorization, "solve")
end

function _check_workspace(f::AAFactorization, workspace::Vector{UInt8}, nrhs::Integer)
    need = solve_workspace_size(f, nrhs)
    length(workspace) >= need || throw(ArgumentError(
        "workspace too small: need $need bytes, got $(length(workspace)); " *
        "size it with solve_workspace_size(f, nrhs)"))
end

# ============================================================
# Subfactor extraction & application (Q, R, L, D, P, ...)
# ============================================================

const SparseSubfactor_t = LibAccelerate.SparseSubfactor_t
const SparseSubfactorInvalid = SparseSubfactor_t(LibAccelerate.SparseSubfactorInvalid)
const SparseSubfactorP    = SparseSubfactor_t(LibAccelerate.SparseSubfactorP)
const SparseSubfactorS    = SparseSubfactor_t(LibAccelerate.SparseSubfactorS)
const SparseSubfactorL    = SparseSubfactor_t(LibAccelerate.SparseSubfactorL)
const SparseSubfactorD    = SparseSubfactor_t(LibAccelerate.SparseSubfactorD)
const SparseSubfactorPLPS = SparseSubfactor_t(LibAccelerate.SparseSubfactorPLPS)
const SparseSubfactorQ    = SparseSubfactor_t(LibAccelerate.SparseSubfactorQ)
const SparseSubfactorR    = SparseSubfactor_t(LibAccelerate.SparseSubfactorR)
const SparseSubfactorRP   = SparseSubfactor_t(LibAccelerate.SparseSubfactorRP)

# 128-byte layout: attributes@0, contents@4, factor@8, wsStatic@112, wsPerRHS@120
# (verified against the raw layer). Layout is identical for real and complex T
# (the embedded SparseOpaqueFactorization{T} has a phantom T, no T-typed field).
struct SparseOpaqueSubfactor{T<:vTypes}
    attributes::att_type
    contents::SparseSubfactor_t
    factor::SparseOpaqueFactorization{T}
    workspaceRequiredStatic::Csize_t
    workspaceRequiredPerRHS::Csize_t
end

"""Handle to a sub-factor (`Q`, `R`, `L`, `D`, `P`, …) of an
[`AAFactorization`](@ref), created with [`subfactor`](@ref). Holds its own
reference to the numeric factors it was created from, released by a finalizer, so it
stays valid after its parent is refactorized. Apply it with `*` (multiply) or `\\`
(solve)."""
mutable struct AASubfactor{T<:vTypes}   # mutable for the finalizer that releases its reference
    const _sub::SparseOpaqueSubfactor{T}
    const _parent::AAFactorization{T}
end

# Hand-bound rather than via `LibAccelerate`: the factorization is passed BY VALUE,
# and the generated struct is an alignment-1 byte blob (see the top of this file).
const _SUBF_WS_SYMS = Dict(
    Cfloat     => :_SparseGetWorkspaceRequired_Float,
    Cdouble    => :_SparseGetWorkspaceRequired_Double,
    ComplexF32 => :_SparseGetWorkspaceRequired_Complex_Float,
    ComplexF64 => :_SparseGetWorkspaceRequired_Complex_Double,
)
for (T, sym) in _SUBF_WS_SYMS
    @eval function _subfactor_ws(contents::SparseSubfactor_t, f::SparseOpaqueFactorization{$T})
        ws = Ref{Csize_t}(0); wp = Ref{Csize_t}(0)
        @ccall LIBSPARSE.$sym(contents::SparseSubfactor_t, f::SparseOpaqueFactorization{$T},
            ws::Ptr{Csize_t}, wp::Ptr{Csize_t})::Cvoid
        return (ws[], wp[])
    end
end

# Sub-factor view attributes, mirroring libSparse's SparseCreateSubfactor:
# L is lower-triangular, R/RP upper-triangular, everything else ordinary.
function _subfactor_attributes(c::SparseSubfactor_t)
    c == SparseSubfactorL && return ATT_TRI_LOWER
    (c == SparseSubfactorR || c == SparseSubfactorRP) && return ATT_TRI_UPPER
    return ATT_ORDINARY
end

"""
    subfactor(f::AAFactorization, which) -> AASubfactor

Extract an individual factor of the factorization `f` for direct application.
`which` is one of the `SparseSubfactor*` constants:
`SparseSubfactorQ`/`SparseSubfactorR` (from QR),
`SparseSubfactorL`/`SparseSubfactorD`/`SparseSubfactorP` (from Cholesky/LDLᵀ).
`f` is factored if necessary. Apply the result with `sub * x` (multiply by the
factor) or `sub \\ b` (solve against it). `Float32`/`Float64`, and (macOS 15.5+)
`ComplexF32`/`ComplexF64`.
"""
function subfactor(f::AAFactorization{T}, which::SparseSubfactor_t) where {T<:vTypes}
    factor!(f)
    fac = f._factorization
    fac.status == SparseStatusOk ||
        throw(ArgumentError("subfactor requires a successful factorization; call factor! " *
                            "first, or refactor! after a failed one"))
    ws, wp = GC.@preserve f _subfactor_ws(which, fac)
    # the subfactor holds its own reference: refactor! may release f's current factors
    sub = SparseOpaqueSubfactor{T}(_subfactor_attributes(which), which, _retain(fac), ws, wp)
    return finalizer(s -> _release(s._sub.factor), AASubfactor{T}(sub, f))
end

# The subfactor multiply/solve C++ entry points allocate their own scratch
# (sized from the workspace fields we filled in), so we call them directly.
const _SUBF_APPLY_SYMS = Dict(
    Cfloat  => (:_Z14SparseMultiply27SparseOpaqueSubfactor_Float17DenseMatrix_FloatS0_,
                :_Z11SparseSolve27SparseOpaqueSubfactor_Float17DenseMatrix_FloatS0_),
    Cdouble => (:_Z14SparseMultiply28SparseOpaqueSubfactor_Double18DenseMatrix_DoubleS0_,
                :_Z11SparseSolve28SparseOpaqueSubfactor_Double18DenseMatrix_DoubleS0_),
    # complex variants (macOS 15.5+)
    ComplexF32 => (:_Z14SparseMultiply35SparseOpaqueSubfactor_Complex_Float25DenseMatrix_Complex_FloatS0_,
                   :_Z11SparseSolve35SparseOpaqueSubfactor_Complex_Float25DenseMatrix_Complex_FloatS0_),
    ComplexF64 => (:_Z14SparseMultiply36SparseOpaqueSubfactor_Complex_Double26DenseMatrix_Complex_DoubleS0_,
                   :_Z11SparseSolve36SparseOpaqueSubfactor_Complex_Double26DenseMatrix_Complex_DoubleS0_),
)
for (T, (mulsym, solvesym)) in _SUBF_APPLY_SYMS
    @eval _subfactor_mul!(s::SparseOpaqueSubfactor{$T}, X::StridedMatrix{$T}, Y::StridedMatrix{$T}) =
        @ccall LIBSPARSE.$mulsym(s::SparseOpaqueSubfactor{$T},
            X::DenseMatrix{$T}, Y::DenseMatrix{$T})::Cvoid
    @eval _subfactor_solve!(s::SparseOpaqueSubfactor{$T}, B::StridedMatrix{$T}, X::StridedMatrix{$T}) =
        @ccall LIBSPARSE.$solvesym(s::SparseOpaqueSubfactor{$T},
            B::DenseMatrix{$T}, X::DenseMatrix{$T})::Cvoid
end

# Dimensions of the operand a sub-factor acts on, mirroring libSparse's
# `_SparseSubFactorGetDimn`: the parent is stored with rows ≥ cols; every
# sub-factor is n×n EXCEPT the Q of a QR (m×n); a transpose bit swaps them. As a
# map it takes an n-vector to an m-vector (`m×n` acting on the right).
function _subfactor_dimn(s::SparseOpaqueSubfactor)
    symb = s.factor.symbolicFactorization
    bs = max(Int(symb.blockSize), 1)
    m = Int(symb.rowCount) * bs
    n = Int(symb.columnCount) * bs
    m < n && ((m, n) = (n, m))    # parent always factored with m ≥ n
    isQ = symb.type == SparseFactorizationQR && s.contents == SparseSubfactorQ
    isQ || (m = n)                # all sub-factors are n×n except Q of QR
    (s.attributes & ATT_TRANSPOSE) != 0 && ((m, n) = (n, m))
    return (m, n)
end

"""
    sub * x

Multiply the vector/matrix `x` by the extracted sub-factor `sub` (e.g. form
`Q*x`). If `sub` acts as an `m×n` operator, `x` must have `n` rows and the
result has `m` rows.
"""
function Base.:(*)(sub::AASubfactor{T}, x::StridedVecOrMat{T}) where {T<:vTypes}
    m, n = _subfactor_dimn(sub._sub)
    size(x, 1) == n || throw(DimensionMismatch(
        "sub-factor multiply expects $(n) rows; got $(size(x, 1))"))
    nrhs = x isa AbstractVector ? 1 : size(x, 2)
    X = reshape(x, n, nrhs)
    Y = zeros(T, m, nrhs)
    _applying(_subfactor_mul!, sub, X, Y)
    return x isa AbstractVector ? vec(Y) : Y
end

"""
    sub \\ b

Solve a system against the extracted sub-factor `sub` (e.g. triangular solve
`R \\ b`, or apply `Qᵀ` via `Q \\ b`). If `sub` acts as an `m×n` operator, `b`
must have `m` rows and the result has `n` rows.
"""
function Base.:(\)(sub::AASubfactor{T}, b::StridedVecOrMat{T}) where {T<:vTypes}
    m, n = _subfactor_dimn(sub._sub)
    size(b, 1) == m || throw(DimensionMismatch(
        "sub-factor solve expects $(m) rows; got $(size(b, 1))"))
    nrhs = b isa AbstractVector ? 1 : size(b, 2)
    B = reshape(b, m, nrhs)
    X = zeros(T, n, nrhs)
    _applying(_subfactor_solve!, sub, B, X)
    return b isa AbstractVector ? vec(X) : X
end

# As `_solving`, for a subfactor: those of a QR factorization share its numeric factors,
# and give wrong results when they are applied concurrently, so they take the lock of the
# factorization they were created from.
function _applying(apply::F, sub::AASubfactor, args::Vararg{Any,N}) where {F,N}
    GC.@preserve sub begin
        if sub._sub.factor.symbolicFactorization.type == SparseFactorizationQR
            lock(sub._parent._solve_lock) do
                apply(sub._sub, args...)
            end
        else
            apply(sub._sub, args...)
        end
    end
    return nothing
end

# ============================================================
# Partial / low-rank LU refactorization update
# ============================================================
# Distinct from the full numeric `refactor!`: recompute only the L/U values that
# a from-scratch LU would change, given a small set of modified (row, col)
# entries. Requires a *pivotless* LU factorization (LUUnpivoted/LUSPP/LUTPP).

# Hand-bound rather than via `LibAccelerate`: `newMatrix` is passed BY VALUE, and
# the generated struct is an alignment-1 byte blob (see the top of this file).
const _UPDATE_LU_SYMS = Dict(
    Cfloat     => :_SparseUpdatePartialRefactorLU_Float,
    Cdouble    => :_SparseUpdatePartialRefactorLU_Double,
    ComplexF32 => :_SparseUpdatePartialRefactorLU_Complex_Float,
    ComplexF64 => :_SparseUpdatePartialRefactorLU_Complex_Double,
)
for (T, sym) in _UPDATE_LU_SYMS
    @eval function _update_partial_lu!(fref::Base.RefValue{SparseOpaqueFactorization{$T}},
            updatedIndices::Vector{Cint}, newMatrix::SparseMatrix{$T})
        updateCount = Cint(length(updatedIndices) ÷ 2)
        GC.@preserve updatedIndices begin
            @ccall LIBSPARSE.$sym(
                Base.unsafe_convert(Ptr{SparseOpaqueFactorization{$T}}, fref)::Ptr{SparseOpaqueFactorization{$T}},
                updateCount::Cint, pointer(updatedIndices)::Ptr{Cint},
                newMatrix::SparseMatrix{$T})::Cvoid
        end
        return fref[]
    end
end

"""
    update_partial_lu!(f::AAFactorization, updated, A_new; check = true)

Apply a partial LU refactorization to `f` in place: recompute only the factor
values that a from-scratch LU of `A_new` would change, given that just the
entries listed in `updated` differ from the originally-factored matrix. `updated`
is a vector of 1-based `(row, col)` tuples of the modified positions; `A_new` is
a full copy of the matrix with those entries at their new values and the **same
sparsity pattern** as the original.

`f` must hold an unpivoted LU factorization, or one with static or threshold partial
pivoting (`SparseFactorizationLUUnpivoted`, `SparseFactorizationLUSPP`, or
`SparseFactorizationLUTPP`), not the default `SparseFactorizationLU` — build it with
`factor!(f, SparseFactorizationLUUnpivoted)`. `A_new` must be stored as the factored
matrix, with the same sparsity pattern, and every position in `updated` must be a
stored entry; otherwise an `ArgumentError` is thrown. Requires macOS 15.5+.
`Float32`/`Float64`/`ComplexF32`/`ComplexF64`. Returns `f`.

The update overwrites the numeric factors in place, so `f` holds its result even if
it fails: like [`refactor!`](@ref), it then throws, unless `check = false`, and
`issuccess` tells the outcome.

Distinct from [`refactor!`](@ref), which recomputes the entire numeric
factorization.
"""
function update_partial_lu!(f::AAFactorization{T},
        updated::AbstractVector{<:Tuple{Integer,Integer}},
        A_new::AASparseMatrix{T}; check::Bool = true) where {T<:vTypes}
    fac = f._factorization
    fac.status == SparseStatusOk || throw(ArgumentError(
        "update_partial_lu! requires a successful factorization; call factor! first, or " *
        "refactor! after a failed one"))
    t = fac.symbolicFactorization.type
    t in (SparseFactorizationLUUnpivoted, SparseFactorizationLUSPP, SparseFactorizationLUTPP) ||
        throw(ArgumentError("update_partial_lu! requires an LUUnpivoted, LUSPP or " *
            "LUTPP factorization; f holds $t"))
    old = f.matrixObj
    size(old) == size(A_new) || throw(DimensionMismatch(
        "update matrix size $(size(A_new)) ≠ factored size $(size(old))"))
    # libSparse checks neither: a different pattern gives wrong solutions, and a position
    # out of range reads out of bounds
    (_storage(A_new) == _storage(old) && A_new._colptr == old._colptr &&
     A_new._rowval == old._rowval) || throw(ArgumentError(
        "update_partial_lu! requires A_new to have the sparsity pattern and the storage " *
        "of the factored matrix"))
    for (i, j) in updated
        checkbounds(Bool, A_new, i, j) && _is_stored(A_new, i, j) || throw(ArgumentError(
            "updated position ($i, $j) is not a stored entry of the matrix"))
    end
    # Flatten to the 0-based (row, col) pair list libSparse expects.
    idx = Vector{Cint}(undef, 2 * length(updated))
    @inbounds for (k, (i, j)) in enumerate(updated)
        idx[2k-1] = Cint(i - 1)
        idx[2k]   = Cint(j - 1)
    end
    fref = Ref(fac)
    GC.@preserve A_new begin
        _update_partial_lu!(fref, idx, A_new.matrix)
    end
    newfac = fref[]
    message = _take_reported_error()
    # the numeric factors were updated in place, so f holds the result even if it failed
    f._factorization = newfac
    f._held = true
    f.matrixObj = A_new
    # an argument error throws even with check = false
    (check || !_numerical_failure(newfac)) && _throw_failure(newfac, "update_partial_lu", message)
    return f
end

# whether (i, j) of `M` is a stored entry (`M` is not stored as one triangle)
function _is_stored(M::AASparseMatrix, i::Integer, j::Integer)
    row, col = _view(M) === :none ? (i, j) : (j, i)
    return any(k -> M._rowval[k + 1] == row - 1, M._colptr[col]:(M._colptr[col + 1] - 1))
end

# ============================================================
# Factorization introspection (read options back)
# ============================================================

# The generated option structs carry the enum fields as raw integers; convert
# back to the enum-typed mirrors this file exposes.
_from_raw(o::LibAccelerate.SparseNumericFactorOptions) = SparseNumericFactorOptions(
    SparseControl_t(o.control), SparseScaling_t(o.scalingMethod), o.scaling,
    o.pivotTolerance, o.zeroTolerance)
_from_raw(o::LibAccelerate.SparseSymbolicFactorOptions) = SparseSymbolicFactorOptions(
    SparseControl_t(o.control), SparseOrder_t(o.orderMethod), Ptr{Cvoid}(o.order),
    Ptr{Cvoid}(o.ignoreRowsAndColumns), o.malloc, o.free, o.reportError)

for (T, suff) in _RAW_SUFFIX
    sym = Symbol(:_SparseGetOptionsFromNumericFactor_, suff)
    RawFactor = Symbol(:SparseOpaqueFactorization_, suff)
    @eval function _numeric_options(f::SparseOpaqueFactorization{$T})
        fref = Ref(f)
        GC.@preserve fref begin
            return _from_raw(LibAccelerate.$sym(_rawptr(LibAccelerate.$RawFactor, fref)))
        end
    end
end

"""
    numeric_options(f::AAFactorization) -> SparseNumericFactorOptions

The numeric-factorization options (scaling method and vector, pivot and zero
tolerances) of the factors that `f` holds, as given to [`factor`](@ref) or
[`refactor!`](@ref). `f` must be factored successfully.
`Float32`/`Float64`/`ComplexF32`/`ComplexF64`.
"""
function numeric_options(f::AAFactorization{T}) where {T<:vTypes}
    f._factorization.status == SparseStatusOk || throw(ArgumentError(
        "numeric_options requires a successful factorization; call factor! first, or " *
        "refactor! after a failed one"))
    # libSparse's own record is not updated by an in-place refactorization
    return f._numeric_options
end

"""
    symbolic_options(f::AAFactorization) -> SparseSymbolicFactorOptions

Read back the symbolic-factorization options (ordering method, etc.) recorded
for the completed factorization `f`.
"""
function symbolic_options(f::AAFactorization{T}) where {T<:vTypes}
    f._factorization.status == SparseStatusOk || throw(ArgumentError(
        "symbolic_options requires a successful factorization; call factor! first, or " *
        "refactor! after a failed one"))
    symb = Ref(f._factorization.symbolicFactorization)
    GC.@preserve symb begin
        return _from_raw(LibAccelerate._SparseGetOptionsFromSymbolicFactor(
            _rawptr(LibAccelerate.SparseOpaqueSymbolicFactorization, symb)))
    end
end

# ============================================================
# One-call factorization, for `AASparseMatrix` and `SparseMatrixCSC`
# ============================================================
# `AppleAccelerate.cholesky` *is* `LinearAlgebra.cholesky` (likewise lu/qr/ldlt/
# factorize), so a `SparseMatrixCSC` method on those names would be type piracy and
# would hijack SuiteSparse for every package in the session. `factor` is this
# package's own function, so it can take a `SparseMatrixCSC` directly.

const _FACTOR_KINDS = Dict{Symbol,SparseFactorization_t}(
    :auto     => SparseFactorizationTBD,
    :cholesky => SparseFactorizationCholesky,
    :ldlt     => SparseFactorizationLDLT,
    :lu       => SparseFactorizationLU,
    :qr       => SparseFactorizationQR,
)
_factor_kind(k::SparseFactorization_t) = k
_factor_kind(k::Symbol) = get(_FACTOR_KINDS, k) do
    throw(ArgumentError("unknown factorization :$k; use one of " *
        join((":" * String(s) for s in sort!(collect(keys(_FACTOR_KINDS)))), ", ") *
        ", or a SparseFactorization_t"))
end

"""
    factor(A, kind = :auto; options...) -> AAFactorization

Factorize the sparse matrix `A` with Apple's Sparse solvers and return the
completed [`AAFactorization`](@ref), ready for [`solve`](@ref), `\\`, `ldiv!`,
[`subfactor`](@ref), …

`A` is an [`AASparseMatrix`](@ref) or a plain `SparseMatrixCSC` — any index type,
and any numeric element type (values other than `Float32`/`Float64`/`ComplexF32`/
`ComplexF64` are converted to `Float64`/`ComplexF64`). Like `factorize`, `factor`
tests a `SparseMatrixCSC` for symmetry: for Cholesky, LDLᵀ and `:auto`, it stores a
Hermitian (or real symmetric) matrix as its lower triangle, as
`AASparseMatrix(Hermitian(S, :L))` does. An `AASparseMatrix` is factored as it is
stored, and so is a `Symmetric` or `Hermitian` wrapper of a `SparseMatrixCSC`: as one
triangle, without testing the values (see [`AASparseMatrix`](@ref)).

`kind` is `:auto` (Cholesky if Hermitian, LDLᵀ for a complex symmetric matrix stored
as one triangle, else LU if square on macOS 15.5+, else QR), `:cholesky`, `:ldlt`, `:lu` (macOS 15.5+), `:qr`, or any
`SparseFactorization_t` constant (e.g. `SparseFactorizationLDLTSBK`).

This is the `SparseMatrixCSC` entry point on purpose: `lu`/`cholesky`/`qr`/`ldlt`
are `LinearAlgebra`'s functions, and AppleAccelerate only adds methods to them for
its own `AASparseMatrix`, never for `SparseMatrixCSC` (that would override
SuiteSparse session-wide).

The keyword `options` (`order`, `perm`, `scaling`, `pivot_tolerance`, `zero_tolerance`,
and `check`) are those of [`factor!`](@ref).
"""
function factor(A::AASparseMatrix, kind::Union{Symbol,SparseFactorization_t} = :auto; options...)
    f = AAFactorization(A)
    factor!(f, _factor_kind(kind); options...)
    return f
end
function factor(A::SparseMatrixCSC, kind::Union{Symbol,SparseFactorization_t} = :auto; options...)
    T = _aa_eltype(eltype(A))
    S = eltype(A) === T ? A : SparseMatrixCSC{T}(A)
    return factor(_detect_structure(S, _factor_kind(kind)), kind; options...)
end
factor(A::_SymmetricCSC, kind::Union{Symbol,SparseFactorization_t} = :auto; options...) =
    factor(AASparseMatrix(A), kind; options...)

# ============================================================
# In-place multiply (`mul!`) on AASparseMatrix
# ============================================================

function _check_mul_dims(Y, A::AASparseMatrix, X)
    (size(X, 1) == size(A, 2) && size(Y, 1) == size(A, 1) &&
        size(X)[2:end] == size(Y)[2:end]) || throw(DimensionMismatch(
        "Dimension mismatch in mul!: A is $(size(A)), X is $(size(X)), Y is $(size(Y))"))
end

"""
    mul!(Y, A::AASparseMatrix, X) -> Y
    mul!(Y, A::AASparseMatrix, X, α, β) -> Y

In-place sparse × dense product via libSparse: `Y = A*X`, or `Y = α*A*X + β*Y`.
`X`/`Y` are vectors or (for several right-hand sides at once) matrices. No
allocation, so an `AASparseMatrix` can serve as the operator in iterative methods
written against `LinearAlgebra.mul!`. See also [`muladd!`](@ref).
"""
function LinearAlgebra.mul!(Y::StridedVecOrMat{T}, A::AASparseMatrix{T},
                            X::StridedVecOrMat{T}) where {T<:vTypes}
    _check_mul_dims(Y, A, X)
    GC.@preserve A SparseMultiply(A.matrix, X, Y)
    return Y
end

function LinearAlgebra.mul!(Y::StridedVecOrMat{T}, A::AASparseMatrix{T},
                            X::StridedVecOrMat{T}, α::Number, β::Number) where {T<:vTypes}
    _check_mul_dims(Y, A, X)
    if iszero(β)
        GC.@preserve A SparseMultiply(T(α), A.matrix, X, Y)
    else
        isone(β) || rmul!(Y, T(β))
        GC.@preserve A SparseMultiplyAdd(T(α), A.matrix, X, Y)
    end
    return Y
end

# ============================================================
# Inertia of an LDLᵀ factorization
# ============================================================
# libSparse exposes no determinant/log-determinant query, and no way to read a
# factor's diagonal short of applying the sub-factor to every unit vector, so
# `det`/`logdet` are not provided. The pivot-sign counts are exposed, though.

const _INERTIA_SYMS = Dict(
    Cfloat     => :_Z16SparseGetInertia31SparseOpaqueFactorization_FloatPiS0_S0_,
    Cdouble    => :_Z16SparseGetInertia32SparseOpaqueFactorization_DoublePiS0_S0_,
    ComplexF32 => :_Z16SparseGetInertia39SparseOpaqueFactorization_Complex_FloatPiS0_S0_,
    ComplexF64 => :_Z16SparseGetInertia40SparseOpaqueFactorization_Complex_DoublePiS0_S0_,
)
for (T, sym) in _INERTIA_SYMS
    @eval function _inertia(f::SparseOpaqueFactorization{$T})
        npos = Ref{Cint}(0); nzero = Ref{Cint}(0); nneg = Ref{Cint}(0)
        rc = @ccall LIBSPARSE.$sym(f::SparseOpaqueFactorization{$T},
            npos::Ptr{Cint}, nzero::Ptr{Cint}, nneg::Ptr{Cint})::Cint
        return rc, (positive = Int(npos[]), zero = Int(nzero[]), negative = Int(nneg[]))
    end
end

"""
    inertia(f::AAFactorization) -> (positive = p, zero = z, negative = n)

Number of positive, zero and negative pivots of a completed **LDLᵀ** or Cholesky
factorization — by Sylvester's law of inertia, the counts of positive, zero and
negative eigenvalues of the symmetric/Hermitian matrix. Useful for checking
definiteness or counting eigenvalues below a shift
(`inertia(factor(A - σ*I, :ldlt)).negative`).

libSparse only reports inertia for the threshold-partial-pivoting variant,
`SparseFactorizationLDLTTPP`. That is what the default `:ldlt` /
`SparseFactorizationLDLT` resolves to; the `Unpivoted` and `SBK` variants throw an
`ArgumentError`. A successful Cholesky factorization has the inertia of a positive
definite matrix, `(positive = n, zero = 0, negative = 0)`. [`has_inertia`](@ref) tells
whether `inertia` applies.

As Apple notes, pivots that are very close to zero make the computed inertia
sensitive to the pivoting and zero tolerances.
"""
function inertia(f::AAFactorization{T}) where {T<:vTypes}
    fac = f._factorization
    fac.status == SparseStatusOk || throw(ArgumentError(
        "inertia requires a successful factorization; call factor! first, or " *
        "refactor! after a failed one"))
    t = fac.symbolicFactorization.type
    t == SparseFactorizationCholesky && return (positive = size(f.matrixObj, 1), zero = 0, negative = 0)
    # libSparse rejects every other kind through its reportError callback; check
    # the *resolved* type up front (default LDLT resolves to LDLTTPP).
    t == SparseFactorizationLDLTTPP || throw(ArgumentError(
        "inertia requires a SparseFactorizationLDLTTPP factorization (the default " *
        "`:ldlt`); f holds $t"))
    # libSparse returns (0, 0, 0) for a complex symmetric matrix, which has no inertia
    T <: Complex && !ishermitian(f.matrixObj) && throw(ArgumentError(
        "inertia requires a Hermitian matrix; f holds a complex symmetric one"))
    rc, result = GC.@preserve f _inertia(fac)
    rc == 0 || error("SparseGetInertia failed with status $rc")
    return result
end

# ============================================================
# deepcopy
# ============================================================
# These types hold raw pointers: into the arrays of the matrix, and to the factors and
# preconditioners that libSparse allocates, released by finalizers. The default deepcopy
# would copy the pointers as they are, so that the copy reads the original's memory,
# which is freed with the original.

# a matrix is copied onto its own arrays
function Base.deepcopy_internal(A::AASparseMatrix{T}, dict::IdDict) where T<:vTypes
    haskey(dict, A) && return dict[A]::AASparseMatrix{T}
    st = A.matrix.structure
    B = AASparseMatrix(Int(st.rowCount), Int(st.columnCount),
                       Base.deepcopy_internal(A._colptr, dict),
                       Base.deepcopy_internal(A._rowval, dict),
                       Base.deepcopy_internal(A._nzval, dict), st.attributes)
    dict[A] = B
    return B
end

# what libSparse computed cannot be copied
_no_copy_error(what, instead) = ArgumentError("a $what holds memory that libSparse allocated " *
    "and cannot copy; $instead")
Base.deepcopy_internal(::AAFactorization, ::IdDict) = throw(_no_copy_error("factorization",
    "build a new one with factor(A), or refactor! an existing one with new values"))
Base.deepcopy_internal(::AASubfactor, ::IdDict) = throw(_no_copy_error("subfactor",
    "take one of a new factorization with subfactor"))
Base.deepcopy_internal(::AAPreconditioner, ::IdDict) = throw(_no_copy_error("preconditioner",
    "build a new one with AAPreconditioner"))
