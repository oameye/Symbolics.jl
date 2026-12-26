# Wirtinger (CR-calculus) differentiation for non-holomorphic complex expressions.
# Standard `Differential` / `derivative` / `jacobian` remain strictly holomorphic by default.

function _unwrap_wirtinger_var(var)::SymbolicT
    v = unwrap(var)
    if !(v isa SymbolicT) || SymbolicUtils.isconst(v)
        throw(ArgumentError(lazy"Cannot take Wirtinger derivative with respect to constant or non-symbolic value: $var"))
    end
    return v
end

function _wirtinger_div(num::SymbolicT, den::SymbolicT, num_d::SymbolicT, den_d::SymbolicT)::SymbolicT
    zn = _iszero(num_d)
    zd = _iszero(den_d)
    zn && zd && return COMMON_ZERO
    zd && return num_d / den
    zn && return (-num * den_d) / (den^2)
    return num_d / den - (num * den_d) / (den^2)
end

function _wirtinger_real_term(g_d::SymbolicT, g_dother::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    s = z1 ? conj(g_dother) : (z2 ? g_d : g_d + conj(g_dother))
    return (1 // 2) * s
end

function _wirtinger_imag_term(g_d::SymbolicT, g_dother::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    d = z1 ? -conj(g_dother) : (z2 ? g_d : g_d - conj(g_dother))
    return (-im // 2) * d
end

function _wirtinger_abs2_term(g::SymbolicT, g_d::SymbolicT, g_dother::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    t1 = z1 ? COMMON_ZERO : (_isone(g_d) ? conj(g) : conj(g) * g_d)
    z2 && return t1
    cg = conj(g_dother)
    t2 = _isone(cg) ? g : g * cg
    return z1 ? t2 : t1 + t2
end

function _wirtinger_angle_term(g::SymbolicT, g_d::SymbolicT, g_dother::SymbolicT, denom::SymbolicT)::SymbolicT
    z1 = _iszero(g_dother)
    z2 = _iszero(g_d)
    z1 && z2 && return COMMON_ZERO
    t1 = z1 ? COMMON_ZERO : begin
            cg = conj(g_dother)
            _isone(cg) ? g : g * cg
        end
    t2 = z2 ? COMMON_ZERO : (_isone(g_d) ? conj(g) : conj(g) * g_d)
    diff = z1 ? -t2 : (z2 ? t1 : t1 - t2)
    return (im * diff) / denom
end

function _wirtinger_sign_term(g::SymbolicT, g_d::SymbolicT, g_dother::SymbolicT, ag::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    t1 = z1 ? COMMON_ZERO : g_d / (2 * ag)
    z2 && return t1
    cg = conj(g_dother)
    num2 = _isone(cg) ? g^2 : (g^2) * cg
    t2 = num2 / (2 * ag^3)
    return z1 ? -t2 : t1 - t2
end

function _wirtinger_complex_combine(a_d::SymbolicT, b_d::SymbolicT)::SymbolicT
    za = _iszero(a_d)
    zb = _iszero(b_d)
    za && zb && return COMMON_ZERO
    zb && return a_d
    ib = im * b_d
    return za ? ib : a_d + ib
end

function _wirtinger_ifelse(f, cond::SymbolicT, a::SymbolicT, b::SymbolicT, sh)::SymbolicT
    _iszero(a) && _iszero(b) && return COMMON_ZERO
    isequal(a, b) && return a
    T = promote_type(symtype(a), symtype(b))
    return BSImpl.Term{VartypeT}(f, SArgsT((cond, a, b)); type = T, shape = sh)
end

function _wirtinger_diff(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}};
        throw_no_derivative::Bool = true,
    )::Tuple{SymbolicT, SymbolicT}
    if _is_real_symtype(var)
        return (executediff(Differential(var), expr; throw_no_derivative)::SymbolicT, COMMON_ZERO)
    end
    return _wirtinger_diff_complex(expr, var, cache, throw_no_derivative)
end

function _wirtinger_diff_complex(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}},
        throw_no_derivative::Bool,
    )::Tuple{SymbolicT, SymbolicT}
    isequal(expr, var) && return (COMMON_ONE, COMMON_ZERO)
    iscall(expr) || return (COMMON_ZERO, COMMON_ZERO)
    cached = get(cache, expr, nothing)
    cached === nothing || return cached
    res = _wirtinger_diff_complex_uncached(expr, var, cache, throw_no_derivative)
    cache[expr] = res
    return res
end

function _wirtinger_diff_complex_uncached(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}},
        throw_no_derivative::Bool,
    )::Tuple{SymbolicT, SymbolicT}
    lowered = _lower_adjoint_product(expr)
    lowered === nothing || return _wirtinger_diff_complex(lowered, var, cache, throw_no_derivative)

    @match expr begin
        BSImpl.Term(; f, args) && if f === LinearAlgebra.dot end => begin
            lowered_dot = _diff_raw(
                LinearAlgebra.dot(
                    collect(args[1])::Vector{SymbolicT},
                    collect(args[2])::Vector{SymbolicT},
                )
            )
            return _wirtinger_diff_complex(lowered_dot, var, cache, throw_no_derivative)
        end
        BSImpl.Term(; f, args) && if f === LinearAlgebra.norm && length(args) == 1 end => begin
            add_buffer = SArgsT()
            arr = args[1]
            for i in SymbolicUtils.stable_eachindex(arr)
                push!(add_buffer, abs2(arr[i]))
            end
            lowered_norm = sqrt(SymbolicUtils.add_worker(VartypeT, add_buffer))
            return _wirtinger_diff_complex(lowered_norm, var, cache, throw_no_derivative)
        end
        BSImpl.ArrayOp(; output_idx) && if isempty(output_idx) end => begin
            return _wirtinger_diff_complex(_diff_raw(SymbolicUtils.scalarize(expr)), var, cache, throw_no_derivative)
        end
        _ => nothing
    end

    occursin_info(var, expr) || return (COMMON_ZERO, COMMON_ZERO)

    return @match expr begin
        BSImpl.AddMul(; coeff, dict, variant) => begin
            if variant == SymbolicUtils.AddMulVariant.ADD
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                for (k, c) in dict
                    kz, kzbar = _wirtinger_diff_complex(k, var, cache, throw_no_derivative)
                    if !_iszero(kz)
                        push!(dz_terms, isone(c) ? kz : c * kz)
                    end
                    if !_iszero(kzbar)
                        push!(dzbar_terms, isone(c) ? kzbar : c * kzbar)
                    end
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            else
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                rest_factors = SArgsT()
                for (k, v) in dict
                    kz, kzbar = _wirtinger_diff_complex(k, var, cache, throw_no_derivative)
                    (_iszero(kz) && _iszero(kzbar)) && continue
                    rest_coeff = coeff * v
                    iszero(rest_coeff) && continue
                    empty!(rest_factors)
                    isone(rest_coeff) || push!(rest_factors, SConst(rest_coeff))
                    for (k2, v2) in dict
                        if isequal(k2, k)
                            vnew = v2 - 1
                            iszero(vnew) || push!(rest_factors, isone(vnew) ? k2 : k2^vnew)
                        else
                            push!(rest_factors, isone(v2) ? k2 : k2^v2)
                        end
                    end
                    rest = isempty(rest_factors) ? COMMON_ONE : SymbolicUtils.mul_worker(VartypeT, rest_factors)
                    if !_iszero(kz)
                        push!(dz_terms, _isone(kz) ? rest : rest * kz)
                    end
                    if !_iszero(kzbar)
                        push!(dzbar_terms, _isone(kzbar) ? rest : rest * kzbar)
                    end
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            end
        end
        BSImpl.Div(; num, den) => begin
            num_z, num_zbar = _wirtinger_diff_complex(num, var, cache, throw_no_derivative)
            den_z, den_zbar = _wirtinger_diff_complex(den, var, cache, throw_no_derivative)
            return (_wirtinger_div(num, den, num_z, den_z), _wirtinger_div(num, den, num_zbar, den_zbar))
        end
        BSImpl.Term(; f, args) => begin
            if f === conj
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                return (conj(g_zbar), conj(g_z))
            elseif f === real
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                _is_real_symtype(g) && return (g_z, g_zbar)
                return (_wirtinger_real_term(g_z, g_zbar), _wirtinger_real_term(g_zbar, g_z))
            elseif f === imag
                g = args[1]
                _is_real_symtype(g) && return (COMMON_ZERO, COMMON_ZERO)
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                return (_wirtinger_imag_term(g_z, g_zbar), _wirtinger_imag_term(g_zbar, g_z))
            elseif f === abs2 && !_is_real_symtype(args[1])
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                return (_wirtinger_abs2_term(g, g_z, g_zbar), _wirtinger_abs2_term(g, g_zbar, g_z))
            elseif f === abs && !_is_real_symtype(args[1])
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                denom = 2 * expr
                num_z = _wirtinger_abs2_term(g, g_z, g_zbar)
                num_zbar = _wirtinger_abs2_term(g, g_zbar, g_z)
                dz = _iszero(num_z) ? COMMON_ZERO : num_z / denom
                dzbar = _iszero(num_zbar) ? COMMON_ZERO : num_zbar / denom
                return (dz, dzbar)
            elseif f === angle
                g = args[1]
                _is_real_symtype(g) && return (COMMON_ZERO, COMMON_ZERO)
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                denom = 2 * abs2(g)
                return (
                    _wirtinger_angle_term(g, g_z, g_zbar, denom),
                    _wirtinger_angle_term(g, g_zbar, g_z, denom),
                )
            elseif f === sign && !_is_real_symtype(args[1])
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                ag = abs(g)
                return (
                    _wirtinger_sign_term(g, g_z, g_zbar, ag),
                    _wirtinger_sign_term(g, g_zbar, g_z, ag),
                )
            elseif f === hypot
                h = expr
                two_h = 2 * h
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                for g in args
                    g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                    (_iszero(g_z) && _iszero(g_zbar)) && continue
                    if _is_real_symtype(g)
                        !_iszero(g_z) && push!(dz_terms, (g * g_z) / h)
                        !_iszero(g_zbar) && push!(dzbar_terms, (g * g_zbar) / h)
                    else
                        num_z = _wirtinger_abs2_term(g, g_z, g_zbar)
                        num_zbar = _wirtinger_abs2_term(g, g_zbar, g_z)
                        !_iszero(num_z) && push!(dz_terms, num_z / two_h)
                        !_iszero(num_zbar) && push!(dzbar_terms, num_zbar / two_h)
                    end
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            elseif f === complex
                if length(args) == 1
                    return _wirtinger_diff_complex(args[1], var, cache, throw_no_derivative)
                end
                a_z, a_zbar = _wirtinger_diff_complex(args[1], var, cache, throw_no_derivative)
                b_z, b_zbar = _wirtinger_diff_complex(args[2], var, cache, throw_no_derivative)
                return (_wirtinger_complex_combine(a_z, b_z), _wirtinger_complex_combine(a_zbar, b_zbar))
            elseif f === ifelse || f === ifelse_eager || f === ifelse_branching
                cond, a, b = args
                a_z, a_zbar = _wirtinger_diff_complex(a, var, cache, throw_no_derivative)
                b_z, b_zbar = _wirtinger_diff_complex(b, var, cache, throw_no_derivative)
                sh = shape(expr)
                return (
                    _wirtinger_ifelse(f, cond, a_z, b_z, sh),
                    _wirtinger_ifelse(f, cond, a_zbar, b_zbar, sh),
                )
            elseif f === (^) && SymbolicUtils.isconst(args[2])
                base = args[1]
                exp_val = unwrap_const(args[2])
                iszero(exp_val) && return (COMMON_ZERO, COMMON_ZERO)
                g_z, g_zbar = _wirtinger_diff_complex(base, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                p = isone(exp_val) ? COMMON_ONE :
                    (isone(exp_val - 1) ? exp_val * base : exp_val * (base^(exp_val - 1)))
                dz = _iszero(g_z) ? COMMON_ZERO : (_isone(g_z) ? p : p * g_z)
                dzbar = _iszero(g_zbar) ? COMMON_ZERO : (_isone(g_zbar) ? p : p * g_zbar)
                return (dz, dzbar)
            elseif f === getindex
                arr = args[1]
                if iscall(arr)
                    arr_op = operation(arr)
                    if arr_op === ifelse || arr_op === ifelse_eager || arr_op === ifelse_branching
                        cond, iftrue, iffalse = arguments(arr)
                        idxs = map(unwrap_const, @view args[2:end])
                        return _wirtinger_diff_complex(
                            arr_op(cond, iftrue[idxs...], iffalse[idxs...]),
                            var, cache, throw_no_derivative,
                        )
                    elseif arr_op === SymbolicUtils.array_literal
                        slice, _ = indexed_literal_slice(arr, @view args[2:end])
                        if !(slice isa AbstractArray)
                            return _wirtinger_diff_complex(_diff_raw(slice), var, cache, throw_no_derivative)
                        end
                    else
                        inner_args = arguments(arr)
                        idx = SymbolicUtils.StableIndex(@views args[2:end])
                        dz_terms = SArgsT()
                        dzbar_terms = SArgsT()
                        for (i, iarg) in enumerate(inner_args)
                            g_z, g_zbar = _wirtinger_diff_complex(iarg, var, cache, throw_no_derivative)
                            (_iszero(g_z) && _iszero(g_zbar)) && continue
                            der = derivative_idx(arr, i)::Union{Nothing, SymbolicT}
                            if der === nothing
                                throw_no_derivative && throw(DerivativeNotDefinedError(arr, i))
                                return (Differential(var)(expr), Differential(conj(var))(expr))
                            end
                            p = der[idx]
                            _iszero(p) && continue
                            !_iszero(g_z) && push!(dz_terms, _isone(g_z) ? p : p * g_z)
                            !_iszero(g_zbar) && push!(dzbar_terms, _isone(g_zbar) ? p : p * g_zbar)
                        end
                        dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                        dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                        return (dz, dzbar)
                    end
                end
                return (COMMON_ZERO, COMMON_ZERO)
            else
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                for (i, iarg) in enumerate(args)
                    g_z, g_zbar = _wirtinger_diff_complex(iarg, var, cache, throw_no_derivative)
                    (_iszero(g_z) && _iszero(g_zbar)) && continue
                    p = derivative_idx(expr, i)::Union{Nothing, SymbolicT}
                    if p === nothing
                        throw_no_derivative && throw(DerivativeNotDefinedError(expr, i))
                        return (Differential(var)(expr), Differential(conj(var))(expr))
                    end
                    _iszero(p) && continue
                    !_iszero(g_z) && push!(dz_terms, _isone(g_z) ? p : p * g_z)
                    !_iszero(g_zbar) && push!(dzbar_terms, _isone(g_zbar) ? p : p * g_zbar)
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            end
        end
        _ => (COMMON_ZERO, COMMON_ZERO)
    end
end

"""
    Symbolics.wirtinger_derivative(expr, var; simplify = false, throw_no_derivative = true)

Compute the Wirtinger (CR-calculus) derivative pair `(∂expr/∂var, ∂expr/∂conj(var))` of `expr`
with respect to `var`.

For a complex variable ``z = x + i y``, the Wirtinger derivatives are defined as

```math
\\frac{\\partial f}{\\partial z} = \\frac{1}{2}\\left(\\frac{\\partial f}{\\partial x} - i \\frac{\\partial f}{\\partial y}\\right), \\qquad
\\frac{\\partial f}{\\partial \\bar{z}} = \\frac{1}{2}\\left(\\frac{\\partial f}{\\partial x} + i \\frac{\\partial f}{\\partial y}\\right),
```

satisfying the total differential identity ``df = (\\partial f/\\partial z)\\,dz + (\\partial f/\\partial \\bar{z})\\,d\\bar{z}``.

When `var` is real-valued (`symtype(var) <: Real`), returns `(∂expr/∂var, 0)`, preserving
the total differential identity across mixed real and complex variable lists.

If `expr` is an array of expressions, returns a pair of arrays of matching shape.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply [`SymbolicUtils.simplify`](@ref) to each derivative.
- `throw_no_derivative::Bool = true`: Whether to throw [`DerivativeNotDefinedError`](@ref)
  when an operation with no registered derivative depends on `var`.

# Examples

```julia
julia> using Symbolics

julia> @variables z::Complex x::Real;

julia> Symbolics.wirtinger_derivative(abs2(z), z)
(conj(z), z)

julia> Symbolics.wirtinger_derivative(x^2, x)
(2x, 0)
```
"""
function wirtinger_derivative(O, var; simplify::Bool = false, throw_no_derivative::Bool = true)
    v = _unwrap_wirtinger_var(var)
    cache = IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
    if O isa AbstractArray
        dzs = similar(O, SymbolicT)
        dzbars = similar(O, SymbolicT)
        for i in eachindex(O, dzs, dzbars)
            dz, dzbar = _wirtinger_diff(_diff_raw(O[i]), v, cache; throw_no_derivative)
            if simplify
                dz = SymbolicUtils.simplify(dz)
                dzbar = SymbolicUtils.simplify(dzbar)
            end
            dzs[i] = dz
            dzbars[i] = dzbar
        end
        return (_wrap_diff_result(dzs), _wrap_diff_result(dzbars))
    else
        dz, dzbar = _wirtinger_diff(_diff_raw(O), v, cache; throw_no_derivative)
        if simplify
            dz = SymbolicUtils.simplify(dz)
            dzbar = SymbolicUtils.simplify(dzbar)
        end
        return (wrap(dz), wrap(dzbar))
    end
end
function wirtinger_derivative(f::Function, var::Union{SymbolicT, Num, CNum}; simplify::Bool = false, throw_no_derivative::Bool = true)
    return wirtinger_derivative(f(var), var; simplify, throw_no_derivative)
end

"""
    Symbolics.wirtinger_gradient(expr, vars; simplify = false, throw_no_derivative = true)

Compute the Wirtinger gradient pair `(∇_z, ∇_zbar)` of scalar expression `expr` with respect
to the vector of variables `vars`, where `∇_z[j] = ∂expr/∂vars[j]` and
`∇_zbar[j] = ∂expr/∂conj(vars[j])`.

For real-valued entries `vars[j]`, `∇_z[j]` is the ordinary partial derivative and
`∇_zbar[j]` is `0`.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply [`SymbolicUtils.simplify`](@ref) to each entry.
- `throw_no_derivative::Bool = true`: Whether to throw [`DerivativeNotDefinedError`](@ref)
  when an operation with no registered derivative depends on a variable in `vars`.

# Examples

```julia
julia> using Symbolics

julia> @variables α::Complex ω::Real g::Complex;

julia> H = ω * abs2(α) + g * conj(α) + conj(g) * α;

julia> gz, gzbar = Symbolics.wirtinger_gradient(H, [α]);
```
"""
function wirtinger_gradient(O, vars::AbstractVector; simplify::Bool = false, throw_no_derivative::Bool = true)
    raw = _diff_raw(O)
    vars_s = SymbolicT[_unwrap_wirtinger_var(v) for v in vec(scalarize(vars))]
    varset = _augment_with_call_args!(SymbolicUtils.search_variables(raw))
    n = length(vars_s)
    dzs = fill(COMMON_ZERO, n)
    dzbars = fill(COMMON_ZERO, n)
    for j in eachindex(vars_s)
        v = vars_s[j]
        (v in varset || (is_scalar_indexed(v) && (arguments(v)[1] in varset))) || continue
        cache = IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
        dz, dzbar = _wirtinger_diff(raw, v, cache; throw_no_derivative)
        if simplify
            dz = SymbolicUtils.simplify(dz)
            dzbar = SymbolicUtils.simplify(dzbar)
        end
        dzs[j] = dz
        dzbars[j] = dzbar
    end
    return (_wrap_diff_result(dzs), _wrap_diff_result(dzbars))
end

"""
    Symbolics.wirtinger_jacobian(ops, vars; simplify = false, throw_no_derivative = true)

Compute the Wirtinger Jacobian pair `(J_z, J_zbar)` of the vector of expressions `ops` with
respect to the vector of variables `vars`, where `J_z[i, j] = ∂ops[i]/∂vars[j]` and
`J_zbar[i, j] = ∂ops[i]/∂conj(vars[j])`.

This satisfies the first-order differential relation
``d\\,\\mathrm{ops} = J_z\\,d\\,\\mathrm{vars} + J_{\\bar{z}}\\,d\\,\\overline{\\mathrm{vars}}``
for complex and mixed real/complex variable vectors.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply [`SymbolicUtils.simplify`](@ref) to each entry.
- `scalarize = Val(true)`: Whether to scalarize `ops` and `vars` (low-level `SymbolicT` method).
- `throw_no_derivative::Bool = true`: Whether to throw [`DerivativeNotDefinedError`](@ref)
  when an operation with no registered derivative depends on a variable in `vars`.
"""
function wirtinger_jacobian(
        ops::AbstractVector, vars::AbstractVector{SymbolicT};
        simplify::Bool = false, scalarize::Union{Val{true}, Val{false}} = Val(true),
        throw_no_derivative::Bool = true,
    )
    if scalarize isa Val{true}
        ops = Symbolics.scalarize(ops)
        vars = Symbolics.scalarize(vars)
    end
    ops isa AbstractVector{SymbolicT} || (ops = map(_diff_raw, ops))
    op_varsets = map(op -> _augment_with_call_args!(SymbolicUtils.search_variables(op)), ops)
    J_z = fill(COMMON_ZERO, length(ops), length(vars))
    J_zbar = fill(COMMON_ZERO, length(ops), length(vars))
    # Outer loop over variables shares one memoization cache per column across all rows.
    for j in eachindex(vars)
        v = _unwrap_wirtinger_var(vars[j])
        cache = IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
        for i in eachindex(ops)
            (
                v in op_varsets[i] ||
                    (is_scalar_indexed(v) && (arguments(v)[1] in op_varsets[i]))
            ) || continue
            dz, dzbar = _wirtinger_diff(ops[i], v, cache; throw_no_derivative)
            if simplify
                dz = SymbolicUtils.simplify(dz)
                dzbar = SymbolicUtils.simplify(dzbar)
            end
            J_z[i, j] = dz
            J_zbar[i, j] = dzbar
        end
    end
    return (J_z, J_zbar)
end

function wirtinger_jacobian(ops, vars; simplify::Bool = false, throw_no_derivative::Bool = true)
    ops_s, vars_s = _normalize_jacobian_args(ops, vars)
    J_z, J_zbar = wirtinger_jacobian(ops_s, vars_s; simplify, scalarize = Val(false), throw_no_derivative)
    return (_wrap_diff_result(J_z), _wrap_diff_result(J_zbar))
end
