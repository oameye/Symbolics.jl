using Symbolics
using SymbolicUtils: unwrap, ifelse_eager, ifelse_branching
using LinearAlgebra: dot, norm
using Test

_wirtinger_unreg(z::Number) = z
@register_symbolic _wirtinger_unreg(z::Number)::Complex

function _eval_wirtinger(expr, subs)
    return Symbolics.value(substitute(expr, subs; fold = Val(true)))
end

function _fd_wirtinger(f, z0::ComplexF64; h::Float64 = 1.0e-7)
    fx = (f(z0 + h) - f(z0 - h)) / (2h)
    fy = (f(z0 + im * h) - f(z0 - im * h)) / (2h)
    return (fx - im * fy) / 2, (fx + im * fy) / 2
end

@testset "Wirtinger differentiation" begin
    @variables x::Real y::Real z::Complex w::Complex (u::Complex)[1:2] (v::Complex)[1:2]

    @testset "exact symbolic rules" begin
        dz, dzbar = Symbolics.wirtinger_derivative(z, z)
        @test isone(dz) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(conj(z), z)
        @test iszero(dz) && isone(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(w, z)
        @test iszero(dz) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(real(z), z)
        @test isequal(dz, Num(1 // 2)) && isequal(dzbar, Num(1 // 2))

        dz, dzbar = Symbolics.wirtinger_derivative(imag(z), z)
        @test isequal(dz, CNum(-im // 2)) && isequal(dzbar, CNum(im // 2))

        dz, dzbar = Symbolics.wirtinger_derivative(abs2(z), z)
        @test isequal(dz, conj(z)) && isequal(dzbar, z)

        dz, dzbar = Symbolics.wirtinger_derivative(abs(z), z)
        @test iszero(simplify(dz - conj(z) / (2 * abs(z))))
        @test iszero(simplify(dzbar - z / (2 * abs(z))))

        dz, dzbar = Symbolics.wirtinger_derivative(angle(z), z)
        @test iszero(simplify(dz - (-im * conj(z)) / (2 * abs2(z))))
        @test iszero(simplify(dzbar - (im * z) / (2 * abs2(z))))

        dz, dzbar = Symbolics.wirtinger_derivative(sign(z), z)
        @test iszero(simplify(dz - 1 / (2 * abs(z))))
        @test iszero(simplify(dzbar - (-(z^2)) / (2 * abs(z)^3)))

        dz, dzbar = Symbolics.wirtinger_derivative(hypot(z, w), z)
        @test iszero(simplify(dz - conj(z) / (2 * hypot(z, w))))
        @test iszero(simplify(dzbar - z / (2 * hypot(z, w))))

        # Holomorphic expressions have zero anti-holomorphic derivative.
        for (expr, expected) in (
                (exp(z), exp(z)),
                (sin(z), cos(z)),
                (z^3, 3 * z^2),
                (1 / z, -1 / z^2),
                (cis(z), im * cis(z)),
            )
            dz, dzbar = Symbolics.wirtinger_derivative(expr, z)
            @test iszero(simplify(dz - expected))
            @test iszero(dzbar)
        end

        # Product with powers of both z and conj(z).
        dz, dzbar = Symbolics.wirtinger_derivative(z * conj(z)^2, z)
        @test iszero(simplify(dz - conj(z)^2))
        @test iszero(simplify(dzbar - 2 * z * conj(z)))

        # Non-holomorphic composition: exp(im * abs2(z)).
        dz, dzbar = Symbolics.wirtinger_derivative(exp(im * abs2(z)), z)
        @test iszero(simplify(dz - im * conj(z) * exp(im * abs2(z))))
        @test iszero(simplify(dzbar - im * z * exp(im * abs2(z))))

        # Explicit Cartesian Complex(a, b).
        cart = Complex(real(z), abs2(z))
        dz, dzbar = Symbolics.wirtinger_derivative(cart, z)
        @test iszero(simplify(dz - (1 // 2 + im * conj(z))))
        @test iszero(simplify(dzbar - (1 // 2 + im * z)))

        # Real-symtype arguments of non-holomorphic ops.
        dz, dzbar = Symbolics.wirtinger_derivative(angle(real(z)), z)
        @test iszero(dz) && iszero(dzbar)
        dz, dzbar = Symbolics.wirtinger_derivative(sign(real(z)), z)
        @test iszero(dz) && iszero(dzbar)
        dz, dzbar = Symbolics.wirtinger_derivative(imag(real(z)), z)
        @test iszero(dz) && iszero(dzbar)
        dz, dzbar = Symbolics.wirtinger_derivative(real(real(z)), z)
        @test isequal(dz, Num(1 // 2)) && isequal(dzbar, Num(1 // 2))

        # Real-symtype derivative preserves exact real symtype from Mul.
        dz, dzbar = Symbolics.wirtinger_derivative(x * y * z, z)
        @test dz isa Num
        @test isequal(dz, x * y) && iszero(dzbar)

        # Function-argument and array-argument convenience overloads.
        dz, dzbar = Symbolics.wirtinger_derivative(abs2, z)
        @test isequal(dz, conj(z)) && isequal(dzbar, z)

        dz_arr, dzbar_arr = Symbolics.wirtinger_derivative([z^2, conj(z)], z)
        @test iszero(simplify(dz_arr[1] - 2z)) && iszero(dzbar_arr[1])
        @test iszero(dz_arr[2]) && isone(dzbar_arr[2])

        # Conditionals preserve variant and collapse equal branches.
        for cond_op in (ifelse, ifelse_eager, ifelse_branching)
            dz, dzbar = Symbolics.wirtinger_derivative(cond_op(x > 0, z, conj(z)), z)
            @test SymbolicUtils.operation(unwrap(dz)) === cond_op
            @test SymbolicUtils.operation(unwrap(dzbar)) === cond_op
            @test isequal(dz, cond_op(x > 0, 1, 0))
            @test isequal(dzbar, cond_op(x > 0, 0, 1))
        end
        dz, dzbar = Symbolics.wirtinger_derivative(ifelse(x > 0, z + 1, z - 1), z)
        @test isone(dz) && iszero(dzbar)

        # LinearAlgebra dot, adjoint product, norm, and sum(abs2, ...).
        dz, dzbar = Symbolics.wirtinger_derivative(dot(u, v), u[1])
        @test iszero(dz) && isequal(dzbar, v[1])
        dz, dzbar = Symbolics.wirtinger_derivative(dot(u, v), v[1])
        @test isequal(dz, conj(u[1])) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(u' * v, u[2])
        @test iszero(dz) && isequal(dzbar, v[2])

        dz, dzbar = Symbolics.wirtinger_derivative(norm(u), u[1])
        @test iszero(simplify(dz - conj(u[1]) / (2 * sqrt(abs2(u[1]) + abs2(u[2])))))
        @test iszero(simplify(dzbar - u[1] / (2 * sqrt(abs2(u[1]) + abs2(u[2])))))

        dz, dzbar = Symbolics.wirtinger_derivative(sum(abs2, u), u[2])
        @test isequal(dz, conj(u[2])) && isequal(dzbar, u[2])
    end

    @testset "real variables and mixed real/complex vectors" begin
        dz, dzbar = Symbolics.wirtinger_derivative(x^2, x)
        @test dz isa Num && dzbar isa Num
        @test isequal(dz, 2x) && iszero(dzbar)

        # Real variable inside non-holomorphic expression.
        dz, dzbar = Symbolics.wirtinger_derivative(abs2(z + x), x)
        @test iszero(dzbar)
        z0, x0 = 1.3 - 0.7im, 0.8
        @test _eval_wirtinger(dz, Dict(z => z0, x => x0)) ≈ 2 * (real(z0) + x0)

        # Mixed gradient [x, z] and total differential identity.
        expr = x^2 * abs2(z) + real(z) * x + conj(z)^2
        gz, gzbar = Symbolics.wirtinger_gradient(expr, [x, z])
        @test length(gz) == 2 && length(gzbar) == 2
        @test iszero(gzbar[1])
        @test iszero(simplify(gz[1] - (2x * abs2(z) + real(z))))
        @test iszero(simplify(gz[2] - (x^2 * conj(z) + 1 // 2 * x)))
        @test iszero(simplify(gzbar[2] - (x^2 * z + 1 // 2 * x + 2 * conj(z))))

        # Mixed Jacobian over mixed Vector{Any}, Arr, Complex{Num}, and raw Vector{SymbolicT}.
        ops = [x * abs2(z) + conj(z), Complex(x + real(z), imag(z) * x)]
        J_z, J_zbar = Symbolics.wirtinger_jacobian(ops, [x, z])
        @test size(J_z) == (2, 2) && size(J_zbar) == (2, 2)
        @test all(iszero, J_zbar[:, 1])

        # Verify total differential df = J_z * dv + J_zbar * conj(dv) numerically.
        v0 = ComplexF64[0.8, 1.3 - 0.7im]
        dv = ComplexF64[0.25, -0.3 + 0.4im] # real perturbation on x, complex on z
        eps = 1.0e-7
        subs0 = Dict(x => real(v0[1]), z => v0[2])
        subs_p = Dict(x => real(v0[1] + eps * dv[1]), z => v0[2] + eps * dv[2])
        subs_m = Dict(x => real(v0[1] - eps * dv[1]), z => v0[2] - eps * dv[2])
        f_num(s) = ComplexF64[_eval_wirtinger(o, s) for o in ops]
        df_fd = (f_num(subs_p) - f_num(subs_m)) / (2eps)
        Jz_num = ComplexF64[_eval_wirtinger(J_z[i, j], subs0) for i in 1:2, j in 1:2]
        Jzbar_num = ComplexF64[_eval_wirtinger(J_zbar[i, j], subs0) for i in 1:2, j in 1:2]
        @test df_fd ≈ Jz_num * dv + Jzbar_num * conj(dv) atol = 1.0e-7 rtol = 1.0e-6

        # Arr variable input and raw SymbolicT Jacobian method.
        gu_z, gu_zbar = Symbolics.wirtinger_gradient(dot(u, v) + norm(u)^2, u)
        @test length(gu_z) == 2 && length(gu_zbar) == 2
        Ju_z, Ju_zbar = Symbolics.wirtinger_jacobian([dot(u, v), abs2(u[1])], u)
        @test size(Ju_z) == (2, 2) && size(Ju_zbar) == (2, 2)
        raw_Jz, raw_Jzbar = Symbolics.wirtinger_jacobian(
            Symbolics.SymbolicT[unwrap(abs2(z))],
            Symbolics.SymbolicT[unwrap(z)],
        )
        @test raw_Jz isa Matrix{Symbolics.SymbolicT}
        @test raw_Jzbar isa Matrix{Symbolics.SymbolicT}
        @test isequal(raw_Jz[1, 1], unwrap(conj(z)))
        @test isequal(raw_Jzbar[1, 1], unwrap(z))
    end

    @testset "quantum physics workflows" begin
        # Kerr oscillator Hamiltonian: H = ω|α|^2 + (U/2)|α|^4 + g ᾱ + ḡ α.
        @variables α::Complex ω::Real U::Real g::Complex
        H = ω * abs2(α) + (1 // 2) * U * abs2(α)^2 + g * conj(α) + conj(g) * α
        dH_dα, dH_dαbar = Symbolics.wirtinger_derivative(H, α; simplify = true)
        expected_dH_dαbar = ω * α + U * abs2(α) * α + g
        @test iszero(simplify(dH_dαbar - expected_dH_dαbar; expand = true))

        # For real Hamiltonian H, ∂H/∂α == conj(∂H/∂ᾱ).
        pts = Dict(α => 0.7 - 1.1im, ω => 2.3, U => 0.4, g => -0.5 + 0.8im)
        v_dα = _eval_wirtinger(dH_dα, pts)
        v_dαbar = _eval_wirtinger(dH_dαbar, pts)
        @test v_dα ≈ conj(v_dαbar)
        @test v_dαbar ≈ pts[ω] * pts[α] + pts[U] * abs2(pts[α]) * pts[α] + pts[g]

        # Nambu / Bogoliubov linearization of coupled nonlinear complex modes.
        @variables a::Complex b::Complex ω1::Real ω2::Real J::Real
        F = [
            -im * (ω1 * a + J * b + U * abs2(a) * a + g * conj(a)),
            -im * (ω2 * b + J * a + U * abs2(b) * b),
        ]
        J_z, J_zbar = Symbolics.wirtinger_jacobian(F, [a, b]; simplify = true)
        @test iszero(simplify(J_z[1, 1] - (-im * (ω1 + U * abs2(a) + U * a * conj(a))); expand = true))
        @test iszero(simplify(substitute(J_z[1, 1], Dict(abs2(a) => a * conj(a))) - (-im * (ω1 + 2 * U * a * conj(a))); expand = true))
        @test iszero(simplify(J_z[1, 2] - (-im * J); expand = true))
        @test iszero(simplify(J_z[2, 1] - (-im * J); expand = true))
        @test iszero(simplify(J_z[2, 2] - (-im * (ω2 + U * abs2(b) + U * b * conj(b))); expand = true))
        @test iszero(simplify(substitute(J_z[2, 2], Dict(abs2(b) => b * conj(b))) - (-im * (ω2 + 2 * U * b * conj(b))); expand = true))
        @test iszero(simplify(J_zbar[1, 1] - (-im * (U * a^2 + g)); expand = true))
        @test iszero(J_zbar[1, 2])
        @test iszero(J_zbar[2, 1])
        @test iszero(simplify(J_zbar[2, 2] - (-im * U * b^2); expand = true))

        # Numerical directional perturbation check on the full Nambu linearization.
        params = Dict(ω1 => 1.5, ω2 => 2.1, J => 0.3, U => 0.6, g => 0.2 - 0.4im)
        ab0 = ComplexF64[0.8 + 0.5im, -0.4 + 0.9im]
        dab = ComplexF64[0.3 - 0.2im, 0.1 + 0.5im]
        eps = 1.0e-7
        eval_F(ab) = ComplexF64[
            _eval_wirtinger(f, merge(params, Dict(a => ab[1], b => ab[2]))) for f in F
        ]
        s0 = merge(params, Dict(a => ab0[1], b => ab0[2]))
        Jz_n = ComplexF64[_eval_wirtinger(J_z[i, j], s0) for i in 1:2, j in 1:2]
        Jzbar_n = ComplexF64[_eval_wirtinger(J_zbar[i, j], s0) for i in 1:2, j in 1:2]
        dF_fd = (eval_F(ab0 + eps * dab) - eval_F(ab0 - eps * dab)) / (2eps)
        @test dF_fd ≈ Jz_n * dab + Jzbar_n * conj(dab) atol = 1.0e-7 rtol = 1.0e-6
    end

    @testset "numerical finite-difference oracle across all expressions" begin
        z0 = 1.3 - 0.7im
        w0 = -0.4 + 1.1im
        x0 = 0.8
        y0 = -0.5
        u2_0 = 0.6 + 0.9im
        v1_0 = -0.3 + 0.5im
        v2_0 = 0.7 - 0.2im
        base_subs = Dict(w => w0, x => x0, y => y0, u[2] => u2_0, v[1] => v1_0, v[2] => v2_0)
        δ = 0.37 - 0.61im
        eps = 1.0e-7

        cases = (
            ("z", z, z),
            ("conj(z)", conj(z), z),
            ("real(z)", real(z), z),
            ("imag(z)", imag(z), z),
            ("abs2(z)", abs2(z), z),
            ("abs(z)", abs(z), z),
            ("angle(z)", angle(z), z),
            ("sign(z)", sign(z), z),
            ("hypot(z, w)", hypot(z, w), z),
            ("hypot(z, x, w)", hypot(z, x, w), z),
            ("hypot(real(z), imag(z))", hypot(real(z), imag(z)), z),
            ("exp(z)", exp(z), z),
            ("sin(z)", sin(z), z),
            ("cos(z)", cos(z), z),
            ("log(z)", log(z), z),
            ("sqrt(z)", sqrt(z), z),
            ("z^3", z^3, z),
            ("1 / z", 1 / z, z),
            ("z / conj(z)", z / conj(z), z),
            ("z^w", z^w, z),
            ("z^conj(z)", z^conj(z), z),
            ("z * conj(z)^2", z * conj(z)^2, z),
            ("2*z^3*conj(z)^2 + 3*w", 2 * z^3 * conj(z)^2 + 3 * w, z),
            ("exp(im * abs2(z))", exp(im * abs2(z)), z),
            ("sin(z * conj(z) + w * z)", sin(z * conj(z) + w * z), z),
            ("angle(z + 2*conj(z) + w)", angle(z + 2 * conj(z) + w), z),
            ("sign(z^2 + conj(z) + w)", sign(z^2 + conj(z) + w), z),
            ("abs(z^2 - w * conj(z))", abs(z^2 - w * conj(z)), z),
            ("abs(real(z))", abs(real(z)), z),
            ("abs2(real(z))", abs2(real(z)), z),
            ("atan(imag(z), real(z))", atan(imag(z), real(z)), z),
            ("Complex(real(z), abs2(z))", Complex(real(z), abs2(z)), z),
            ("sin(Complex(real(z), x))", sin(Complex(real(z), x)), z),
            ("ifelse", ifelse(x > 0, abs2(z) + z^2, conj(z)), z),
            ("ifelse_eager", ifelse_eager(x < 0, z^2, exp(conj(z))), z),
            ("ifelse_branching", ifelse_branching(x > 0, z * conj(z), 2z), z),
            ("dot(u, v)", dot(u, v), u[1]),
            ("u' * v", u' * v, u[1]),
            ("norm(u)", norm(u), u[1]),
            ("sum(abs2, u)", sum(abs2, u), u[1]),
        )

        for (name, expr, var) in cases
            dz, dzbar = Symbolics.wirtinger_derivative(expr, var)
            make_subs(zv) = isequal(var, u[1]) ?
                merge(base_subs, Dict(u[1] => zv, u => [zv, u2_0], v => [v1_0, v2_0])) :
                merge(base_subs, Dict(var => zv))
            subs = make_subs(z0)
            dz_val = ComplexF64(_eval_wirtinger(dz, subs))
            dzbar_val = ComplexF64(_eval_wirtinger(dzbar, subs))
            f_num(zv) = ComplexF64(_eval_wirtinger(expr, make_subs(zv)))
            fd_dz, fd_dzbar = _fd_wirtinger(f_num, z0)
            @test isapprox(dz_val, fd_dz; atol = 1.0e-6, rtol = 1.0e-5)
            @test isapprox(dzbar_val, fd_dzbar; atol = 1.0e-6, rtol = 1.0e-5)
            dir_fd = (f_num(z0 + eps * δ) - f_num(z0 - eps * δ)) / (2eps)
            @test isapprox(dir_fd, dz_val * δ + dzbar_val * conj(δ); atol = 1.0e-6, rtol = 1.0e-5)
        end
    end

    @testset "shared-DAG memoization and type stability" begin
        # Depth-35 DAG has 2^35 > 3e10 paths if unmemoized; memoized Wirtinger completes in ms.
        dag = z
        for _ in 1:35
            dag = (1 // 2) * sin(dag) + (1 // 3) * conj(dag)
        end
        t0 = time()
        dz, dzbar = Symbolics.wirtinger_derivative(dag, z)
        elapsed = time() - t0
        @test elapsed < 2.0

        # Verify numerical accuracy of the memoized DAG derivative against finite differences.
        z0 = 0.4 + 0.3im
        function eval_dag(zv)
            val = zv
            for _ in 1:35
                val = 0.5 * sin(val) + (1 / 3) * conj(val)
            end
            return val
        end
        fd_dz, fd_dzbar = _fd_wirtinger(eval_dag, z0)
        @test ComplexF64(_eval_wirtinger(dz, Dict(z => z0))) ≈ fd_dz atol = 1.0e-6 rtol = 1.0e-5
        @test ComplexF64(_eval_wirtinger(dzbar, Dict(z => z0))) ≈ fd_dzbar atol = 1.0e-6 rtol = 1.0e-5

        # Core engine return type is strictly inferred.
        cache = IdDict{Symbolics.SymbolicT, Tuple{Symbolics.SymbolicT, Symbolics.SymbolicT}}()
        @inferred Symbolics._wirtinger_diff(unwrap(abs2(z) + sin(z)), unwrap(z), cache)
        @inferred Symbolics._wirtinger_diff(unwrap(x^2), unwrap(x), cache)
    end

    @testset "holomorphic default unchanged and error handling" begin
        # Standard Differential / derivative remain strictly holomorphic.
        @test isequal(Symbolics.derivative(conj(z), z), Differential(z)(conj(z)))
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.derivative(conj(z), z; throw_no_derivative = true)

        # Unregistered function: throws when dependent, returns (0, 0) when independent.
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.wirtinger_derivative(_wirtinger_unreg(z), z)
        dz_nd, dzbar_nd = Symbolics.wirtinger_derivative(_wirtinger_unreg(z), z; throw_no_derivative = false)
        @test isequal(dz_nd, Differential(z)(_wirtinger_unreg(z)))
        @test isequal(dzbar_nd, Differential(conj(z))(_wirtinger_unreg(z)))
        dz_ind, dzbar_ind = Symbolics.wirtinger_derivative(_wirtinger_unreg(w), z)
        @test iszero(dz_ind) && iszero(dzbar_ind)

        # Constant or non-symbolic differentiation variable rejected.
        @test_throws ArgumentError Symbolics.wirtinger_derivative(z^2, 1)
        @test_throws ArgumentError Symbolics.wirtinger_derivative(z^2, CNum(1 + 2im))
        @test_throws ArgumentError Symbolics.wirtinger_gradient(z^2, [CNum(1 + 2im)])
        @test_throws ArgumentError Symbolics.wirtinger_jacobian([z^2], [CNum(1 + 2im)])
    end
end
