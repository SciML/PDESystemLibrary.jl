using PDESystemLibrary
using Symbolics
using Test

@testset "funcconvneg analytic solutions satisfy the IC, BC and PDE" begin
    byname = Dict(system.name => system for system in get_pdesys_with_tags(String[]))
    h = 1.0e-5
    # funcconvneg0: f = h = x; 100: sinpi/cospi profiles; 103: the same scaled by -6 and -5
    for name in (:funcconvneg0, :funcconvneg1, :funcconvneg100, :funcconvneg103)
        system = byname[name]
        t, x = system.ivs
        v = last(only(system.ps))
        p = [v]
        u = only(values(system.analytic_func))
        ic = build_function(system.bcs[1].rhs, x; expression = Val{false})
        bc = build_function(system.bcs[2].rhs, t; expression = Val{false})

        for xv in 0.05:0.1:0.95
            @test u(p, 0.0, xv) ≈ ic(xv) atol = 1.0e-12
        end
        for tv in (1.0e-16, 0.2, 0.7, 1.3)  # 1e-16: x + v t rounds to 1.0
            @test u(p, tv, 1.0) ≈ bc(tv) atol = 1.0e-12
        end

        # PDE is u_t = v u_x; the first point is fed by the initial profile (x + v t < 1),
        # the other two by the right boundary (x + v t > 1)
        for (xv, tv) in ((0.3, 0.5 * 0.7 / v), (0.6, 2 * 0.4 / v), (0.9, 3 * 0.1 / v))
            ut = (u(p, tv + h, xv) - u(p, tv - h, xv)) / 2h
            ux = (u(p, tv, xv + h) - u(p, tv, xv - h)) / 2h
            @test abs(ut - v * ux) < 1.0e-6
        end
    end
end
