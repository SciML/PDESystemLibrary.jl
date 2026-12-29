using CommonSolve: solve
using OrdinaryDiffEqSDIRK: KenCarp4
using PDESystemLibrary
using Test

# Samples of the interpolated KenCarp4 reference solution.
# TRBDF2 (1e-9, 1e-11) and KenCarp47 (1e-10, 1e-12) solves agree with these to 1.3e-4 relative.
@testset "brusselator_2d reference solution" begin
    system = PDESystemLibrary.brusselator_2d()
    analytic = Dict(string(k) => f for (k, f) in system.analytic_func)
    points = [
        (0.25, 0.5, 1.0), (0.5, 0.5, 2.5), (0.3, 0.6, 5.0),
        (0.7, 0.2, 8.0), (0.123, 0.456, 3.21),
    ]
    v_expected = [
        2.885660111601, 4.110776227598, 3.296150982059,
        3.407329412932, 4.576806814637,
    ]
    u_expected = [
        0.584515591667, 0.409228618749, 2.414631747741,
        0.432126135108, 0.453676095809,
    ]
    for (i, point) in enumerate(points)
        @test analytic["u(x, y, t)"](nothing, point...) ≈ u_expected[i] rtol = 5.0e-4
        @test analytic["v(x, y, t)"](nothing, point...) ≈ v_expected[i] rtol = 5.0e-4
    end
end

@testset "brusselator_2d reference time domain" begin
    system = PDESystemLibrary.brusselator_2d()
    prob, xyd = PDESystemLibrary.brusselator_2d_reference_problem()
    # The same solve as the one `brusselator_2d` interpolates.
    msol = solve(prob, KenCarp4(); reltol = 1.0e-9, abstol = 1.0e-11, saveat = 0.01)
    @test msol.t[end] == 11.5

    analytic = Dict(string(k) => f for (k, f) in system.analytic_func)
    # The third index of the solver state is 1 for u and 2 for v.
    # The spatial wrap maps the last grid node onto the first, so compare on [0, 1).
    nodes = 1:(length(xyd) - 1)
    for (name, k) in (("u(x, y, t)", 1), ("v(x, y, t)", 2))
        f = analytic[name]
        on_grid(t) = [f(nothing, x, y, t) for x in xyd[nodes], y in xyd[nodes]]
        @test on_grid(0.0) ≈ prob.u0[nodes, nodes, k]
        @test on_grid(11.5) ≈ msol.u[end][nodes, nodes, k] rtol = 1.0e-6
        @test f(nothing, 0.9, 0.9, 11.5) ≈ f(nothing, 0.9, 0.9, 11.5 - 1.0e-8) rtol = 1.0e-6

        # Periodic in space, but there is no reference solution outside the time domain.
        @test f(nothing, 1.25, -0.5, 1.0) ≈ f(nothing, 0.25, 0.5, 1.0)
        @test_throws BoundsError f(nothing, 0.9, 0.9, -1.0e-8)
        @test_throws BoundsError f(nothing, 0.9, 0.9, 11.5 + 1.0e-8)
    end
end

# Calling through a function barrier keeps the callback specialized, so any allocation measured
# is the callback's own. A captured variable boxed as Core.Box allocated ~1 MB per call
# (917 KB on 32-bit); the budget leaves room for incidental allocations on other Julia versions.
function rhs_allocations(f, du, u, p, t)
    f(du, u, p, t)
    return @allocated f(du, u, p, t)
end

@testset "brusselator_2d reference right-hand side" begin
    prob, xyd = PDESystemLibrary.brusselator_2d_reference_problem()
    f = prob.f.f
    u = fill(1.0, size(prob.u0))
    du_before = similar(u)
    du_after = similar(u)

    @test rhs_allocations(f, du_before, u, prob.p, 1.0) < 1024

    # A uniform state has no diffusion, so the forcing onset at t = 1.1 is the only difference.
    f(du_before, u, prob.p, 1.0)
    f(du_after, u, prob.p, 1.2)
    inside = (argmin(abs.(xyd .- 0.3)), argmin(abs.(xyd .- 0.6)))
    outside = (length(xyd), length(xyd))
    @test du_after[inside..., 1] - du_before[inside..., 1] ≈ 5.0
    @test du_after[outside..., 1] == du_before[outside..., 1]
    @test du_after[:, :, 2] == du_before[:, :, 2]
end

@testset "brusselator_2d reference Jacobian" begin
    prob, _ = PDESystemLibrary.brusselator_2d_reference_problem()
    u = prob.u0 .+ 0.125
    p = (4.0, prob.p[2], 2 * prob.p[3], prob.p[4])
    t = 1.2
    J = copy(prob.f.jac_prototype)
    prob.f.jac(J, u, p, t)

    # The RHS is at most quadratic in each individual component, so centered
    # differences have no truncation error even with a relatively large step.
    h = 0.125
    du_plus = similar(u)
    du_minus = similar(u)
    fd = zeros(length(u), length(u))
    for j in eachindex(u)
        x = u[j]
        u[j] = x + h
        prob.f.f(du_plus, u, p, t)
        u[j] = x - h
        prob.f.f(du_minus, u, p, t)
        u[j] = x
        @views fd[:, j] .= vec(du_plus .- du_minus) ./ (2h)
    end
    @test maximum(abs.(J .- fd) ./ max.(1.0, abs.(fd))) < 1.0e-8
end
