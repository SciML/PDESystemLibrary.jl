using PDESystemLibrary, NeuralPDE, Lux, Random, Test
using OptimizationOptimJL: BFGS
using SciMLBase: ReturnCode

function pinn_discretization(pde; seed)
    dim = length(pde.ivs)
    chain() = Chain(Dense(dim, 16, tanh), Dense(16, 16, tanh), Dense(16, 1))
    chains = length(pde.dvs) == 1 ? chain() : [chain() for _ in pde.dvs]
    return PhysicsInformedNN(chains, GridTraining(0.2); rng = Xoshiro(seed), eval_points = 5)
end

@testset "Parameterized heat discretization" begin
    pde = PDESystemLibrary.heat_1d1()
    prob = discretize(pde, pinn_discretization(pde; seed = 1))
    @test prob.ps[only(pde.ps)] == 1.0
    @test isfinite(prob.f(prob.u0, prob.p))
end

@testset "Coupled Burgers initial fields" begin
    pde = PDESystemLibrary.burgers_2d()
    prob = discretize(pde, pinn_discretization(pde; seed = 2))
    sol = solve(prob, BFGS(); maxiters = 400)
    @test sol.retcode in (ReturnCode.Success, ReturnCode.MaxIters)
    @test isfinite(sol.original_sol.objective)
    u, v = pde.dvs
    @test sol(0.0, 0.5, 0.5; dv = u) ≈ 0.625 atol = 0.075
    @test sol(0.0, 0.5, 0.5; dv = v) ≈ 0.875 atol = 0.075
end

@testset "Inviscid Burgers characteristic solution" begin
    pde = PDESystemLibrary.inviscid_burgers_monotonic()
    prob = discretize(pde, pinn_discretization(pde; seed = 3))
    sol = solve(prob, BFGS(); maxiters = 400)
    @test sol.retcode in (ReturnCode.Success, ReturnCode.MaxIters)
    @test isfinite(sol.original_sol.objective)
    u = only(pde.dvs)
    for (t, x) in ((0.35, 0.23), (1.35, 0.72), (3.65, 0.41), (5.35, 0.83))
        @test sol(t, x; dv = u) ≈ x / (1 + t) atol = 0.04
    end
end
