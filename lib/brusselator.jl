brusselator_f(x, y, t) = (((x - 0.3)^2 + (y - 0.6)^2) <= 0.1^2) * (t >= 1.1) * 5.0

# The reference ODEProblem for the 2D Brusselator on a periodic N x N grid, and the grid.
function brusselator_2d_reference_problem()
    N = 32
    xyd_brusselator = range(0, stop = 1, length = N)

    limit(a, N) = a == N + 1 ? 1 : a == 0 ? N : a
    function brusselator_2d_loop(du, ud, p, td)
        A, B, alpha, dx = p
        alpha = alpha / dx^2
        return @inbounds for I in CartesianIndices((N, N))
            i, j = Tuple(I)
            xd, yd = xyd_brusselator[I[1]], xyd_brusselator[I[2]]
            ip1, im1,
                jp1, jm1 = limit(i + 1, N), limit(i - 1, N), limit(j + 1, N),
                limit(j - 1, N)
            du[i, j, 1] = alpha *
                (
                ud[im1, j, 1] + ud[ip1, j, 1] + ud[i, jp1, 1] + ud[i, jm1, 1] -
                    4ud[i, j, 1]
            ) +
                B + ud[i, j, 1]^2 * ud[i, j, 2] - (A + 1) * ud[i, j, 1] +
                brusselator_f(xd, yd, td)
            du[i, j, 2] = alpha *
                (
                ud[im1, j, 2] + ud[ip1, j, 2] + ud[i, jp1, 2] + ud[i, jm1, 2] -
                    4ud[i, j, 2]
            ) +
                A * ud[i, j, 1] - ud[i, j, 1]^2 * ud[i, j, 2]
        end
    end
    p = (3.4, 1.0, 10.0, step(xyd_brusselator))

    indices = LinearIndices((N, N))
    stencil = map(CartesianIndices((N, N))) do I
        i, j = Tuple(I)
        return (
            indices[limit(i - 1, N), j], indices[limit(i + 1, N), j],
            indices[i, limit(j - 1, N)], indices[i, limit(j + 1, N)],
        )
    end
    npoints = length(stencil)
    rows, cols = Int[], Int[]
    for (i, neighbors) in enumerate(stencil)
        for offset in (0, npoints)
            row = i + offset
            for col in (i, neighbors...)
                push!(rows, row)
                push!(cols, col + offset)
            end
            push!(rows, row)
            push!(cols, i + npoints - offset)
        end
    end
    jac_prototype = sparse(rows, cols, zeros(Float64, length(rows)), 2npoints, 2npoints)
    function brusselator_2d_jacobian(J, ud, p, t)
        A, _, alpha, dx = p
        diffusion = alpha / dx^2
        @inbounds for (i, neighbors) in enumerate(stencil)
            j = i + npoints
            uv2 = 2 * ud[i] * ud[j]
            uu = ud[i]^2
            J[i, i] = uv2 - (A + 1) - 4diffusion
            J[i, j] = uu
            J[j, i] = A - uv2
            J[j, j] = -uu - 4diffusion
            for k in neighbors
                J[i, k] = diffusion
                J[j, k + npoints] = diffusion
            end
        end
        return nothing
    end

    function init_brusselator_2d(xyd)
        n = length(xyd)
        ud = zeros(n, n, 2)
        for I in CartesianIndices((n, n))
            xd = xyd[I[1]]
            yd = xyd[I[2]]
            ud[I, 1] = 22 * (yd * (1 - yd))^(3 / 2)
            ud[I, 2] = 27 * (xd * (1 - xd))^(3 / 2)
        end
        return ud
    end
    u0_manual = init_brusselator_2d(xyd_brusselator)
    f = ODEFunction(brusselator_2d_loop; jac = brusselator_2d_jacobian, jac_prototype)
    prob = ODEProblem(f, u0_manual, (0.0, 11.5), p)
    return prob, xyd_brusselator
end

"""
# The Brusselator Equation in 2D

A 2D version of the Brusselator equation, which is a model for the formation of a pattern in a chemical reaction.
The reaction is between two chemicals, A and B, which are produced and consumed by the reaction.
The reaction is autocatalytic, meaning that the production of A and B is dependent on the concentration of A and B.
The reaction is also bistable, meaning that there are two stable states for the system.
The system is initialized with a small perturbation in the concentration of A, which causes the system to evolve.
The system is then perturbed again, eventually forming a bistable state.
This is a classic example of a pattern forming chemical reaction.

The Brusselator equation is given by:

```math
\\frac{\\partial u}{\\partial t} = 1 + v u^2 - 4.4 u + \\alpha \\Delta u + f(x, y, t)
```

```math
\\frac{\\partial v}{\\partial t} = 3.4 - vu^2 + u^2 + \\alpha \\Delta v
```

where ``\\alpha`` is a parameter that controls the diffusion of the system, and ``f(x, y, t)`` is a forcing term.

The initial conditions are given by:

```math
u(x, y, 0) = 22(y (1 - y))^{\\frac{3}{2}}
```

```math
v(x, y, 0) = 27(x (1 - x))^{\\frac{3}{2}}
```

The boundary conditions are periodic in both ``x`` and ``y``.

There is no closed-form solution. `analytic_func` is a 32x32 finite-difference reference
solution (interpolated), not an exact one, so the system is tagged `NumericalReference`.
"""
function brusselator_2d()
    @parameters x y t
    @variables u(..) v(..)
    Dt = Differential(t)
    Dxx = Differential(x)^2
    Dyy = Differential(y)^2

    ∇²(u) = Dxx(u) + Dyy(u)

    x_min = y_min = t_min = 0.0
    x_max = y_max = 1.0
    t_max = 11.5

    α = 10.0

    u0(x, y, t) = 22(y * (1 - y))^(3 / 2)
    v0(x, y, t) = 27(x * (1 - x))^(3 / 2)

    eq = [
        Dt(u(x, y, t)) ~
            1.0 + v(x, y, t) * u(x, y, t)^2 - 4.4 * u(x, y, t) +
            α * ∇²(u(x, y, t)) + brusselator_f(x, y, t),
        Dt(v(x, y, t)) ~ 3.4 * u(x, y, t) - v(x, y, t) * u(x, y, t)^2 + α * ∇²(v(x, y, t)),
    ]

    domains = [
        x ∈ Interval(x_min, x_max),
        y ∈ Interval(y_min, y_max),
        t ∈ Interval(t_min, t_max),
    ]

    bcs = [
        u(x, y, 0) ~ u0(x, y, 0),
        u(0, y, t) ~ u(1, y, t),
        u(x, 0, t) ~ u(x, 1, t), v(x, y, 0) ~ v0(x, y, 0),
        v(0, y, t) ~ v(1, y, t),
        v(x, 0, t) ~ v(x, 1, t),
    ]

    # Solve reference problem
    prob, xyd_brusselator = brusselator_2d_reference_problem()
    N = length(xyd_brusselator)

    # Tight enough that the values do not depend on the solver's internal choices.
    msol = solve(prob, KenCarp4(), reltol = 1.0e-9, abstol = 1.0e-11, saveat = 0.01)

    # Create Interpolation for reference solution
    u_ref = zeros(N, N, length(msol.t))
    v_ref = zeros(N, N, length(msol.t))
    for (i, ud) in enumerate(msol.u)
        u_ref[:, :, i] = ud[:, :, 1]
        v_ref[:, :, i] = ud[:, :, 2]
    end

    nodes = (xyd_brusselator, xyd_brusselator, msol.t)

    u_itp = interpolate(nodes, u_ref, Gridded(Linear()))
    v_itp = interpolate(nodes, v_ref, Gridded(Linear()))

    # periodic in space only: wrapping in time would return the initial state at t_max

    u_extp = extrapolate(u_itp, (Periodic(), Periodic(), Throw()))
    v_extp = extrapolate(v_itp, (Periodic(), Periodic(), Throw()))

    u_func = (ps, x, y, t) -> u_extp(x, y, t)
    v_func = (ps, x, y, t) -> v_extp(x, y, t)

    analytic_func = [u(x, y, t) => u_func, v(x, y, t) => v_func]

    tags = [
        "2D", "Brusselator", "Periodic", "Nonlinear", "Reaction", "Diffusion",
        "NumericalReference",
    ]

    @named bruss = PDESystem(
        eq, bcs, domains, [x, y, t], [u(x, y, t), v(x, y, t)],
        analytic_func = analytic_func, metadata = tags
    )

    return bruss
end

push!(all_systems, brusselator_2d())
