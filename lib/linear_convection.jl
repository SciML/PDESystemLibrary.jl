# Linear Convection Systems
"""
# Linear Convection Equation

1D linear convection equation with periodic boundary conditions.

This equation models the flow of a substance, where the substance is moving at a constant velocity.

It can take any initial condition profile, as long as it is periodic.

```math
\\frac{\\partial u}{\\partial t} + c \\frac{\\partial u}{\\partial x} = 0
```
"""
function linear_convection(@nospecialize(f), ps, name = :linear_convection)
    @variables u(..)
    @parameters t x v
    Dt = Differential(t)
    Dx = Differential(x)

    # 1D PDE and boundary conditions
    eq = Dt(u(t, x)) ~ -v * Dx(u(t, x))

    bcs = [
        u(0, x) ~ f(x),
        u(t, 0) ~ u(t, 1),
    ]
    # Space and time domains
    domains = [
        t ∈ Interval(0.0, 10.0),
        x ∈ Interval(0.0, 1.0),
    ]

    # Analytic solution
    u_exact = [u(t, x) ~ f(x - v * t)]

    tags = ["1D", "Periodic", "Linear", "Advection"]

    # PDE system
    lin_conv = PDESystem(
        eq, bcs, domains, [t, x], [u(t, x)], [v => ps[1]],
        analytic = u_exact, analytic_func = analytic_funcs(u_exact, [v => ps[1]]), metadata = tags, name = name, eval_module = @__MODULE__
    )

    return lin_conv
end

# sinusoidal input
convsin = linear_convection(x -> sin(2pi * x), [1], :convsin)
push!(convsin.metadata, "Sinusoidal")
push!(all_systems, convsin)

#cosine input
convcos = linear_convection(x -> cos(2pi * x), [-2], :convcos)
push!(convcos.metadata, "Sinusoidal")
push!(all_systems, convcos)

# triangular input
convtri = linear_convection(x -> 1.0 - abs(x - floor(x + 0.5)), [0.6], :convtri)
push!(convtri.metadata, "Triangular")
push!(all_systems, convtri)

# square wave
f = (x) -> ifelse(x - floor(x) < 0.5, 1.0, -1.0)

convsquare = linear_convection(f, [-1.1], :convsquare)
push!(convsquare.metadata, "Square")
push!(convsquare.metadata, "Discontinuous")
push!(all_systems, convsquare)

convsquare = linear_convection(f, [2.1], :convsquare2)
push!(convsquare.metadata, "Square")
push!(convsquare.metadata, "Discontinuous")
push!(all_systems, convsquare)

"""
# Linear Convection Equation with Dirichlet Boundary Conditions 1

1D linear convection equation with Dirichlet boundary conditions.

This equation models the flow of a substance, where the substance is moving at a constant velocity.

v must be positive.

It can take any initial condition profile, as long as it is windowed over the domain.

```math
\\frac{\\partial u}{\\partial t} + v \\frac{\\partial u}{\\partial x} = 0
```

"""
function linear_convection_dirichlet1(@nospecialize(f), ps, name = :linear_convection)
    @variables u(..)
    @parameters t x v
    Dt = Differential(t)
    Dx = Differential(x)

    # 1D PDE and boundary conditions
    eq = Dt(u(t, x)) ~ -v * Dx(u(t, x))

    bcs = [
        u(0, x) ~ f(x),
        u(t, 0) ~ 0.0,
    ]
    # Space and time domains
    domains = [
        t ∈ Interval(0.0, 2 / ps[1]),
        x ∈ Interval(0.0, 1.0),
    ]

    # Analytic solution
    u_exact = [u(t, x) ~ windowlower(f(x - v * t), x - v * t)]

    tags = ["1D", "Dirichlet", "Linear", "Advection"]

    # PDE system
    lin_conv = PDESystem(
        eq, bcs, domains, [t, x], [u(t, x)], [v => ps[1]],
        analytic = u_exact, analytic_func = analytic_funcs(u_exact, [v => ps[1]]), metadata = tags, name = name, eval_module = @__MODULE__
    )

    return lin_conv
end

function windowlower(f, x, domain = (0.0, 1.0))
    return ifelse(x >= domain[1], ifelse(x <= domain[2], f, 0.0), 0.0)
end

# sinusoidal input
convsin = linear_convection_dirichlet1(x -> sin(2pi * x), [1], :dconvsin)
push!(convsin.metadata, "Sinusoidal")
push!(all_systems, convsin)

convsin = linear_convection_dirichlet1(x -> sin(2pi * x), [0.5], :dconvsin2)
push!(convsin.metadata, "Sinusoidal")
push!(all_systems, convsin)

#cosine input
convcos = linear_convection_dirichlet1(x -> cos(2pi * x), [2], :dconvcos)
push!(convcos.metadata, "Sinusoidal")
push!(all_systems, convcos)

# triangular input
convtri = linear_convection_dirichlet1(x -> 1.0 - abs(x - floor(x + 0.5)), [0.6], :dconvtri)
push!(convtri.metadata, "Triangular")
push!(all_systems, convtri)

# square wave
f = (x) -> ifelse(x - floor(x) < 0.5, 1.0, -1.0)

convsquare = linear_convection_dirichlet1(f, [1.1], :dconvsquare)
push!(convsquare.metadata, "Square")
push!(convsquare.metadata, "Discontinuous")
push!(all_systems, convsquare)

"""
# Linear Convection Equation with Dirichlet Boundary Conditions 2

1D linear convection equation with Dirichlet boundary conditions.

This equation models the flow of a substance, where the substance is moving at a constant velocity.

v must be positive.

It can take any initial condition profile, as long as it is windowed over the domain.

```math
\\frac{\\partial u}{\\partial t} - v \\frac{\\partial u}{\\partial x} = 0
```

"""
function linear_convection_dirichlet2(@nospecialize(f), ps, name = :linear_convection)
    @variables u(..)
    @parameters t x v
    Dt = Differential(t)
    Dx = Differential(x)

    # 1D PDE and boundary conditions
    eq = Dt(u(t, x)) ~ v * Dx(u(t, x))

    bcs = [
        u(0, x) ~ f(x),
        u(t, 1.0) ~ 0.0,
    ]
    # Space and time domains
    domains = [
        t ∈ Interval(0.0, 2 / ps[1]),
        x ∈ Interval(0.0, 1.0),
    ]

    # Analytic solution
    u_exact = [u(t, x) ~ windowupper(f(x + v * t), x + v * t)]

    tags = ["1D", "Dirichlet", "Linear", "Advection"]

    # PDE system
    lin_conv = PDESystem(
        eq, bcs, domains, [t, x], [u(t, x)], [v => ps[1]],
        analytic = u_exact, analytic_func = analytic_funcs(u_exact, [v => ps[1]]), metadata = tags, name = name, eval_module = @__MODULE__
    )

    return lin_conv
end

function windowupper(f, x, domain = (0.0, 1.0))
    return ifelse(x <= domain[2], ifelse(x >= domain[1], f, 0.0), 0.0)
end

# sinusoidal input
convsin = linear_convection_dirichlet2(x -> sin(2pi * x), [1], :ddconvsin)
push!(convsin.metadata, "Sinusoidal")
push!(all_systems, convsin)

convsin = linear_convection_dirichlet2(x -> sin(2pi * x), [0.5], :ddconvsin2)
push!(convsin.metadata, "Sinusoidal")
push!(all_systems, convsin)

#cosine input
convcos = linear_convection_dirichlet2(x -> cos(2pi * x), [0.7], :ddconvcos)
push!(convcos.metadata, "Sinusoidal")
push!(all_systems, convcos)

# triangular input
convtri = linear_convection_dirichlet2(
    x -> 1.0 - abs(x - floor(x + 0.5)), [0.1],
    :ddconvtri
)
push!(convtri.metadata, "Triangular")
push!(all_systems, convtri)

# square wave
sq = f = (x) -> ifelse(x - floor(x) < 0.5, 1.0, -1.0)

convsquare = linear_convection_dirichlet2(f, [3.1], :ddconvsquare)
push!(convsquare.metadata, "Square")
push!(convsquare.metadata, "Discontinuous")
push!(all_systems, convsquare)

"""
# Linear Convection Equation with Dirichlet Boundary Conditions 3

1D linear convection equation with Dirichlet boundary conditions. the left boundary is time dependent.

This equation models the flow of a substance, where the substance is moving at a constant velocity.

v must be positive.

It can take any initial condition profile, as long as it is windowed over the domain.

```math
\\frac{\\partial u}{\\partial t} + v \\frac{\\partial u}{\\partial x} = 0
```

"""
function linear_convection_dirichlet3(@nospecialize(f), @nospecialize(h), ps, name = :linear_convection)
    @variables u(..)
    @parameters t x v
    Dt = Differential(t)
    Dx = Differential(x)

    # 1D PDE and boundary conditions
    eq = Dt(u(t, x)) ~ -v * Dx(u(t, x))

    bcs = [
        u(0, x) ~ f(x),
        u(t, 0.0) ~ h(t),
    ]
    # Space and time domains
    domains = [
        t ∈ Interval(0.0, 10.0),
        x ∈ Interval(0.0, 1.0),
    ]

    # Analytic solution
    u_exact = [u(t, x) ~ ifelse(x > v * t, f(x - v * t), h(t - x / v))]

    tags = ["1D", "Dirichlet", "Linear", "Advection"]

    # PDE system
    lin_conv = PDESystem(
        eq, bcs, domains, [t, x], [u(t, x)], [v => ps[1]],
        analytic = u_exact, analytic_func = analytic_funcs(u_exact, [v => ps[1]]), metadata = tags, name = name, eval_module = @__MODULE__
    )

    return lin_conv
end

funcs = [x -> x, x -> x^2, x -> x^3, sinpi, cospi, x -> 1.0 - abs(x - floor(x + 0.5)), sq]
# Deterministic velocities in (0, 1): the k-th term of the golden-ratio low-discrepancy sequence.
velocity_sample(k) = mod(k * 0.6180339887498949, 1.0)
function add_systems!(all_systems, funcs, sysconstructor, name)
    i = 0
    k = 0
    rand_v() = velocity_sample(k += 1)
    for f in funcs
        for h in funcs
            conv = sysconstructor(f, h, [rand_v()], Symbol(name, i))
            push!(all_systems, conv)
            i += 1
            conv = sysconstructor(f, x -> -2 * h(x), [2 * rand_v()], Symbol(name, i))
            push!(all_systems, conv)
            i += 1
            conv = sysconstructor(x -> -10 * f(x), h, [rand_v()], Symbol(name, i))
            push!(all_systems, conv)
            i += 1
            conv = sysconstructor(
                x -> -6 * f(x), x -> -5 * h(x), [rand_v()],
                Symbol(name, i)
            )
            push!(all_systems, conv)
            i += 1
        end
    end
    return
end

add_systems!(all_systems, funcs, linear_convection_dirichlet3, "funcconv")

"""
# Linear Convection Equation with Dirichlet Boundary Conditions 4

1D linear convection equation with Dirichlet boundary conditions. the left boundary is time dependent.

This equation models the flow of a substance, where the substance is moving at a constant velocity.

v must be positive.

It can take any initial condition profile, as long as it is windowed over the domain.

```math
\\frac{\\partial u}{\\partial t} - v \\frac{\\partial u}{\\partial x} = 0
```

"""
function linear_convection_dirichlet4(@nospecialize(f), @nospecialize(h), ps, name = :linear_convection)
    @variables u(..)
    @parameters t x v
    Dt = Differential(t)
    Dx = Differential(x)

    # 1D PDE and boundary conditions
    eq = Dt(u(t, x)) ~ v * Dx(u(t, x))

    bcs = [
        u(0, x) ~ f(x),
        u(t, 1.0) ~ h(t),
    ]
    # Space and time domains
    domains = [
        t ∈ Interval(0.0, 10.0),
        x ∈ Interval(0.0, 1.0),
    ]

    # Analytic solution
    u_exact = [u(t, x) ~ ifelse(v * t <= 1 - x, f(x + v * t), h(t - (1 - x) / v))]

    tags = ["1D", "Dirichlet", "Linear", "Advection"]

    # PDE system
    lin_conv = PDESystem(
        eq, bcs, domains, [t, x], [u(t, x)], [v => ps[1]],
        analytic = u_exact, analytic_func = analytic_funcs(u_exact, [v => ps[1]]), metadata = tags, name = name, eval_module = @__MODULE__
    )

    return lin_conv
end

add_systems!(all_systems, funcs, linear_convection_dirichlet4, "funcconvneg")

# Fixed-point BigInt arithmetic (value = n / 2^p) for the γL > 1 series, whose terms of size e^{γL}
# cancel to O(1). It uses only public BigInt operations, so it neither reads nor sets the global
# BigFloat precision, which is process-wide on Julia 1.10.
function fixed(x, p)
    m, e = frexp(Float64(x))
    n = BigInt(ldexp(m, 53))
    return p + e - 53 >= 0 ? n << (p + e - 53) : n >> -(p + e - 53)
end

function fixedexp(x, p)
    m = max(ndigits(abs(x); base = 2) - p + 16, 0)  # reduce below 2^-16, square back m times
    r = x >> m
    term = total = BigInt(1) << p
    j = 0
    while term != 0
        term = div((term * r) >> p, j += 1)
        total += term
    end
    for _ in 1:m
        total = (total * total) >> p
    end
    return total
end

function fixedsincos(x, p)
    sn = cs = BigInt(0)
    term = BigInt(1) << p
    j = 0
    while term != 0
        j % 4 == 0 ? (cs += term) : j % 4 == 1 ? (sn += term) : j % 4 == 2 ? (cs -= term) : (sn -= term)
        term = div((term * x) >> p, j += 1)
    end
    return sn, cs
end

function fixedpi(p)  # Machin: 16 atan(1/5) - 4 atan(1/239)
    function ataninv(n)
        x = (BigInt(1) << p) ÷ n
        total = x
        for k in 3:2:p
            x = x ÷ n^2
            x == 0 && break
            total += (k % 4 == 1 ? 1 : -1) * (x ÷ k)
        end
        return total
    end
    return 16 * ataninv(5) - 4 * ataninv(239)
end

function tofloat(total, p)
    shift = max(ndigits(abs(total); base = 2) - 64, 0)
    return ldexp(Float64(total >> shift), shift - p)
end

# steady + transient of the convection_diffusion solution (see there) for γ > 0, in fixed point
# with 128 + ⌈3γL⌉ bits. The solution is scale invariant, u(L, k, γ, t, z) = u(1, k t / L², γL, 1, z / L),
# so it is evaluated in those dimensionless variables, which keeps every operand well inside the fixed-point
# range whatever the units. The series is summed with the recurrences
# e^{-k t μₙ²} = e^{-k t μ₁²n²} and sin(nθ) = 2cos(θ) sin((n-1)θ) - sin((n-2)θ).
function convdiff_fixed(L, k, γ, t, z, nterms)
    L, k, γ, t, z = Float64.((L, k, γ, t, z))
    γL = γ * L
    p = 128 + ceil(Int, 3γL)
    one_ = BigInt(1) << p
    mul(a, b) = (a * b) >> p
    quo(a, b) = div(a << p, b)
    γₚ, zₚ = fixed.((γL, z / L), p)
    steady = quo(one_ - fixedexp(-2mul(γₚ, zₚ), p), one_ - fixedexp(-2γₚ, p))
    # No terms are needed once e^{-k t μ₁²} has underflowed (k t / L² can overflow Float64).
    nterms == 0 && return tofloat(steady, p)
    kt = fixed((k / L) * (t / L), p)
    μ₁ = fixedpi(p)
    sinθ, cosθ = fixedsincos(mul(μ₁, zₚ), p)
    γ² = mul(γₚ, γₚ)
    decay = fixedexp(-mul(kt, mul(μ₁, μ₁)), p)  # e^{-k t μ₁²}
    q, ratio, step = one_, decay, mul(decay, decay)
    sₙ₋₁, sₙ = BigInt(0), sinθ
    series = BigInt(0)
    for n in 1:nterms
        q = mul(q, ratio)
        q == 0 && break
        ratio = mul(ratio, step)
        μ = n * μ₁
        term = mul(quo(2μ, γ² + mul(μ, μ)), mul(q, sₙ))
        series += iseven(n) ? term : -term
        sₙ₋₁, sₙ = sₙ, mul(2cosθ, sₙ) - sₙ₋₁
    end
    transient = mul(mul(fixedexp(mul(γₚ, one_ - zₚ), p), fixedexp(-mul(kt, γ²), p)), series)
    return tofloat(steady + transient, p)
end

"""
# Convection Diffusion Equation in 1D

1D convection diffusion equation with Dirichlet boundary conditions.

This equation models the flow of a substance, where the substance is moving at a constant velocity and diffusing in a medium.

It is initialized with a zero profile, and the boundary conditions are set to 1 at the right boundary and 0 at the left boundary.

```math
\\frac{\\partial u}{\\partial t} = \\kappa \\frac{\\partial^2 u}{\\partial z^2} + v \\frac{\\partial u}{\\partial z} +
```

The analytic solution sums at most 50000 sine-series terms and throws an `ArgumentError` naming the minimum supported `t` when more would be needed (about `t ≥ 1.6e-7` for `convdiff1` and `1.6e-5` for `convdiff3`).

Reference Solution found here: https://www.12000.org/my_notes/diffusion_convection_PDE/diffusion_convection_PDE.htm
Author of reference solution: Nasser M. Abbasi

"""
function convection_diffusion(L, ps, name = :convection_diffusion)
    @variables f(..)
    @parameters z, t, k, v
    Dt = Differential(t)
    Dz = Differential(z)
    Dzz = Differential(z)^2

    # 1D PDE and boundary conditions
    eq = Dt(f(t, z)) ~ k * Dzz(f(t, z)) + v * Dz(f(t, z))

    f_0(z) = ifelse(z == L, 1.0, 0.0)

    bcs = [
        f(0, z) ~ f_0(z),
        f(t, 0) ~ 0.0, f(t, L) ~ 1.0,
    ]
    # Space and time domains
    domains = [
        t ∈ Interval(0.0, 30.0),
        z ∈ Interval(0.0, L),
    ]

    # Analytic/reference solution. With γ = v/2k and μₙ = nπ/L, f = fₛ + w where
    # fₛ = expm1(-2γz)/expm1(-2γL) is the steady state and
    # w = Σₙ 2μₙ(-1)ⁿ e^{γ(L-z) - k(γ²+μₙ²)t} sin(μₙz) / (L(γ²+μₙ²))
    # solves the homogeneous problem with initial data -fₛ.
    maxiters = 50_000
    # Any real length is evaluated as a Float64, so no BigFloat or Rational arithmetic is involved.
    Lf = Float64(L)

    # The solution depends only on γL, kt/L² and z/L, so everything below is evaluated in the
    # dimensionless variables γ̂ = γL, τ = kt/L² and ξ = z/L, which cannot overflow or underflow with the units.
    function steady(γ̂, ξ)
        # Rewritten for γ̂ < 0 so no exponential exceeds 1.
        return γ̂ < 0 ? exp(-2γ̂ * (ξ - 1)) * expm1(2γ̂ * ξ) / expm1(2γ̂) :
            γ̂ == 0 ? ξ : expm1(-2γ̂ * ξ) / expm1(-2γ̂)
    end

    # The terms are bounded by e^{γ̂(1-ξ) - τ(nπ)²}, so truncate where that is below e^{-40}.
    function seriesterms(k, t, z, γ̂)
        reach = 40 + max(γ̂ * (1 - z / Lf), 0)
        nterms = sqrt(reach / ((k / Lf) * (t / Lf))) / π
        nterms <= maxiters || throw(
            ArgumentError(
                "convection_diffusion analytic solution needs ≈$(round(nterms)) series terms at " *
                    "t = $t, z = $z but is limited to $maxiters; " *
                    "use t ≥ $(Lf / k * (Lf * reach / (π^2 * Float64(maxiters)^2)))"
            )
        )
        return ceil(Int, nterms)
    end

    function transient(τ, γ̂, ξ, nterms)
        return sum(1:nterms; init = 0.0) do n
            μ = n * π
            2μ * (-1)^n * exp(γ̂ * (1 - ξ) - (γ̂^2 + μ^2) * τ) * sin(μ * ξ) / (γ̂^2 + μ^2)
        end
    end

    function u(ps, t, z)
        t == 0 && return f_0(z)
        k, v, t, z = Float64.((ps[1], ps[2], t, z))
        # The boundary values are prescribed; no series is needed for them.
        z == 0 && return 0.0
        z == Lf && return 1.0
        γ̂ = (v / k) * (Lf / 2)
        nterms = seriesterms(k, t, z, γ̂)
        # For γ̂ > 1 the terms are of size e^{γ̂} while the sum is O(1), so
        # carry enough extra bits to survive the cancellation.
        γ̂ > 1 && return convdiff_fixed(1.0, 1.0, γ̂, (k / Lf) * (t / Lf), z / Lf, nterms)
        return steady(γ̂, z / Lf) + transient((k / Lf) * (t / Lf), γ̂, z / Lf, nterms)
    end

    ref = [f(t, z) => u]

    tags = ["1D", "Dirichlet", "Linear", "Advection", "Diffusion", "Monotonic"]

    # PDE system
    convdiff = PDESystem(
        eq, bcs, domains, [t, z], [f(t, z)],
        [k => ps[1], v => ps[2]], analytic_func = ref, metadata = tags,
        name = name
    )

    return convdiff
end

# L = 1.0, k = 0.01, v = 1.0
convdiff1 = convection_diffusion(1.0, [0.01, 1.0], :convdiff1)
push!(all_systems, convdiff1)

# L = 5.0, k = 1.0, v = -1.0
convdiff2 = convection_diffusion(5.0, [1.0, -1.0], :convdiff2)
push!(all_systems, convdiff2)

# L = 10.0, k = 0.01, v = -3.0
convdiff3 = convection_diffusion(10.0, [0.01, -3.0], :convdiff3)
push!(all_systems, convdiff3)

# L = 10.0, k = 0.5, v = 3.0
convdiff4 = convection_diffusion(10.0, [0.5, 3.0], :convdiff4)
push!(all_systems, convdiff4)

"""
# Transport Equation in 1D

1D transport equation without boundary conditions

This equation models the flow of a substance, where the substance is moving at a constant velocity.

it is initialized with a sinusoid, and has a sinusoidal source term.

```math
\\frac{\\partial u}{\\partial t} + v 2\\frac{\\partial u}{\\partial z} = \\sin(z)
```
"""
function trans_sin()
    @variables u(..)
    @parameters z, t
    Dt = Differential(t)
    Dz = Differential(z)

    # 1D PDE and boundary conditions
    eq = Dt(u(t, z)) + 2 * Dz(u(t, z)) ~ sin(z)

    u_exact(t, z) = sin(z - 2t) + 0.5 * cos(z - 2t) - 0.5 * cos(z)

    bcs = [
        u(0, z) ~ u_exact(0, z),
        u(t, 0) ~ u_exact(t, 0),
        u(t, 2π) ~ u_exact(t, 2π),
    ]

    # Space and time domains

    domains = [
        t ∈ Interval(0.0, 1.0),
        z ∈ Interval(0.0, 2π),
    ]

    # Analytic/reference solution
    ref = [u(t, z) ~ u_exact(t, z)]

    tags = ["1D", "Transport", "Linear", "Sinusoidal", "Inhomogeneous", "Advection"]

    # PDESystem

    @named trans_sin = PDESystem(
        eq, bcs, domains, [t, z], [u(t, z)], analytic = ref,
        metadata = tags, eval_module = @__MODULE__
    )

    return trans_sin
end

push!(all_systems, trans_sin())
