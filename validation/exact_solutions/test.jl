# CI check of the flows with exact solutions, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/exact_solutions/test.jl. The full study is convergence.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# The steady Couette flow is linear in y, which second differences and the ghost cells reproduce.
@testset "MAC2 reproduces the steady Couette flow" begin
    pb = CouetteFlow(A = 0.0, U = 1.5, L = 2.0)
    for ts in (RK3CN(), AB2())
        s = simulate(pb, MAC2(16, 8), ts; tend = 1.0)
        @test ICFD.velocity_error(s.discretization, s.state, pb, s.t) < 1e-13
        @test ICFD.pressure_error(s.discretization, s.state, pb, s.t) == 0
    end
end

# The periodic channel's discrete steady state is the parabola raised by U(h/H)²: the ghost-cell
# no-slip condition puts the mean of the parabola's values half a cell either side of the wall at
# zero, not the value on it.
@testset "MAC2's periodic Poiseuille flow is the parabola raised by U(h/H)²" begin
    r = convergence(flow("Poiseuille, periodic"), (8, 16, 32))
    @test all(isapprox.(r.eu, [1 / n^2 for n in r.ns]; rtol = 1e-6))
    @test all(iszero, r.ep)
end

# The free-slip walls of the vortex on [0, π]² are mirror planes of the periodic vortex on
# [0, 2π]²: the box on n x n cells is the periodic box's quarter on 2n x 2n, with a limiter too.
@testset "free-slip walls are mirror planes of the periodic Taylor–Green vortex" begin
    n = 8
    for (ts, scheme) in ((RK3CN(), Central()), (AB2(), Central()), (RK3CN(), VanLeer()), (AB2(), Koren()))
        a = simulate(TaylorGreenVortex(), MAC2(n; scheme), ts; tend = 0.5, dt = 5e-3)
        b = simulate(TaylorGreenVortex(periodic = true), MAC2(2n; scheme), ts; tend = 0.5, dt = 5e-3)
        (U, V), (Ub, Vb) = ICFD.velocity(a.state), ICFD.velocity(b.state)
        P, Pb = ICFD.pressure(a.state), ICFD.pressure(b.state)
        @test maximum(abs, U[1:n+1, 2:n+1] .- Ub[1:n+1, 2:n+1]) < 1e-12
        @test maximum(abs, V[2:n+1, 1:n+1] .- Vb[2:n+1, 1:n+1]) < 1e-12
        @test maximum(abs, P .- Pb[1:n, 1:n]) < 1e-12
    end
end

# The smallest orders accepted from n = 16 to 64 in the velocity, the pressure and, where an inflow
# meets another side, the pressure away from the corners (README: at the corners it is first
# order). Without p the pressure must come out exactly zero, as it is.
const BOUNDS = Dict("Taylor–Green, free-slip walls" => (u = 1.95, p = 1.9),     # observed 1.99, 2.00; 1.98, 1.99
                    "Taylor–Green, periodic" => (u = 1.95, p = 1.85),            # 1.97, 1.99; 1.90, 1.98
                    "Couette" => (u = 1.95,),                                    # 1.99, 2.00
                    "Poiseuille, periodic" => (u = 1.99,),                       # 2.00, 2.00
                    "Poiseuille, inflow and outflow" => (u = 1.8, p = 0.95, away = 1.85),   # 1.84, 1.93; 1.09, 1.05; 1.91, 1.98
                    "Kovasznay, Re = 40" => (u = 1.85, p = 0.6, away = 1.5),     # 1.92, 1.91; 0.68, 0.88; 1.58, 1.83
                    "Stokes' second problem" => (u = 1.95,))                     # 2.04, 2.01

# With an inflow on every side the limiter's pressure away from the corners comes closer than central
# convection's (4.88e-3 at n = 32), where going upwind next to the inflow left it at 5.87e-2.
@testset "a limiter keeps its accuracy next to an inflow" begin
    r = convergence(flow("Kovasznay, Re = 40"), (16, 32); scheme = VanLeer())
    @test r.ea[2] < 2e-3 && r.order_u[1] > 1.55                      # observed 1.35e-3, 1.63
end

@testset "MAC2 converges at second order to each exact solution" begin
    @test Set(keys(BOUNDS)) == Set(f.name for f in FLOWS)
    for f in FLOWS
        b, r = BOUNDS[f.name], convergence(f, (16, 32, 64))
        @testset "$(f.name)" begin
            @test all(>(b.u), r.order_u)
            if haskey(b, :p)
                @test all(>(b.p), r.order_p)
            else
                @test all(iszero, r.ep)
            end
            @test haskey(b, :away) == has_inflow(f.pb)
            haskey(b, :away) && @test all(>(b.away), r.order_a)
        end
    end
end

# The DGSEM of degree 3, in the same steps: the smallest orders accepted (it converges at order
# p + 1 = 4 or faster) from the resolutions ns, n = 8 and 16 for the vortices, which are not in the
# asymptotic range before. The Poiseuille flows are polynomials of degree 2 that it reproduces to
# rounding, and without p the pressure is zero to rounding.
const DG_BOUNDS = Dict("Taylor–Green, free-slip walls" => (ns = (8, 16), u = 4.6, p = 4.3),   # observed 4.92; 4.94
                       "Taylor–Green, periodic" => (ns = (8, 16), u = 4.7, p = 5.2),          # 5.02; 5.55
                       "Couette" => (ns = (4, 8), u = 4.7),                                   # 4.95
                       "Poiseuille, periodic" => (ns = (4, 8),),
                       "Poiseuille, inflow and outflow" => (ns = (4, 8),),
                       "Kovasznay, Re = 40" => (ns = (4, 8), u = 3.9, p = 3.6, away = 4.2),   # 4.14; 3.92; 4.50
                       "Stokes' second problem" => (ns = (4, 8), u = 3.3))                    # 3.50

@testset "the DGSEM of degree 3 converges at order 4 to each exact solution" begin
    @test Set(keys(DG_BOUNDS)) == Set(f.name for f in FLOWS)
    for f in FLOWS
        b = DG_BOUNDS[f.name]
        r = convergence(f, b.ns; make = (nx, ny) -> DGSEM(nx, ny, 3))
        @testset "$(f.name)" begin
            haskey(b, :u) ? (@test all(>(b.u), r.order_u)) : (@test all(<(1e-13), r.eu))
            haskey(b, :p) ? (@test all(>(b.p), r.order_p)) : (@test all(<(1e-11), r.ep))
            haskey(b, :away) && @test all(>(b.away), r.order_a)
        end
    end
end
