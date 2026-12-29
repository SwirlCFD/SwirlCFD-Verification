# The first Hopf bifurcation of the lid-driven square cavity: julia --project=.
# validation/cavity_hopf/cavity_hopf.jl [nmax] finds where MAC2's steady flow loses its stability on
# N × N cells, N = 256 and 512 (nmax = 256 for the first only). On each grid it runs RK3-CN at its
# default step at two Reynolds numbers below the bifurcation, the first from the coarser grid's run
# at it (the 128 × 128 cells' steady flow to start with) and the second from the first's end,
# measures the rate σ at which the oscillation decays and its angular frequency ω at the probes over
# each run's last third, and extends them linearly in Re to σ = 0: the critical Reynolds number and
# the frequency there, against the literature's. It plots the oscillation's maxima at the first
# probe in output/cavity_hopf.png.
using SwirlCFD, Plots, Printf
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "helpers.jl"))
include(joinpath(@__DIR__, "..", "runs.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "output")
const RUN = 600.0                                     # each run's length
const PAIRS = Dict(256 => (8000, 8150), 512 => (8000, 8060))

# The run on N × N cells at Re and the time it took: from the end of the one at the pair's first Re,
# or, if it is that one, of the coarser grid's at it, or on 128 × 128 cells from rest.
cavity(N, Re) = stored("cavity_hopf", N, Re) do
    from = N == 128 ? nothing : Re == PAIRS[N][1] ? cavity(N ÷ 2, 8000).state : cavity(N, PAIRS[N][1]).state
    s = @elapsed r = run_cavity(Re, N; tend = N == 128 ? 1500.0 : RUN, from)
    (; r..., s)
end

function study(nmax = 512)
    ns = [n for n in (256, 512) if n <= nmax]
    only_named_runs(cavity, [(128, 8000); [(N, Re) for N in ns for Re in PAIRS[N]]])
    @printf("The steady flow at Re = 8000 on 128 × 128 cells, from rest to t = 1500 (%.0f s)\n", cavity(128, 8000).s)
    p = plot(xlabel = "t", ylabel = "maxima of ∂²u/∂t² at (0.0625, 0.0625)", yscale = :log10, legend = :topright,
             size = (900, 500))
    println("\nThe oscillation over each run's last third, σ and ω the means of the three probes'")
    @printf("  %-6s %6s %10s %8s   %-32s %s\n", "N", "Re", "σ", "ω", "the probes' σ", "steps")
    crit = map(ns) do N
        m = map(PAIRS[N]) do Re
            r = cavity(N, Re)
            os = [oscillation(r.t, u; ta = 2RUN / 3) for u in r.u]
            σ, ω = sum(o -> o.σ, os) / 3, sum(o -> o.ω, os) / 3
            @printf("  %-6d %6d %+10.6f %8.4f   %-32s %d (%.0f s)\n", N, Re, σ, ω,
                    join((@sprintf("%+.6f", o.σ) for o in os), " "), r.steps, r.s)
            o = oscillation(r.t, r.u[1])
            plot!(p, o.t, o.d, label = "N = $N, Re = $Re")
            (Re = Re, σ = σ, ω = ω)
        end
        a, b = m
        s = a.σ / (a.σ - b.σ)                                 # where σ vanishes, in shares of the way from a to b
        (N = N, Re = a.Re + s * (b.Re - a.Re), ω = a.ω + s * (b.ω - a.ω))
    end
    println("\nThe bifurcation, where σ, linear in Re through the two runs', vanishes:")
    for c in crit
        @printf("  N = %-5d Re_c = %7.1f  ω_c = %.4f\n", c.N, c.Re, c.ω)
    end
    if length(crit) >= 2                                      # the finest two, at second order
        a, b = crit[end-1], crit[end]
        @printf("  extrapolated  Re_c = %7.1f  ω_c = %.4f\n", b.Re + (b.Re - a.Re) / 3, b.ω + (b.ω - a.ω) / 3)
    end
    println("  King et al. (2026): Re_c ≈ 8015, ω_c = 2.83; Auteri, Parolini & Quartapelle (2002): Re_c in [8017.6, 8018.8]")
    mkpath(OUT)
    savefig(p, joinpath(OUT, "cavity_hopf.png"))
    println("\nPlot: output/cavity_hopf.png")
end

study(isempty(ARGS) ? 512 : parse(Int, ARGS[1]))
