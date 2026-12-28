# The first Hopf bifurcation of the lid-driven square cavity from the eigenvalues of the flow linearized
# about the steady one: julia --project=examples examples/cavity_hopf/linear_stability.jl [N] finds
# MAC2's steady flow on N × N cells (256 if not given) by steady_state, from Re = 1000 up to the two
# Reynolds numbers of cavity_hopf.jl's runs, the least stable oscillating mode at each by leading_modes,
# and from there, by the secant method, the critical Reynolds number, where its growth rate vanishes.
using SwirlCFD, Printf
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "helpers.jl"))

function stability(N = 256; Re = N < 512 ? (8000.0, 8150.0) : (8000.0, 8060.0))
    d, state, t0 = MAC2(N), nothing, time()
    println("The steady flow on $N × $N cells")
    for r in (1000.0, 2500.0, 5000.0, 6500.0)                      # only on the way: a loose tolerance
        s = steady_state(LidDrivenCavity(Re = r), d; from = state, tol = 1e-4, krylov = 1000)
        @printf("  Re = %-7.1f %3d iterations, %5d steps, residual %.1e (%.0f s)\n", r, s.iters, s.steps, s.residual, time() - t0)
        flush(stdout)
        state = s.state
    end
    println("\nThe least stable oscillating mode")
    @printf("  %-8s %10s %8s %10s\n", "Re", "σ", "ω", "residual")
    c = critical_reynolds(Re...; from = state) do r, from
        m = oscillating_mode(d, r, from)
        @printf("  %-8.1f %+10.6f %8.4f %10.1e (%.0f s)\n", m.Re, m.σ, m.ω, m.residual, time() - t0)
        flush(stdout)
        m
    end
    @printf("\n  Re_c = %.1f  ω_c = %.4f\n", c.Re, c.ω)
end

abspath(PROGRAM_FILE) == @__FILE__() && stability((parse(Int, a) for a in ARGS)...)
