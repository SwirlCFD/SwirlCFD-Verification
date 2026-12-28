using IncompressibleCFD
import Printf: @printf

# Stability margin of AB2's default steps (ab2_limit, src/mac/stepsize.jl) on the cavity: the
# largest multiple of the limit, without its safety factor, at which a run from an impulsive start
# stays finite and still decays (residual < 0.05 at t = T). MAC4 takes 0.6 of MAC2's central step, and
# its margin is over that. The arguments, if any, name the schemes to run (central, limiters, blend,
# mac4, cavity3d), so that they can run side by side; each takes a few minutes. (Superbee at Re = 10⁴
# is left out: on 32 × 32 cells its flow does not settle with any step or time scheme.)
const ICFD = IncompressibleCFD
const CASES = [("central",  Central(),  [(32, 30.0), (32, 100.0), (32, 300.0), (32, 1000.0), (64, 100.0), (64, 300.0), (64, 1000.0)]),
               ("limiters", VanLeer(),  [(32, 30.0), (32, 100.0), (32, 300.0), (32, 1000.0), (32, 1e4), (64, 100.0), (64, 1000.0)]),
               ("limiters", Minmod(),   [(32, 100.0), (32, 1000.0), (32, 1e4)]),
               ("limiters", Superbee(), [(32, 100.0), (32, 1000.0)]),
               ("blend",    Blend(0.5), [(32, 100.0), (32, 1000.0), (32, 1e4)]),
               ("blend",    Blend(1.0), [(32, 100.0), (32, 1000.0)])]

limit(d, pb) = ICFD.stable_dt(d, pb, AB2()) / ICFD.AB2_SAFETY

function margin(d, pb, T; ladder = (0.7, 0.85, 1.0, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0, 4.0))
    best = 0.0
    for m in ladder
        ok = try
            simulate(pb, d, AB2(); dt = m * limit(d, pb), tend = T).residual < 0.05
        catch err
            err isa ErrorException || rethrow()
            false                                # diverged
        end
        ok || break
        best = m
    end
    return best
end

function report(name, d, pb, N, Re)
    @printf("%-16s N = %-4d Re = %-6g limit %.2e  stable up to %.2f of it\n", name, N, Re, limit(d, pb), margin(d, pb, Re >= 1000 ? 30.0 : 20.0))
    flush(stdout)
end

wanted(part) = isempty(ARGS) || part in ARGS
for (part, scheme, runs) in CASES, (N, Re) in runs
    wanted(part) && report("MAC2 $(nameof(typeof(scheme)))", MAC2(N; scheme), LidDrivenCavity(; Re), N, Re)
end
for (N, Re) in ((32, 100.0), (32, 1000.0))
    wanted("mac4") && report("MAC4", MAC4(N), LidDrivenCavity(; Re), N, Re)
end
for Re in (100.0, 1000.0)
    wanted("cavity3d") && report("MAC2 in 3D", MAC2(16), LidDrivenCavity3D(; Re), 16, Re)
end
