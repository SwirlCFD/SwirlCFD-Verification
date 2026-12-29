# The rising bubbles of Hysing et al. (2009): julia --project=. validation/rising_bubble/rising_bubble.jl [Nmax]
# runs both cases on N × 2N cells for N = 64, 128, ... up to Nmax (256 by default), from rest to
# t = 3, with a phase field, a volume fraction and a conservative level set, prints the benchmark's
# quantities against those of the FEATFLOW groups' finest meshes, which it downloads into data/ on
# its first run, and of Aland & Voigt's (2012) Model 3, for case 2 over t ≤ 2 too, and plots the
# centre of mass, the rise velocity and the circularity against TP2D's in output/rising_bubble_1.png
# and _2.png. With the argument dgsem, the phase field on the DGSEM's K × 2K elements of degree 4 for
# K = 12, 24 and 48, the interface that of N = 64, 128 and 256 cells.
using SwirlCFD, Plots, Printf
import Downloads
include(joinpath(@__DIR__, "helpers.jl"))
include(joinpath(@__DIR__, "..", "runs.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "output")

function download_data(dir = DATA)
    has_data(dir) && return
    mkpath(dir)
    println("Downloading the benchmark's time series from the FEATFLOW site into $dir")
    for f in data_files()
        path = joinpath(dir, f.file)
        isfile(path) && continue
        Downloads.download(f.url, path * ".part")
        mv(path * ".part", path)
    end
end

# A run's series, its steps and the time it took; `interface` is phase, vof or levelset.
bubble(case, interface, N) = stored("rising_bubble", case, interface, N) do
    t = @elapsed r = run_bubble(case, N; vof = interface == :vof, level_set = interface == :levelset)
    (; r.series, r.s.iters, t)
end

row(name, b, second) = @printf("  %-14s %7.4f %6.3f   %7.4f %6.3f   %s   %7.4f\n", name, b.c_min, b.t_c, b.v1, b.t_v1,
                               second ? @sprintf("%7.4f %6.3f", b.v2, b.t_v2) : " "^14, b.yc)

function study(Nmax = 256)
    Ns = [N for N in (64, 128, 256, 512) if N <= Nmax]
    only_named_runs(bubble, [(case, i, N) for case in (1, 2) for i in (:phase, :vof, :levelset) for N in Ns])
    download_data()
    mkpath(OUT)
    for case in (1, 2)
        second = case == 2
        println("\nCase $case: ε = 2h, M = 1e-5, RK3-CN at its default step to t = 3")
        println("  ", rpad("", 14), "  c_min    t       v_max    t     ", second ? " v_max,2   t    " : " "^16, "  y_c(3)")
        refs = [(f.group, read_series(joinpath(DATA, f.file))) for f in data_files() if f.case == case]
        for (name, s) in refs
            row(name, benchmark(s; second_peak = second), second)
        end
        case == 1 && row("Aland & Voigt", merge(ALAND_VOIGT.case1, (v2 = NaN, t_v2 = NaN)), false)
        early = Any[(name, early_benchmark(s)) for (name, s) in refs]
        case == 2 && push!(early, ("Aland & Voigt", ALAND_VOIGT.case2))
        p = plot(layout = (3, 1), size = (700, 900), legend = :bottomright)
        tp = refs[1][2]
        for (k, (q, label)) in enumerate(((:yc, "centre of mass"), (:vc, "rise velocity"), (:circ, "circularity")))
            plot!(p[k], tp.t, getproperty(tp, q); label = "TP2D", color = :black, lw = 2, ylabel = label)
        end
        for (interface, prefix, ls) in ((:phase, "", :solid), (:vof, "VOF, ", :dash), (:levelset, "LS, ", :dot))
            for N in Ns
                r = bubble(case, interface, N)
                name = "$(prefix)N = $N"
                row(name, benchmark(r.series; second_peak = second), second)
                push!(early, (name, early_benchmark(r.series)))
                @printf("  %-14s %d steps, %.0f s\n", "", r.iters, r.t)
                for (k, q) in enumerate((:yc, :vc, :circ))
                    plot!(p[k], r.series.t, getproperty(r.series, q); label = name, ls)
                end
            end
        end
        if second
            println("\n  Case 2 over t ≤ 2:  c(2)    v_max    t      y_c(2)")
            for (name, b) in early
                @printf("  %-14s    %7.4f  %7.4f %6.3f   %7.4f\n", name, b.c2, b.v, b.t_v, b.yc2)
            end
        end
        xlabel!(p[3], "t")
        savefig(p, joinpath(OUT, "rising_bubble_$case.png"))
    end
end

dgsem_bubble(case, N) = stored("rising_bubble_dgsem", case, N) do
    r = run_bubble(case, N; d = DGSEM(3N ÷ 16, 3N ÷ 8, 4))
    (; r.series, r.s.iters)
end

function dgsem_study()
    Ns = (64, 128, 256)
    only_named_runs(dgsem_bubble, [(case, N) for case in (1, 2) for N in Ns])
    download_data()
    for case in (1, 2)
        second = case == 2
        println("\nCase $case on the DGSEM(K, 2K, 4): M = 1e-5, RK3-CN at its default step to t = 3")
        println("  ", rpad("", 14), "  c_min    t       v_max    t     ", second ? " v_max,2   t    " : " "^16, "  y_c(3)")
        f = first(f for f in data_files() if f.case == case)
        tp = read_series(joinpath(DATA, f.file))
        row(f.group, benchmark(tp; second_peak = second), second)
        early = Any[(f.group, early_benchmark(tp))]
        for N in Ns
            r = dgsem_bubble(case, N)
            row("K = $(3N ÷ 16)", benchmark(r.series; second_peak = second), second)
            push!(early, ("K = $(3N ÷ 16)", early_benchmark(r.series)))
            @printf("  %-14s ε = 2/%d, %d steps\n", "", N, r.iters)
        end
        if second
            println("\n  Case 2 over t ≤ 2:  c(2)    v_max    t      y_c(2)")
            for (name, b) in early
                @printf("  %-14s    %7.4f  %7.4f %6.3f   %7.4f\n", name, b.c2, b.v, b.t_v, b.yc2)
            end
        end
    end
end

"dgsem" in ARGS ? dgsem_study() : study(isempty(ARGS) ? 256 : parse(Int, ARGS[1]))
