# The turbulent channel on the DGSEM with Spalart & Allmaras's (1992) model, against the DNS of Moser,
# Kim & Mansour (1999) and Lee & Moser (2015) and against MAC2 (low_re.jl). At Re_τ = 392 it runs
# 1 × K elements of degree 5 clustered at the walls, K = 6, 8, 12 and 16, and at the other Re_τ
# K = 12, and prints the bulk velocity against the DNS's, the centreline velocity, the largest
# deviation of U⁺ from the DNS at its points and the walls' stress.
#   julia --project=. validation/turbulent_channel/dgsem.jl
using Printf
include(joinpath(@__DIR__, "helpers.jl"))
include(joinpath(@__DIR__, "..", "dgsem.jl"))

function study()
    @printf("%8s %4s %6s %8s %8s %8s %8s %8s %10s %10s\n", "Re_τ", "K", "y⁺_1", "U_b⁺", "DNS", "Δ", "U_c⁺", "DNS",
            "max|ΔU⁺|/U⁺", "|τ_w − 1|")
    for (case, Ks) in zip(LOW_RE_DNS, ((12,), (6, 8, 12, 16), (12,), (12,)))
        ref = reference(case.file)
        for K in Ks
            st = dgsem_run(case.Re_τ, K, 5).state
            pb = TurbulentChannel(Re_τ = case.Re_τ, L = 0.2, model = SpalartAllmaras())
            u(y) = dgsem_velocity(st, y)
            Ub, dev = dgsem_bulk(st), maximum(abs(u(yd) / U - 1) for (yd, U) in zip(ref.yd, ref.U))
            τ = maximum(maximum(abs.(wall_shear_stress(st, pb, side) .- 1)) for side in (:south, :north))
            @printf("%8.2f %4d %6.3f %8.3f %8.3f %+7.2f%% %8.3f %8.3f %9.2f%%  %s\n", case.Re_τ, K, case.Re_τ * st.mesh.y.x[2],
                    Ub, case.Ub, 100(Ub / case.Ub - 1), u(1.0), ref.U[end], 100dev, τ < 1e-6 ? "< 1e-6" : @sprintf("%.1e", τ))
            flush(stdout)
        end
    end
end

study()
