# Helpers for the turbulent channel, shared by the studies (channel.jl with wall functions, low_re.jl
# with the models that resolve the viscous sublayer) and the CI check (test.jl): the DNS profiles, Dean's
# correlation, the log law, and a run's profiles and bulk velocity.
using SwirlCFD
include(joinpath(@__DIR__, "..", "common.jl"))

const SCFD = SwirlCFD
const DATA = joinpath(@__DIR__, "data")

# Lee & Moser's (2015) runs: their Re_τ, their bulk velocity U_b⁺ = U_b/u_τ (1/u_τ, as U_b = 1 in
# their units) and the file of their mean profile.
const DNS = ((Re_τ = 1000.512, Ub = 1 / 5.00256e-2, file = "lee_moser_retau1000.csv"),
             (Re_τ = 1994.756, Ub = 1 / 4.58794e-2, file = "lee_moser_retau2000.csv"),
             (Re_τ = 5185.897, Ub = 1 / 4.14872e-2, file = "lee_moser_retau5200.csv"))

# The DNS at low Re_τ, for the low-Reynolds-number models: Moser, Kim & Mansour's (1999) three runs
# and Lee & Moser's (2015) at Re_τ ≈ 550, with their Re_τ, bulk velocity U_b⁺ and the file of their
# profiles of U⁺ and k⁺. Lee & Moser's U_b⁺ is 1/u_τ as above; Moser, Kim & Mansour's comes from the
# trapezoid rule over all the points of their mean profile, chan*.means (65 points at Re_τ = 178 and
# 129 at the others, from the wall to the centreline).
const LOW_RE_DNS = ((Re_τ = 178.12, Ub = 15.67873, source = "Moser, Kim & Mansour (1999)", file = "moser_kim_mansour_retau180.csv"),
                    (Re_τ = 392.24, Ub = 17.54475, source = "Moser, Kim & Mansour (1999)", file = "moser_kim_mansour_retau395.csv"),
                    (Re_τ = 543.496, Ub = 1 / 5.43496e-2, source = "Lee & Moser (2015)", file = "lee_moser_retau550.csv"),
                    (Re_τ = 587.19, Ub = 18.65393, source = "Moser, Kim & Mansour (1999)", file = "moser_kim_mansour_retau590.csv"))

# A DNS profile: y/δ, y⁺ and U⁺ at its points, from the wall to the centreline, and k⁺ if the file
# has it.
function reference(file)
    cols = read_columns(joinpath(DATA, file))
    yd, yp, U = cols
    return length(cols) > 3 ? (; yd, yp, U, k = cols[4]) : (; yd, yp, U)
end

# U⁺ of the DNS at y⁺, linear in ln y⁺ between its points (exact along a log law).
dns_velocity(ref, yp) = interp1(log.(ref.yp), ref.U, log(yp))

# The bulk velocity U_b⁺ from Dean's (1978) correlation of the skin friction, C_f = 0.073 Re_m^(-1/4),
# with Re_m = 2U_b δ/ν = 2U_b⁺ Re_τ and C_f = 2τ_w/U_b² = 2/U_b⁺²: U_b⁺^(7/4) = (2/0.073) (2Re_τ)^(1/4).
dean_bulk(Re_τ) = (2 / 0.073 * (2Re_τ)^0.25)^(4 / 7)

# The log law the wall functions take, u⁺ = ln(E y⁺)/κ.
log_law(yp; κ = 0.41, E = 9.8) = log(E * yp) / κ

# u and k at the cell centres, averaged along the channel (they are uniform along it), with their
# heights; k is nothing for a model without it (Spalart–Allmaras).
function profile(st)
    g = st.grid
    y = [SCFD.cell_at(g.yaxis, j) for j in 2:g.Ny+1]
    u = [sum(@view st.U[2:end, j]) / g.Nx for j in 2:g.Ny+1]
    k = haskey(st.T, :k) ? [sum(@view st.T.k[2:end-1, j]) / g.Nx for j in 2:g.Ny+1] : nothing
    return (; y, u, k)
end

# A profile f of a run with a low-Reynolds-number model at height y in the lower half: linear between
# the cell centres, and between the wall, where u and k vanish, and the first centre.
at_height(y, f, yq) = interp1([0.0; y], [0.0; f], yq)

# u at the centreline y = 1, from the even parabola through the two cells nearest it (the profile is
# symmetric about it).
function centreline(y, u)
    n = length(y) ÷ 2
    a1, a2 = 1 - y[n], 1 - y[n-1]
    return (a2^2 * u[n] - a1^2 * u[n-1]) / (a2^2 - a1^2)
end

# The bulk velocity, the mean of u over the channel's height 2.
function bulk(st)
    g = st.grid
    return sum(sum(@view st.U[2:end, j]) / g.Nx * SCFD.width(g.yaxis, j) for j in 2:g.Ny+1) / 2
end

# A run on 4 × Ny cells to a steady state: the cells are 2/Ny high, so the centres of those next to
# the walls lie at y⁺ = Re_τ/Ny.
channel_run(Re_τ, Ny; tol = 1e-8) = simulate(TurbulentChannel(Re_τ = Re_τ), MAC2(4, Ny), RK3CN(); tol, maxit = 4_000_000)

# A run with a model that resolves the viscous sublayer on 4 × Ny cells clustered at the walls, ClusteredSpacing(2.5),
# whose first centres lie at y⁺ = 0.0674 Re_τ/Ny, to a steady state. The flow is uniform along the
# channel, so its length, 4, only sets the time step that convection along it allows: dt = 0.05.
low_re_run(model, Re_τ, Ny; tol = 1e-8) =
    simulate(TurbulentChannel(; Re_τ, L = 4.0, model), MAC2(4, Ny; y = ClusteredSpacing(2.5)), RK3CN(); dt = 0.05, tol,
             maxit = 400_000)

# A run of the DGSEM with a turbulence model, Spalart–Allmaras by default, on 1 × K elements of degree p clustered at the walls, to a
# steady state. The flow is uniform along the channel, so one element along it is enough where it is
# short: one as long as the channel is high lets a wave along it grow.
dgsem_run(Re_τ, K, p; model = SpalartAllmaras(), spacing = 2.0, tol = 1e-6) =
    simulate(TurbulentChannel(; Re_τ, L = 0.2, model), DGSEM(1, K, p; y = ClusteredSpacing(spacing)),
             RK3CN(); tol, maxit = 4_000_000)

# u at height y from its polynomials, and its mean over the height by the elements' quadrature.
dgsem_velocity(st, y) = sum(SCFD.line_weights(st.mesh.y, y) .* @view st.U[1, :])
dgsem_bulk(st) = sum(st.mesh.y.ω .* @view st.U[1, :]) / 2

# The largest k of its polynomials over the half of the channel at y = 0, on a fine grid of heights, and
# its height.
function dgsem_k_peak(st)
    ys = range(0, 1, length = 4001)
    ks = [sum(SCFD.line_weights(st.mesh.y, y) .* @view st.T.k[1, :]) for y in ys]
    i = argmax(ks)
    return ks[i], ys[i]
end
