# Large-eddy simulation of the channel

Fully developed turbulent flow between two parallel walls at Re_τ = 178.12, by MAC2 in 3D with the
models of large-eddy simulation, against the direct numerical simulation (DNS) of Moser, Kim &
Mansour (1999) at the same Re_τ.

`TurbulentChannel3D(Re_τ = 178.12)` puts the walls at y = 0 and y = 2, so the half height is δ = 1,
in the box 2π × 2 × π, periodic along x (the flow's direction) and z. A body force f = (1, 0, 0)
stands for the mean pressure gradient, so once the flow is statistically steady the walls' mean
shear stress is u_τ² = 1: lengths are in δ, velocities in u_τ, times in δ/u_τ, and ν = 1/Re_τ. The
flow starts from the 1/7 power law at the bulk velocity of the log law, 15.40, with a perturbation
whose largest speed is about 3.6: the curl of a vector potential that vanishes at the walls with
its normal derivative, a sum of six waves along x and z, which sets off the turbulence.

## Reference data

The DNS's profiles of U⁺ and k⁺ at 24 points from y⁺ = 0.48 to the centreline are those of the
turbulent channel example, [../turbulent_channel/data/moser_kim_mansour_retau180.csv](../turbulent_channel/data/moser_kim_mansour_retau180.csv),
from `chan180.means` and `chan180.reystress` at
[turbulence.oden.utexas.edu](https://turbulence.oden.utexas.edu). Its bulk velocity, U_b⁺ = 15.679,
comes from the trapezoid rule over all 65 points of its mean profile, and its centreline velocity
is U_c⁺ = 18.301. Between its points [helpers.jl](helpers.jl) interpolates linearly in ln y⁺.

## Runs

[les_channel.jl](les_channel.jl) runs each model by RK3-CN to t = 200 δ/u_τ and averages from
t = 50 on, in time and over the planes along the walls, the two halves of the channel folded onto
one. The cells are clustered toward the walls (`ClusteredSpacing(2.0)`): the first centres lie at
y⁺ = 0.59, six of them below y⁺ = 10, and Δy⁺ = 15.4 at the centreline. On 32 × 48 × 32 cells,
Δx⁺ = 35 and Δz⁺ = 17.5, with dt = 0.005:

| model | U_b⁺ | | U_c⁺ | | τ_w | max \|ΔU⁺\| | max \|Δk⁺\| | k⁺ peak | at y⁺ |
|---|---|---|---|---|---|---|---|---|---|
| none | 15.080 | −3.8% | 17.436 | −4.7% | 1.000 | 4.7% | 19% | 4.50 | 12.4 |
| `Smagorinsky(constant = 0.1)` | 14.704 | −6.2% | 17.460 | −4.6% | 0.639 | 37% | 48% | 3.60 | 28.7 |
| `WALE()` | 16.988 | +8.4% | 19.519 | +6.7% | 1.000 | 10.7% | 30% | 5.37 | 15.6 |
| `Vreman()` | 17.127 | +9.2% | 19.690 | +7.6% | 0.996 | 11.7% | 27% | 5.15 | 15.6 |
| `DynamicSmagorinsky(average = (:x, :z))` | 17.515 | +11.7% | 20.086 | +9.8% | 1.000 | 14.5% | 37% | 5.60 | 15.6 |
| DNS | 15.679 | | 18.301 | | 1 | | | 4.105 | 15.3 |

τ_w is the walls' mean viscous shear stress, ν dU/dy at the wall; max |ΔU⁺| is the largest
deviation of U⁺ from the DNS's, relative to it, over the DNS's points, and max |Δk⁺| that of k⁺
relative to the DNS's peak. Every run stays turbulent: after a dip in the first 5 δ/u_τ the walls'
shear stress is back at its mean by t = 25, and the means of U_b over t = 50 to 100, 100 to 150
and 150 to 200 agree to within 1.2%.

- WALE, Vreman's model and the dynamic model put U_b 8% to 12% above the DNS's and the peak of
  k⁺ 25% to 36% above it, at its height; without a model U_b is 3.8% below and the peak 10% above.
  With these three, as without a model, the viscous stress carries the walls' whole shear stress,
  τ_w within 0.4% of 1.
- Smagorinsky's model, whose eddy viscosity does not vanish at the walls, carries 36% of their
  shear stress there (τ_w = 0.64 is the rest); it damps the turbulence next to the walls, the peak
  of k⁺ falling to 3.60 and moving out to y⁺ = 29.

[les_channel.jl](les_channel.jl) `fine dynamic none` runs the dynamic model and no model on
64 × 48 × 64 cells, the cells halved along x and z, Δx⁺ = 17.5 and Δz⁺ = 8.7, with dt = 0.004:

| model | U_b⁺ | | U_c⁺ | | τ_w | max \|ΔU⁺\| | max \|Δk⁺\| | k⁺ peak | at y⁺ |
|---|---|---|---|---|---|---|---|---|---|
| none | 15.502 | −1.1% | 18.020 | −1.5% | 1.000 | 1.6% | 2.9% | 4.03 | 15.6 |
| `DynamicSmagorinsky(average = (:x, :z))` | 16.818 | +7.3% | 19.353 | +5.7% | 0.999 | 9.5% | 19% | 4.85 | 15.6 |
| DNS | 15.679 | | 18.301 | | 1 | | | 4.105 | 15.3 |

- Halving the cells along x and z cuts the errors without a model three- to fivefold, U_b's from
  3.8% to 1.1% below the DNS's and the peak of k⁺'s from 10% above to 1.9% below, and with the
  dynamic model by a third to a half, U_b's from 11.7% to 7.3% above and the peak's from 36% to 18%
  above. On both grids the dynamic model errs more than no model.
- With the dynamic model U_b's mean over t = 50 to 100 is 0.4% above that over t = 100 to 200,
  which is 7.1% above the DNS's; without a model its means over the three windows of 50 δ/u_τ agree
  to 0.4%.
