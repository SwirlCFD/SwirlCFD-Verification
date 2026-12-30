# Orders of accuracy and stability

Against the manufactured solution in [src/problems.jl](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/src/problems.jl) (no-slip on every wall,
exact velocity and pressure known), MAC2 with central convection converges at second order in
velocity and pressure:

| N | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| max velocity error | 3.49e-2 | 8.86e-3 | 2.23e-3 | 5.58e-4 |
| order | – | 1.98 | 1.99 | 2.00 |
| max pressure error | 2.27e-1 | 5.26e-2 | 1.28e-2 | 3.18e-3 |
| order | – | 2.11 | 2.04 | 2.01 |

With its forcing varying in time, the time schemes keep their orders (N = 16, steps up to each
scheme's default): Euler 1.05, AB2 2.00, RK3 3.04, RK3-CN 2.55. RK3-CN is second order, but on
these steps the third-order part of its error, from RK3, still outweighs the second-order part,
which shows on 32 × 32 cells, whose steps are half as large (2.02). A temporal-convergence study on
the cavity, with the lid ramped up smoothly, confirms each time integrator's formal order in `dt`:
Euler is 1st order, AB2 2nd, RK3 3rd and RK3-CN 2nd. At `dt = 0.004` RK3's velocity error is 150
times smaller than AB2's:

![Temporal order](../figures/temporal_order.png)

## The pressure in time

The pressure a (sub)step finds, as the multiplier that makes its velocity
solenoidal, balances its explicit terms, which stand for their mean over it, so it stands for the
pressure's mean over it: a second-order approximation of the pressure at the time the explicit terms
are centred at (halfway through the step for AB2, at 5/6 of it for RK3 and RK3-CN, at its start for
Euler), and only a first-order one at the step's end, whatever the scheme, as Sanderse & Koren
(2012) show for explicit Runge–Kutta methods. So after every step `simulate` leaves in the state the
pressure extrapolated to the step's end from the last two steps' (MAC2's bodies' forces with it),
and starts each step from the scheme's own, which leaves the velocity as it was, bit for bit. With
the forcing varying in time as above, the state's pressure converges at second order with AB2, RK3
and RK3-CN (2.00, 2.01 and 2.01) and at first order with Euler, as its velocity does (1.05);
likewise on MAC4, the DGSEM and stretched cells, and with buoyancy and a variable viscosity or
density (orders 1.96 to 2.06 on the smallest steps, and 1.05 with Euler), and SwirlCFD's tests check it
with a phase field too. RK3's pressure stays second order, an order below its velocity; a pressure
solve at the step's end, from the velocity there, would give it the velocity's order (Sanderse &
Koren).

## Fourth order (MAC4)

The manufactured solution above is even or odd about every wall and its
pressure has zero normal derivative there, so a wall treatment that is exact only for such fields
(a reflection ghost, say) would pass it unnoticed. `ManufacturedSolution(generic = true)` has no
symmetry about any wall and a nonzero wall-normal pressure gradient. Against it (steady, Re = 10),
MAC4 converges at fourth order in velocity and pressure:

| N | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| MAC4 max velocity error | 6.18e-3 | 3.87e-4 | 2.23e-5 | 1.36e-6 |
| order | – | 4.00 | 4.12 | 4.03 |
| MAC4 max pressure error | 6.58e-2 | 3.75e-3 | 2.33e-4 | 1.44e-5 |
| order | – | 4.13 | 4.01 | 4.01 |
| MAC2 max velocity error | 1.19e-1 | 3.07e-2 | 7.70e-3 | 1.93e-3 |

MAC4 on 16 × 16 cells beats MAC2 on 64 × 64, and on 32 × 32 it is five times more accurate than
MAC2 on 128 × 128. The pressure is fourth order because the divergence closure at the walls is: a
third-order one leaves an O(h³) error in the normal velocity of the wall cells, whose viscous
stress shifts the pressure by O(νh³); with one, the pressure order on the default solution fell to
3.2 between N = 64 and 128. The time schemes keep their orders on MAC4 (Euler 1.05, AB2 2.00,
RK3 3.01, RK3-CN 2.03). An independent check: the slowest decay rate of the discrete Stokes
operator, 52.3447 for the unit square (the buckling eigenvalue of a clamped square plate), comes
out as 52.3342 and 52.3439 at N = 16 and 32, against 51.62 and 52.16 with MAC2.

## Spectral elements (DGSEM)

On the unit square `DGSEM(K, p)` has K × K elements, the
velocity of degree p and the pressure of degree p − 1 ([Adding a discretization](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/docs/pages/adding_a_discretization.md)
describes how it is built). Against the generic manufactured solution (steady, Re = 10) its
velocity converges at order p + 1 or a little faster, and its pressure at p + 1 (errors at K = 32,
orders from K = 16):

| p | 2 | 3 | 4 |
|---|---|---|---|
| max velocity error | 1.31e-3 | 1.66e-5 | 2.81e-7 |
| order | 3.28 | 4.45 | 5.43 |
| max pressure error | 6.73e-3 | 1.53e-4 | 2.15e-6 |
| order | 3.01 | 3.98 | 4.98 |

Raising the degree on 4 × 4 elements, the velocity error falls exponentially, from 9.29e-1 at
p = 2 to 2.98e-6 at p = 8, by a factor growing from 5 to 13 per degree. Each operator applied to
the exact velocity converges as its construction implies (K = 8 to 16, p = 2 to 5): convection's
truncation error at about order p (1.91, 2.76, 3.96, 4.83), the interior-penalty Laplacian's at
about p − 1, better at odd p (0.87, 2.29, 2.93, 4.23), and the implicit viscous solve at p + 1
(2.88, 4.23, 4.84, 6.20). The time schemes keep their orders with time-dependent forcing (steps
up to each scheme's default, K = 4, p = 3): Euler 1.06, AB2 2.00, RK3 3.03; RK3-CN is second order
on K = 8 (1.99), while on K = 4 the third-order part of its error still shows (2.36), as on MAC2's
16 × 16 cells. On the cavity at Re = 1000, 8 × 8 elements of degree 7 (64 nodes a side) match
Botella & Peyret as closely as MAC4 on 64 × 64 cells
([validation/lid_driven_cavity/](../validation/lid_driven_cavity/)).

## Rectangles (MAC2)

On `[0, Lx] × [0, Ly]` the manufactured solution is stretched to fit:
ψ = A S(x/Lx) S(y/Ly), the pressure likewise, and the forcing with them. On 2:1 rectangles in both
orientations, with square cells (n per unit length) and with cells of aspect ratio 2 (n × n),
MAC2 converges at second order (steady, Re = 10; errors at n = 128, orders from n = 64):

| Domain | Cells | max velocity error | order | max pressure error | order |
|---|---|---|---|---|---|
| 2 × 1 | 256 × 128, square | 7.16e-4 | 2.00 | 1.09e-3 | 1.99 |
| 2 × 1 | 128 × 128, 2:1 | 7.27e-4 | 2.00 | 1.63e-3 | 2.00 |
| 1 × 2 | 128 × 256, square | 7.10e-4 | 2.00 | 1.11e-3 | 1.99 |
| 1 × 2 | 128 × 128, 1:2 | 7.27e-4 | 2.00 | 1.63e-3 | 2.00 |

The generic solution converges at the same rates (orders 1.99–2.00). An independent check: the
slowest Stokes decay rate of the 2:1 rectangle, 38.7228 by the Rayleigh–Ritz method (which gives
52.3447 for the unit square), comes out as 38.2248 and 38.5005 on 32 × 16 and 48 × 24 cells and as
38.5929 on 32 × 32, converging at second order. With the walls at rest, exchanging x and y maps
every operator, and whole runs, on `Lx × Ly` to their transposes on `Ly × Lx`, to rounding. On
square grids the generalized kernels repeat the earlier arithmetic bit for bit, so every result
above is unchanged.

On a 2:1 rectangle the steady manufactured flows are stable only at moderate Re: the default one
loses linear stability at Re ≈ 40 in either orientation and the generic one at Re ≈ 17 on 2 × 1
(≈ 19 on 1 × 2), while on the unit square both are stable up to Re = 400 at least. Above the threshold a steady run can settle on another steady
state, with its residual below `tol` and no warning: the generic solution at Re = 20 ends with a
velocity error of 2.5 on 32 × 16 cells, against 0.22 at Re = 10. (The default solution's
symmetric start keeps the unstable mode at rounding level for a while, so unperturbed runs of it
often settle on it up to about Re = 70 anyway.) Hence Re = 10 here.

## Rectangles (DGSEM)

On the same rectangles, with K square elements along the short side and
with K × K elements of aspect ratio 2, the DGSEM converges at order p + 1 or faster (steady generic
solution, Re = 10; max velocity errors at K = 16, orders from K = 8 in brackets):

| Domain | Elements | p = 2 | p = 3 | p = 4 |
|---|---|---|---|---|
| 2 × 1 | 32 × 16, square | 1.02e-2 (3.09) | 2.42e-4 (4.78) | 8.20e-6 (5.00) |
| 2 × 1 | 16 × 16, 2:1 | 1.02e-2 (3.25) | 4.34e-4 (4.20) | 1.03e-5 (6.44) |
| 1 × 2 | 16 × 32, square | 1.01e-2 (3.09) | 2.36e-4 (4.76) | 7.99e-6 (5.01) |
| 1 × 2 | 16 × 16, 1:2 | 1.01e-2 (3.22) | 5.18e-4 (4.01) | 1.29e-5 (6.24) |

The pressure converges at about p + 1 too (orders 2.93–4.06 at p = 2, 3.73–4.25 at p = 3,
4.79–5.05 at p = 4). Runs on 2 × 1 and on 1 × 2 with x and y exchanged are each other's transposes
to rounding under every time scheme. The slowest Stokes decay rate converges to the Rayleigh–Ritz
value with p: on 2 × 1 with 4 × 2 elements its error falls from 1.31e-1 at p = 3 to 7.14e-7 at
p = 7 (with 2 × 2 elements, from 3.22 to 1.01e-5), and on 1 × 2 the errors are the same. On the
unit square the generalized operators repeat the earlier arithmetic bit for bit, so the DGSEM's
results above are unchanged.

## Boundary conditions (MAC2)

Each kind of side is verified on its own by a manufactured flow
that is periodic in the other direction, so that no corner interferes. Its stream function is
ψ = U0 y + A cos t X(x) Y(y), with factors chosen for the sides: zero on a wall, without first
and second derivatives at an outflow. The forcing makes it exact
([test/test_boundary_conditions.jl](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/test/test_boundary_conditions.jl)). With central convection
and RK3-CN, from n = 16 to 64:

| Sides | velocity orders | pressure orders |
|---|---|---|
| an inflow and an outflow, periodic across | 2.03, 2.00 | 1.68, 1.81 (1.88 from n = 64 to 128) |
| a moving no-slip wall and a free-slip wall, periodic across | 1.97, 2.00 | 1.83, 1.92 |

Exchanging x and y gives the same errors to rounding. The tests also check MAC2's operators
directly:

- Its direct pressure and viscous solves invert their operators to rounding under ten combinations
  of sides.
- The projection leaves no divergence. On a grid closed all round, only the net inflow is left,
  spread uniformly.
- On a periodic grid, every operator commutes with translations.
- Under every combination of sides, every operator commutes with the exchange of x and y.
- A time step allocates nothing.

The seven flows with exact solutions in [validation/exact_solutions/](../validation/exact_solutions/)
converge at second order in velocity. They converge at second order in pressure too, except within
a few cells of the corners where an inflow meets another side. There the ghost cells leave an
O(h²) jump in the velocity, which makes the pressure first order. That case's README explains
this, and gives the results with a TVD limiter. With the cavity's walls, the generalized kernels
repeat the earlier arithmetic, so every result above is unchanged bit for bit.

## Boundary conditions (DGSEM)

The same manufactured flows, at p = 3 with RK3-CN in steps of
2.5e-4, from K = 4 to 16 elements a side:

| Sides | velocity orders | pressure orders |
|---|---|---|
| an inflow and an outflow, periodic across | 4.55, 4.97 | 3.44, 3.83 |
| a moving no-slip wall and a free-slip wall, periodic across | 4.40, 4.78 | 4.36, 3.87 |

Exchanging x and y gives the same errors to rounding. The tests check the DGSEM's operators as
they check MAC2's, under the same ten combinations of sides: the viscous solve inverts its
operator, the projection leaves no divergence (on a mesh closed all round, only the net inflow,
spread uniformly), every operator commutes with translations on a periodic mesh and with the
exchange of x and y under every combination, and a time step allocates nothing. Its 1D operators
stay adjoint and exact with every kind of end. The seven flows with exact solutions converge at
order p + 1 in velocity and about p in pressure, both Poiseuille flows to rounding, with no
corner singularity: an inflow enters through the fluxes, without MAC2's slip
([validation/exact_solutions/](../validation/exact_solutions/)). With the cavity's walls the operators
repeat the earlier arithmetic bit for bit, so the DGSEM's results above are unchanged.

## Transported scalars (MAC2)

`manufactured_scalar(pb; diffusivity, sides)` builds a smooth
scalar with no symmetry about any side, carried by a flow whose velocity is exact; its source
makes it exact, and its data on each side are its own (value or outward derivative). From the
exact scalar at t = 0 to t = 0.25 with RK3-CN and κ = 0.02, MAC2 converges at second order through
every kind of side (errors at N = 128, orders from N = 64):

| Flow | Scalar's sides | central | order | van Leer | order |
|---|---|---|---|---|---|
| generic manufactured solution | Dirichlet | 6.08e-4 | 2.00 | 4.44e-4 | 2.36 |
| generic manufactured solution | Neumann on three | 7.97e-4 | 2.00 | 5.77e-4 | 2.10 |
| Poiseuille, inflow and outflow (256 × 128) | Dirichlet in, Neumann out, one of each on the walls | 1.42e-4 | 1.96 | 1.42e-4 | 1.96 |
| Taylor–Green, periodic | periodic | 1.02e-4 | 2.00 | 2.41e-4 | 2.32 |
| Couette, periodic across | Neumann and Dirichlet walls | 3.32e-4 | 2.00 | 2.30e-4 | 2.21 |

The limiters stay second order up to every side, because their far neighbours there are the
ghost cells, which carry the side's condition; the velocity's find theirs beyond a closed side by
continuity, from the side's velocity. With a source varying in time, the time schemes keep their
orders on the scalar (N = 16): Euler 1.05, AB2 2.00, RK3 3.11, RK3-CN 2.00. A front between 0 and
1 carried around the cavity without diffusion stays within [0, 1] to 6e-14 with every limiter and
with upwinding (N = 64, t = 1), where central differences overshoot to −0.41 and 1.8. The tests
also check MAC2's scalar operators directly. The ghosts reproduce linear fields under every
combination of Dirichlet and Neumann sides, and quadratic ones next to Neumann sides. Under all 25
combinations of Dirichlet, Neumann and periodic sides, the fluxes of a solenoidal flow cancel
between cells and carry each side's own value through it, and the implicit diffusion solve
inverts I − c∇² to rounding.

## Buoyancy (MAC2)

`manufactured_buoyancy(pb; diffusivity, sides)` couples such a scalar to the
flow: the scalar pushes it through an oblique buoyancy (β = 2, g = (0.6, −0.8), so that both
velocity components feel it), and the flow's forcing takes away the push of the exact scalar, so
that the exact pair solves the coupled equations. From the exact solution at t = 0 to t = 0.25 with
RK3-CN and κ = 0.02, MAC2 converges at second order in both through every kind of side (errors at
N = 128, orders from N = 64):

| Flow | Scalar's sides | velocity | order | scalar | order |
|---|---|---|---|---|---|
| generic manufactured solution | Dirichlet on two, Neumann on two | 1.95e-3 | 1.99 | 8.05e-4 | 2.00 |
| Poiseuille, inflow and outflow (256 × 128) | Dirichlet in, Neumann out, one of each on the walls | 6.26e-5 | 2.00 | 1.42e-4 | 1.96 |
| Taylor–Green, periodic | periodic | 5.83e-5 | 2.00 | 1.01e-4 | 2.00 |
| Couette, periodic across | Neumann and Dirichlet walls | 3.10e-5 | 2.00 | 3.33e-4 | 2.00 |

At a steady state on the manufactured solution's walls, the pressure converges at second order too
(orders 2.00, 2.03 and 2.01 for the velocity, pressure and scalar from N = 32 to 64), and with a
source varying in time the time schemes keep their orders on the coupled solution (N = 16,
velocity and scalar): Euler 1.05 and 1.05, AB2 2.00 and 2.00, RK3 3.03 and 3.11, RK3-CN 2.44 and
2.00 (its velocity 2.06 on 32 × 32 cells, as above). The force at a face, the mean of the two cells
either side, is exact for a linear scalar, so a layer heated from below stays at rest in its
conduction state: the buoyancy is a gradient there, which the pressure takes up to within 1e-10. The
cases in [validation/](../validation/) validate the coupling against published benchmarks of natural and mixed convection.

## Transported scalars (DGSEM)

The same manufactured scalars, with κ = 0.02, at steady states
with RK3-CN at p = 3, from K = 4 to 8 elements a side (errors at K = 8):

| Flow | Scalar's sides | scalar | order |
|---|---|---|---|
| manufactured solution | Dirichlet | 2.47e-3 | 4.21 |
| manufactured solution | Neumann on three | 2.96e-3 | 3.96 |
| Poiseuille, inflow and outflow (2K × K) | Dirichlet in, Neumann out, Dirichlet walls | 2.71e-4 | 4.04 |
| Couette, periodic across | Neumann and Dirichlet walls | 1.77e-4 | 4.07 |

On the manufactured solution the DGSEM's steady velocity is not exact (9.60e-3 at K = 8), and the
scalar's error follows it; it computes Poiseuille's and Couette's flows to rounding. With a source
varying in time, the time schemes keep their orders on the scalar (4 × 4 elements, 8 × 8 for
RK3-CN): Euler 1.05, AB2 2.00, RK3 3.04, RK3-CN 2.02. The tests also check the DGSEM's scalar
operators directly, under every kind of side. The Laplacian is exact on linear fields, and on a
quadratic one with Neumann data, and the implicit diffusion solve inverts I − c∇² to rounding. The
velocity that carries the scalars is continuous across the faces it crosses and, once projected,
divergence-free at every node (on a mesh closed all round, its divergence is the net inflow,
spread uniformly). Convection keeps a uniform scalar uniform whatever the velocity, carries a
linear field exactly in a uniform flow, and conserves the scalar but for what crosses the sides. A
passive scalar leaves the flow unchanged bit for bit, a time step allocates nothing, and runs with
x and y exchanged are each other's transposes to rounding.

## Buoyancy (DGSEM)

The same coupled manufactured solutions at p = 3, at steady states, from
K = 4 to 8 elements a side (errors at K = 8):

| Flow | Scalar's sides | velocity | order | scalar | order |
|---|---|---|---|---|---|
| manufactured solution | Dirichlet on two, Neumann on two | 9.75e-3 | 3.93 | 2.53e-3 | 3.98 |
| Poiseuille, inflow and outflow (2K × K) | Dirichlet in, Neumann out, Dirichlet walls | 1.34e-6 | 5.96 | 2.71e-4 | 4.04 |
| Couette, periodic across | Neumann and Dirichlet walls | 1.27e-6 | 5.85 | 1.77e-4 | 4.07 |

On the manufactured solution the pressure converges at 3.53 (1.14e-2 at K = 8). On Poiseuille's and
Couette's flows the velocity's error is the scalar's, carried by the buoyancy. With a source varying
in time the time schemes keep their orders on the coupled solution (velocity and scalar): Euler 1.06
and 1.05, AB2 2.00 and 2.00, RK3 3.05 and 3.04, RK3-CN 1.99 and 2.02. The force is exact at the
nodes, where the scalar is, and the pressure, of degree p − 1, takes up the conduction state's
buoyancy exactly, so a layer heated from below stays at rest in it to 3e-16. `wall_gradient` is
exact for a linear scalar on each kind of wall, and its integral over the sides is what the
Laplacian takes from the scalar. They validate the DGSEM's coupling on MAC2's benchmarks.

## Variable viscosity (MAC2)

`manufactured_viscosity(pb; viscosity)` puts a problem with an exact
solution in a fluid of variable viscosity and keeps the solution exact: its forcing gains the
divergence of the extra stress 2(ν_m − ν)S(u) along the solution, ν_m being the model's viscosity
and ν the problem's. By default ν_m = ν(1 + 0.5 sin(2πx/Lx + 0.3) cos(2πy/Ly + 0.7)), which varies
by ±50% and is symmetric about no side. A Carreau fluid (ν₀ = 2ν, ν∞ = 0.2ν, n = 0.5, λ the flow's
time scale) is the other model here; its viscosity falls tenfold with the rate of strain. The runs
go from the exact solution at t = 0 to t = 0.25 with RK3-CN; the flows that change in time take
steps of 5 × 10⁻⁴, so that the spatial error dominates. MAC2 converges at second order in velocity
through every kind of side (errors at N = 128, orders from N = 64):

| Flow | Sides | ν(x, y) | order | Carreau | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 1.74e-3 | 1.99 | 1.96e-3 | 2.03 |
| the same on 2 × 1 (256 × 128) | walls | 3.29e-3 | 2.01 | 3.44e-3 | 2.01 |
| Poiseuille (256 × 128) | inflow, outflow, walls | 6.01e-5 | 1.98 | 5.91e-5 | 1.95 |
| Kovasznay (192 × 256) | inflow on every side | 4.01e-4 | 1.91 | 4.06e-4 | 1.92 |
| Couette | walls, periodic across | 8.20e-6 | 2.00 | 8.10e-6 | 2.00 |
| Taylor–Green | periodic | 1.57e-6 | 2.00 | 3.05e-6 | 3.23 |
| Taylor–Green | free-slip walls | 8.89e-7 | 1.99 | 5.63e-7 | 2.00 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 4.68e-4 | 1.96 | 4.64e-4 | 1.95 |

Kovasznay's order is that of its constant viscosity (1.90), and the periodic Taylor–Green vortex
in the Carreau fluid converges faster than second order on these grids. The pressure converges at
second order too (orders 1.91 to 2.01 from N = 64), except where an inflow meets another side. As
with a constant viscosity, it is first order there (0.98 to 1.05), and second order a quarter of
the shorter side away from every corner (1.88 to 2.00). Couette's and Stokes' flows shear along a
single direction, so the Carreau fluid's viscosity varies only across them and their pressure
stays zero to rounding. Couette's needs the small step: at the default one, which shrinks with the
cells, its pressure's order falls to 1.12 from N = 64 to 128. At a steady state on the
manufactured solution's walls, the pressure converges at second order with both viscosities
(orders 2.05 from N = 32 to 64). With a viscosity that varies in time as well, the time schemes
keep their orders (N = 16): Euler 1.05, AB2 2.00, RK3 3.04, RK3-CN 2.30 (2.05 on 32 × 32 cells, as
above).

The tests also check MAC2's stress directly. Where ν is constant, it equals ν∇²u on a projected
velocity to rounding, at every unknown face but those on an outflow, under the ten combinations of
sides. A simple shear has the same viscosity everywhere whatever the fluid, at every cell and node,
walls and corners included, and stays exact. A constant model reaches the Newtonian steady state,
and a step allocates nothing.

## Variable viscosity (DGSEM)

The DGSEM takes the velocity's gradients with central fluxes
between elements and the sides' data at Dirichlet ends (BR1), the model's viscosity and the
stresses at its nodes, and their divergence with central fluxes again, adding a penalty on the
jumps whose coefficient, in each direction, is the mean of ν either side. Where ν is constant the
stress is the DGSEM's interior-penalty Laplacian times ν, plus ν∇(∇·u). The same runs at p = 3,
from K = 4 to 16 elements a side (errors at K = 16, orders from K = 8):

| Flow | Sides | ν(x, y) | order | Carreau | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 3.67e-3 | 4.44 | 3.84e-3 | 4.23 |
| the same on 2 × 1 (32 × 16) | walls | 2.10e-3 | 4.54 | 2.86e-3 | 4.41 |
| Poiseuille (32 × 16) | inflow, outflow, walls | 1.72e-6 | 4.74 | 1.86e-6 | 5.07 |
| Kovasznay (24 × 32) | inflow on every side | 5.00e-5 | 4.20 | 2.11e-4 | 3.21 |
| Couette | walls, periodic across | 6.64e-7 | 4.89 | 6.29e-8 | 4.91 |
| Taylor–Green | periodic | 4.64e-4 | 4.01 | 5.20e-4 | 3.94 |
| Taylor–Green | free-slip walls | 5.05e-5 | 4.34 | 4.69e-5 | 4.52 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 2.10e-5 | 4.53 | 7.70e-5 | 3.54 |

The Carreau fluid's Kovasznay flow and Stokes layer, whose viscosity falls furthest, are not yet in
their asymptotic range at K = 16: the first converges at 4.33 from K = 16 to 24, and at 5.12 from
K = 8 to 16 with p = 4; the second at 3.86 from K = 16 to 32, and a quarter of the step leaves
its errors unchanged.
The pressure converges at orders 2.46 to 6.58 from K = 8, about p as with a constant viscosity. With
a viscosity that varies in time as well, the time schemes keep their orders in velocity and
pressure (4 × 4 elements, 8 × 8 for RK3-CN): Euler 1.05 and 1.05, AB2 2.00 and 2.01, RK3 3.01 and
2.00, RK3-CN 2.01 and 2.00.

The tests also check the DGSEM's stress directly. Where ν is constant it equals ν times the viscous
term on a shear to rounding. With ν varying by ±50% it is symmetric in the nodes' weights, but next
to an outflow or a free-slip wall, and negative under every kind of side, and its eigenvalues
against RK3-CN's implicit part lie between 0.30 and 1.63, within (0, 2), where the split is stable.
The Carreau fluid's runs with x and y exchanged give the same errors to rounding, and a step
allocates nothing.

## Variable density (MAC2)

`manufactured_density(pb; density, transient)` puts a problem with an
exact solution in a fluid of variable density and keeps the solution exact: its force f becomes
f/ρ + (1 − 1/ρ) Du/Dt, Du/Dt being the acceleration of the exact solution. By default
ρ = 1 + 0.5 sin(2πx/Lx + 0.5 + ωt) cos(2πy/Ly + 0.9), which varies threefold and is symmetric about
no side, at rest (ω = 0) or, with `transient`, travelling along x (ω = 1). The runs are those of
the variable viscosity, and MAC2 converges at second order in velocity through every kind of side
(errors at N = 128, orders from N = 64):

| Flow | Sides | ρ(x, y) | order | ρ(x, y, t) | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 2.97e-3 | 2.00 | 3.10e-3 | 2.00 |
| the same on 2 × 1 (256 × 128) | walls | 4.48e-3 | 2.00 | 4.69e-3 | 2.00 |
| Poiseuille (256 × 128) | inflow, outflow, walls | 5.95e-5 | 1.96 | 5.97e-5 | 1.96 |
| Kovasznay (192 × 256) | inflow on every side | 3.97e-4 | 1.91 | 3.96e-4 | 1.91 |
| Couette | walls, periodic across | 1.05e-5 | 2.00 | 1.05e-5 | 2.00 |
| Taylor–Green | periodic | 5.15e-5 | 2.00 | 5.18e-5 | 2.00 |
| Taylor–Green | free-slip walls | 3.00e-5 | 2.00 | 3.08e-5 | 2.00 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 4.67e-4 | 1.96 | 4.67e-4 | 1.96 |

Kovasznay's order is that of its constant density (1.90). The pressure converges at second order
too (orders 1.94 to 2.01 from N = 64), except where an inflow meets another side, where it is first
order as with a constant density (Poiseuille 1.03, Kovasznay 0.96). Carried by the flow as a
manufactured scalar without diffusion, the density converges at second order along with the velocity
and pressure (orders 1.94, 2.00 and 2.00 from N = 64, on the walls). At a steady state on the walls,
the pressure converges at second order too (2.04 from N = 32 to 64). In time, with the density
travelling (N = 16), Euler is first order (1.06) and AB2 second (2.00). RK3 and RK3-CN fall toward
second order, the order of the pressure term's split: from 2.77 and 2.94 on the largest steps to
2.05 and 2.51 on the smallest. With the density carried by the flow they reach 2.77 and 2.96 in
velocity, and 3.00 and 2.89 in density.

The tests also check the projection and flows that a density cannot disturb. The first projection
of a run, settled, is the projection with the coefficient 1/ρ under the ten combinations of sides.
A uniform density repeats the constant density's flow at ν/ρ, its pressure ρ times as large. A
fluid stratified in height stays at rest under gravity to rounding with every scheme, its pressure
balancing its weight from the first step. A simple shear is exact for any density, and a step
allocates nothing. With a viscosity
that varies too, a Carreau fluid or a steady ν(x, y) each varying tenfold, and ρ from 0.5 to 1.5,
RK3-CN at its default step on 64 × 64 cells comes within 0.3% of RK3's velocity error.

## Variable density (DGSEM)

The DGSEM takes the density at its velocity nodes, where the scalars
are, and splits the pressure term as MAC2 does; its run's first projection is settled by repeating
it, each time with the pressure gradient of the last. The same runs at p = 3 in steps of 5 × 10⁻⁴,
from K = 4 to 16 elements a side (errors at K = 16, orders from K = 8):

| Flow | Sides | ρ(x, y) | order | ρ(x, y, t) | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 3.37e-3 | 4.93 | 3.16e-3 | 5.01 |
| the same on 2 × 1 (32 × 16) | walls | 1.76e-3 | 5.29 | 1.62e-3 | 5.36 |
| Poiseuille (32 × 16) | inflow, outflow, walls | 8.55e-15 | | 4.65e-9 | |
| Kovasznay (24 × 32) | inflow on every side | 5.16e-5 | 4.29 | 5.19e-5 | 4.29 |
| Couette | walls, periodic across | 5.33e-8 | 4.98 | 5.34e-8 | 4.97 |
| Taylor–Green | periodic | 7.15e-4 | 3.80 | 7.20e-4 | 3.80 |
| Taylor–Green | free-slip walls | 8.35e-5 | 4.02 | 8.43e-5 | 4.00 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 8.37e-6 | 4.79 | 8.37e-6 | 4.79 |

Poiseuille's flow is exact in space: with the density at rest the error is rounding, and with it
travelling the error from time alone. The pressure converges at orders 4.24 to 7.26 from K = 8, but
for Kovasznay's 2.76, and Couette's and Stokes' reach the error from time at K = 16 (1e-8 and 1e-6).
Carried by the flow, the density converges at 2.86, the order of the DGSEM's upwind convection of a
scalar without diffusion, along with the velocity and pressure at 4.98 and 5.85 (on the walls). In
time, with the density travelling (4 × 4 elements, 8 × 8 for RK3-CN), the velocity and pressure
converge at Euler 1.06 and 1.05, AB2 2.00 and 2.00, RK3 2.02 and 2.02 and RK3-CN 1.94 and 1.98,
second order being the split's; with the density carried by the flow RK3-CN gives 1.93, 1.99 and
2.83 in density. The tests also check that the settled projection is the one with the coefficient
1/ρ under the ten combinations of sides, after fewer than 62 repetitions, and that a step allocates
nothing. With a Carreau fluid or a steady ν(x, y) and ρ from 0.5 to 1.5, RK3-CN at its default step
on 16 × 16 elements comes within 0.1% of RK3's velocity error.

## Turbulence (MAC2)

`manufactured_turbulence(pb; model)` follows Eça and co-workers' manufactured
solutions for eddy-viscosity models. It adds smooth positive fields k and ε to a problem with an
exact solution, by default the generic manufactured solution on the walls at Re = 100, and sources
that balance their equations along it. The momentum's force loses ∇·[2ν_t S(u)], so the exact
velocity, pressure, k and ε solve the k-ε equations. k and ε take their exact values on the sides,
without wall functions. By default ν_t is about as large as ν and the production an eighth of ε, on
average over the domain. Production near ε would not do: with the sources fixed, the equilibrium of
the k-ε equations at a production rε is a saddle for 0.54 < r < 2.46, the growth of k-ε turbulence
in homogeneous shear, and the discrete solution leaves the exact one (at 0.42 ε/k at r = 1). The
runs therefore go from the exact state to t = 0.5 rather than to a steady state. With RK3-CN at its
default step and k and ε convected by van Leer's limiter, MAC2 converges at second order in all
four (k₀ = 3.06 and ε₀ = 84.0 set the fields' scales; [kepsilon_mms.jl](kepsilon_mms.jl)):

| N | velocity | order | pressure | order | k | order | ε | order |
|---|---|---|---|---|---|---|---|---|
| 16 | 1.230e-1 | | 1.505 | | 6.788e-2 | | 1.258 | |
| 32 | 2.896e-2 | 2.09 | 3.666e-1 | 2.04 | 1.350e-2 | 2.33 | 3.536e-1 | 1.83 |
| 64 | 7.414e-3 | 1.97 | 9.137e-2 | 2.00 | 3.271e-3 | 2.05 | 9.540e-2 | 1.89 |
| 128 | 1.859e-3 | 2.00 | 2.285e-2 | 2.00 | 7.076e-4 | 2.21 | 2.192e-2 | 2.12 |

k and ε lag the flow by a step and are first order in time. The manufactured solution is steady,
though, and their update keeps the discrete steady state whatever the step, so their time error is
only that of the small drift from the exact state toward it, and the spatial error dominates at
every N. With the fluid at rest and the fields uniform, the model is the decay of homogeneous
turbulence, whose exact solution is k = k₀(1 + t/τ)^(−n) with n = 1/(C2 − 1): k and ε follow it at
first order in time (k 0.94 and 0.97 from dt = 0.05 to 0.0125, ε 1.01 and 1.005). The tests also
check the wall functions, which give the log law's shear stress above the viscous sublayer and the
viscous one below it, continuously, and make the production in a wall cell equal to its ε in
equilibrium. They check MAC2's viscosity at the cells, nodes and walls, the corners' ghosts, the
cells next to two walls taking the larger production and ε, and that a step allocates nothing.

With a low-Reynolds-number model, `manufactured_turbulence(; model = ChienKEpsilon())` takes a
channel, by default Poiseuille flow on the unit square at Re = 100, whose k and ε̃ vanish on the
walls as sin²(πy), as k does in a flow (each with a cosine along x). The sources then balance the
model's damping functions and near-wall terms too, Chien's y⁺ taking u_τ from the exact velocity.
MAC2 converges at second order in all four on uniform grids and on grids clustered at the walls
(`ClusteredSpacing(1.5)` along y), from the exact state to t = 0.5 (k₀ = 0.221, ε₀ = 0.44):

| Model, grid | N | velocity | order | pressure | order | k | order | ε̃ | order |
|---|---|---|---|---|---|---|---|---|---|
| Launder–Sharma, uniform | 16 | 2.957e-3 | | 7.675e-5 | | 2.055e-3 | | 2.432e-3 | |
| | 32 | 8.659e-4 | 1.77 | 2.096e-5 | 1.87 | 5.552e-4 | 1.89 | 4.898e-4 | 2.31 |
| | 64 | 2.305e-4 | 1.91 | 5.165e-6 | 2.02 | 1.466e-4 | 1.92 | 1.262e-4 | 1.96 |
| | 128 | 5.934e-5 | 1.96 | 1.270e-6 | 2.02 | 3.726e-5 | 1.98 | 3.386e-5 | 1.90 |
| Launder–Sharma, clustered | 16 | 1.015e-3 | | 8.071e-5 | | 2.471e-3 | | 3.083e-3 | |
| | 32 | 2.900e-4 | 1.81 | 2.487e-5 | 1.70 | 6.961e-4 | 1.83 | 7.516e-4 | 2.04 |
| | 64 | 7.461e-5 | 1.96 | 6.411e-6 | 1.96 | 1.869e-4 | 1.90 | 1.952e-4 | 1.95 |
| | 128 | 1.874e-5 | 1.99 | 1.603e-6 | 2.00 | 4.756e-5 | 1.97 | 5.144e-5 | 1.92 |
| Chien, uniform | 16 | 2.942e-3 | | 2.287e-5 | | 2.030e-3 | | 1.960e-3 | |
| | 32 | 8.637e-4 | 1.77 | 5.998e-6 | 1.93 | 5.391e-4 | 1.91 | 4.698e-4 | 2.06 |
| | 64 | 2.302e-4 | 1.91 | 1.501e-6 | 2.00 | 1.416e-4 | 1.93 | 1.210e-4 | 1.96 |
| | 128 | 5.930e-5 | 1.96 | 3.775e-7 | 1.99 | 3.600e-5 | 1.98 | 3.262e-5 | 1.89 |
| Chien, clustered | 16 | 7.409e-4 | | 2.075e-5 | | 2.346e-3 | | 2.512e-3 | |
| | 32 | 2.064e-4 | 1.84 | 6.072e-6 | 1.77 | 6.570e-4 | 1.84 | 6.813e-4 | 1.88 |
| | 64 | 5.297e-5 | 1.96 | 1.598e-6 | 1.93 | 1.750e-4 | 1.91 | 1.770e-4 | 1.94 |
| | 128 | 1.332e-5 | 1.99 | 4.069e-7 | 1.97 | 4.451e-5 | 1.98 | 4.686e-5 | 1.92 |

That takes ghosts beyond the walls exact for the y² at which k and ε̃ vanish there: the mirror
image would make the diffusive flux through the wall 2νk/Δy instead of zero, an error of order one
in the cells next to the wall, and the first cells' k would settle at about 60% of its value. It
takes Chien's u_τ from the parabola through the three cells nearest the wall too, as a fit through
the wall's own value is only first order. The tests also check the damping functions, the fields'
default conditions, the ghosts at a wall, the implicit diffusion across y against the explicit
differences, Chien's y⁺ in a laminar channel, the models laminarizing in a cavity at Re = 100, and
steps that allocate nothing.

With the k-ω models or Spalart–Allmaras, `manufactured_turbulence(; model = KOmegaSST())` takes the
generic manufactured flow at Re = 100, with smooth positive fields that take their exact values on
the walls (the k-ω models without the wall treatment) and a manufactured wall distance, 0.05 to 0.45
of the side, which SST's blending functions and Spalart–Allmaras's terms read. The k-ω models'
ν_t is about ν (k₀ = 3.06, ω₀ = 306), and Spalart–Allmaras's ν̃₀ = 3ν is TMR's free-stream value,
where its near-wall functions have not vanished. MAC2 converges at second order from the exact
state to t = 0.5 ([komega_sa_mms.jl](komega_sa_mms.jl)):

| Model | N | velocity | order | pressure | order | k or ν̃ | order | ω | order |
|---|---|---|---|---|---|---|---|---|---|
| k-ω | 16 | 1.286e-1 | | 1.523 | | 5.641e-2 | | 5.345 | |
| | 32 | 2.932e-2 | 2.13 | 3.655e-1 | 2.06 | 1.180e-2 | 2.26 | 1.604 | 1.74 |
| | 64 | 7.481e-3 | 1.97 | 9.078e-2 | 2.01 | 2.875e-3 | 2.04 | 3.874e-1 | 2.05 |
| | 128 | 1.873e-3 | 2.00 | 2.272e-2 | 2.00 | 6.507e-4 | 2.14 | 8.075e-2 | 2.26 |
| SST | 16 | 1.283e-1 | | 1.527 | | 4.948e-2 | | 4.879 | |
| | 32 | 2.931e-2 | 2.13 | 3.674e-1 | 2.06 | 1.165e-2 | 2.09 | 1.473 | 1.73 |
| | 64 | 7.474e-3 | 1.97 | 9.130e-2 | 2.01 | 2.719e-3 | 2.10 | 3.497e-1 | 2.07 |
| | 128 | 1.870e-3 | 2.00 | 2.285e-2 | 2.00 | 5.894e-4 | 2.21 | 7.367e-2 | 2.25 |
| Spalart–Allmaras | 16 | 2.757e-1 | | 7.454e-1 | | 4.229e-2 | | | |
| | 32 | 9.163e-2 | 1.59 | 4.060e-1 | 0.88 | 8.349e-3 | 2.34 | | |
| | 64 | 2.358e-2 | 1.96 | 1.144e-1 | 1.83 | 1.921e-3 | 2.12 | | |
| | 128 | 5.883e-3 | 2.00 | 2.869e-2 | 2.00 | 4.638e-4 | 2.05 | | |

The tests also check the models' constants, eddy viscosities and blending functions, the fields'
default conditions, the wall distances to the sides and to solid blocks, ω's sublayer value in the
cells next to the walls, and steps that allocate nothing.

On the same flow the DGSEM converges with Spalart–Allmaras at order p + 1 or faster from 8 to 16
elements a side at p = 3 and 4, and at 2.4 to 2.8 at p = 2 ([dgsem_turbulence_mms.jl](dgsem_turbulence_mms.jl)):

| p | K | velocity | order | pressure | order | ν̃ | order |
|---|---|---|---|---|---|---|---|
| 2 | 4 | 1.531 | | 7.286 | | 1.903e-2 | |
| | 8 | 3.133e-1 | 2.29 | 8.298e-1 | 3.13 | 1.499e-3 | 3.67 |
| | 16 | 5.856e-2 | 2.42 | 1.237e-1 | 2.75 | 2.102e-4 | 2.83 |
| 3 | 4 | 5.603e-1 | | 2.291 | | 2.963e-3 | |
| | 8 | 7.195e-2 | 2.96 | 1.469e-1 | 3.96 | 3.419e-4 | 3.12 |
| | 16 | 2.611e-3 | 4.78 | 2.831e-3 | 5.70 | 1.799e-5 | 4.25 |
| 4 | 4 | 1.304e-1 | | 1.694e-1 | | 3.159e-4 | |
| | 8 | 2.956e-3 | 5.46 | 4.218e-3 | 5.33 | 1.717e-5 | 4.20 |
| | 16 | 7.886e-5 | 5.23 | 7.070e-5 | 5.90 | 2.341e-7 | 6.20 |

With the k-ω models on the same flow, without their wall treatment (the argument `komega`; errors at
K = 16, orders from K = 8):

| Model | p | velocity | order | pressure | order | k | order | ω | order |
|---|---|---|---|---|---|---|---|---|---|
| k-ω | 2 | 3.763e-2 | 2.89 | 1.078e-1 | 2.84 | 1.265e-2 | 3.00 | 1.107 | 3.23 |
| | 3 | 1.669e-3 | 4.89 | 2.274e-3 | 5.77 | 4.935e-4 | 4.09 | 3.704e-2 | 4.20 |
| | 4 | 4.657e-5 | 5.39 | 6.838e-5 | 5.57 | 1.047e-5 | 5.67 | 1.158e-3 | 5.64 |
| SST | 2 | 3.768e-2 | 2.89 | 1.072e-1 | 2.85 | 1.113e-2 | 3.18 | 9.165e-1 | 3.18 |
| | 3 | 1.670e-3 | 4.90 | 2.290e-3 | 5.75 | 5.102e-4 | 4.06 | 1.527e-1 | 1.78 |
| | 4 | 4.661e-5 | 5.39 | 7.389e-5 | 5.50 | 1.783e-4 | 2.30 | 5.648e-2 | 2.01 |

Wilcox's model converges at p + 1 or faster at p = 3 and 4. With SST k and ω do not at the higher
degrees, though the velocity and the pressure do: its blending function F1, the tanh of a fourth
power, falls from 1 to 0.47 within a single element at K = 16, which a polynomial does not follow
yet. With the same constants on both sides of the blend, k and ω converge at 5.8 and 5.6 at p = 4;
the step's length and the model's limiters make no difference.

The k-ε models (the argument `kepsilon`), the standard one without wall functions on the same flow and
the low-Reynolds-number ones on the channel, with ε̃ for ε:

| Model | p | velocity | order | pressure | order | k | order | ε | order |
|---|---|---|---|---|---|---|---|---|---|
| k-ε | 2 | 4.307e-2 | 2.66 | 1.080e-1 | 2.82 | 1.042e-2 | 2.98 | 4.218e-1 | 2.89 |
| | 3 | 1.928e-3 | 4.82 | 2.275e-3 | 5.73 | 4.092e-4 | 4.38 | 1.819e-2 | 4.04 |
| | 4 | 5.612e-5 | 5.26 | 6.805e-5 | 5.56 | 9.620e-6 | 5.79 | 3.417e-4 | 5.46 |
| Launder–Sharma | 2 | 9.761e-6 | 3.95 | 5.555e-7 | 3.60 | 1.124e-4 | 3.41 | 1.600e-4 | 3.29 |
| | 3 | 4.009e-7 | 4.64 | 2.111e-8 | 4.73 | 1.295e-6 | 4.82 | 1.719e-6 | 4.80 |
| | 4 | 1.187e-8 | 5.88 | 7.348e-10 | 5.26 | 2.934e-8 | 5.56 | 4.297e-8 | 5.46 |
| Chien | 2 | 6.728e-6 | 3.19 | 5.175e-7 | 3.59 | 1.111e-4 | 3.41 | 1.597e-4 | 3.23 |
| | 3 | 5.997e-7 | 3.47 | 3.061e-8 | 2.75 | 1.251e-6 | 4.85 | 1.589e-6 | 4.78 |
| | 4 | 3.542e-7 | 1.00 | 1.770e-8 | 1.14 | 2.772e-8 | 5.42 | 4.508e-8 | 5.19 |

Chien's velocity levels off at 3.5e-7, an error of the manufactured force. His y⁺, from the nearest
wall, has a kink at the centreline, and the force takes central differences of the stress across it,
with a step of 1e-3. With a step a tenth as long the error at K = 16 is a tenth, 3.5e-8.

With `buoyancy`, `manufactured_turbulence(; model, buoyancy = Buoyancy(...))` adds a manufactured
scalar c that pushes the flow and diffuses with κ + ν_t/σ_t (the keywords `diffusivity = 0.01` and
`turbulent_prandtl = 0.9`), and its sources balance the buoyancy's production of k, ν_t B, and its
share in ε's or ω's equation, from the exact velocity and c. Every model then takes the channel,
Poiseuille flow at Re = 100, where the buoyancy produces about half as much k as the shear does
(more than twice as much with the low-Reynolds-number models); on the generic flow it produces
less than 1%. With β = 2 and g = (0.6, −0.8), so that C3 varies across the channel, MAC2 converges
at second order in everything from the exact state to t = 0.5 (errors at N = 128, orders from
N = 64; [buoyant_turbulence_mms.jl](buoyant_turbulence_mms.jl)):

| Model | velocity | order | pressure | order | k or ν̃ | order | ε or ω | order | c | order |
|---|---|---|---|---|---|---|---|---|---|---|
| k-ε | 8.486e-5 | 2.01 | 4.784e-5 | 1.99 | 4.843e-5 | 2.09 | 4.998e-5 | 2.13 | 4.018e-4 | 2.00 |
| Launder–Sharma | 1.048e-4 | 2.00 | 6.689e-5 | 1.99 | 3.632e-5 | 2.02 | 4.136e-5 | 1.92 | 4.712e-4 | 2.00 |
| Chien | 1.045e-4 | 2.00 | 6.666e-5 | 1.99 | 3.732e-5 | 2.01 | 4.051e-5 | 1.92 | 4.713e-4 | 2.00 |
| k-ω | 8.187e-5 | 2.00 | 4.987e-5 | 1.99 | 4.221e-5 | 2.12 | 3.034e-3 | 2.25 | 3.952e-4 | 2.00 |
| SST | 8.182e-5 | 2.00 | 4.991e-5 | 1.99 | 4.071e-5 | 2.16 | 3.001e-3 | 2.25 | 3.951e-4 | 2.00 |
| Spalart–Allmaras | 1.021e-4 | 2.00 | 6.470e-5 | 1.99 | 2.160e-6 | 2.37 | | | 4.532e-4 | 2.00 |

The tests also check the turbulent diffusion of a scalar against the Laplacian and a cell computed
by hand, the buoyancy's production and C3 along, across and at 45° to gravity, the cavity's
conducting ends, and that a step with a buoyant scalar in a turbulent flow allocates nothing.
Turbulent runs without scalars and laminar runs with them repeat the earlier arithmetic bit for
bit.

## Phase fields (MAC2)

`manufactured_phase_field(pb)` gives a problem with an exact velocity a
manufactured phase field, built of eigenfunctions of the Laplacian that leave the normal
derivatives of φ and ∇²φ zero on walls, so that ∇⁴φ is exact too, and between 0.61 and 0.96, where
the Cahn–Hilliard equation is stable. Its source balances its transport by the exact velocity, and
the problem's forcing less its capillary force drives the flow. No run settles: MAC2 keeps φ's mean,
which the source, taken at the cells, changes at a rate O(h²). So the runs go from the exact state
to t = 0.5, between walls (the generic transient flow) and across periodic sides (the Taylor–Green
vortex), and MAC2 converges at second order (errors at N = 128, orders from N = 64;
[phase_field_mms.jl](phase_field_mms.jl)):

| Flow | velocity | order | pressure | order | φ | order |
|---|---|---|---|---|---|---|
| between walls (the generic transient flow) | 1.786e-3 | 2.00 | 1.991e-2 | 2.00 | 1.028e-4 | 2.02 |
| across periodic sides (the Taylor–Green vortex) | 1.454e-5 | 2.00 | 3.797e-4 | 2.00 | 1.794e-4 | 2.00 |

The tests also check MAC2's Cahn–Hilliard terms against their limits and its implicit solve against
them, uniform, stretched and periodic, the order in time, that a drop at rest comes to rest to
rounding with the pressure μ₀φ + constant, the default step, and that a step with a phase field
allocates nothing. Runs without a phase field repeat the earlier arithmetic bit for bit.

## Two fluids (MAC2)

`manufactured_phase_field(pb; fluids)` gives the manufactured phase field
two fluids of their own densities and viscosities, here 10 and 1 and 0.05 and 0.005, and keeps the
velocity and pressure exact: its force balances the momentum equation's terms at the exact φ, the
mass flux J·∇u and the viscous stress's 2S(u)·∇μ among them. The runs go from the exact state to
t = 0.5 as above, and MAC2 converges at second order (errors at N = 128, orders from N = 64;
[two_fluids_mms.jl](two_fluids_mms.jl)):

| Flow | velocity | order | pressure | order | φ | order |
|---|---|---|---|---|---|---|
| between walls (the generic transient flow) | 2.132e-3 | 2.00 | 1.653e-1 | 2.01 | 1.204e-4 | 2.03 |
| across periodic sides (the Taylor–Green vortex) | 1.233e-5 | 1.99 | 4.142e-3 | 2.00 | 1.790e-4 | 2.00 |

The tests also check the fluids' density and viscosity against φ, the default step, that the first
projection settled by conjugate gradients agrees with the one repeated until it settles (within
1e-9 of the velocity and the pressure, at 10:1 and 1000:1), that a drop at rest in a fluid ten
times lighter stays at rest to rounding with the pressure μ₀φ + constant, between walls and across
periodic sides, and that a step allocates nothing. Runs without `TwoFluids` repeat the earlier
arithmetic bit for bit, but for those of a variable density, whose first projection the conjugate
gradients now settle: they agree with the repetitions' to rounding (the manufactured density's
velocity after 50 steps on 16 × 16 cells within 3.8e-14 with RK3-CN and 5.7e-13 with AB2, of
velocities up to 0.88 and 3.1).

## Phase fields and two fluids (DGSEM)

On the same flows, from the exact state to t = 0.5, on K × K elements of degree p (errors at K = 16,
orders from K = 8; [phase_field_mms.jl](phase_field_mms.jl) and
[two_fluids_mms.jl](two_fluids_mms.jl) with the argument `dgsem`). With one fluid:

| Flow | p | velocity | order | pressure | order | φ | order |
|---|---|---|---|---|---|---|---|
| between walls | 2 | 5.172e-2 | 2.50 | 1.096e-1 | 2.63 | 8.331e-4 | 2.49 |
| | 3 | 2.349e-3 | 4.86 | 2.523e-3 | 5.81 | 7.102e-6 | 7.57 |
| | 4 | 6.541e-5 | 5.95 | 5.450e-5 | 6.19 | 8.871e-8 | 8.79 |
| across periodic sides | 2 | 5.099e-2 | 1.35 | 1.013e-2 | 1.98 | 6.229e-4 | 4.53 |
| | 3 | 1.658e-3 | 4.27 | 3.006e-4 | 5.17 | 1.996e-5 | 5.66 |
| | 4 | 1.435e-4 | 4.04 | 3.011e-5 | 4.31 | 8.565e-7 | 6.73 |

and with two, of densities 10 and 1 and viscosities 0.05 and 0.005:

| Flow | p | velocity | order | pressure | order | φ | order |
|---|---|---|---|---|---|---|---|
| between walls | 2 | 8.731e-2 | 2.09 | 1.141 | 3.07 | 9.765e-4 | 3.05 |
| | 3 | 4.696e-3 | 4.40 | 5.144e-2 | 4.73 | 3.110e-5 | 5.48 |
| | 4 | 1.321e-4 | 4.94 | 6.370e-4 | 6.44 | 2.484e-7 | 8.38 |
| across periodic sides | 2 | 1.086e-2 | 1.31 | 2.251e-2 | 2.49 | 6.489e-4 | 4.47 |
| | 3 | 5.207e-4 | 3.94 | 9.840e-4 | 3.99 | 2.054e-5 | 5.62 |
| | 4 | 1.977e-5 | 4.61 | 4.453e-5 | 4.47 | 1.474e-6 | 5.96 |

Between walls every order at p = 3 and 4 is p + 1 or more, but for the velocity's 4.94 with two
fluids at p = 4. Across periodic sides, the Taylor–Green vortex at Re = 100, the orders at p = 3 and
4 are 3.94 to 6.73, and at p = 2 the velocity is still short of its rate on these meshes, as it is
without a phase field ([3D (DGSEM)](#3d-dgsem)).

## Volumes of fluid (MAC2)

[test/test_volume_of_fluid.jl](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/test/test_volume_of_fluid.jl). The
geometry is exact: a cell's PLIC area and its inverse, the intercept, agree to 1e-15 at 20 000
random normals and fractions, and the segments' ends lie on the line and on the cell's sides. The
mixed Youngs-centred normal is exact for lines within 26° of an axis, which cross no column's top or
bottom, and for 10 190 of 10 800 lines at 3600 angles, the others within 0.0047. The height
functions' curvature converges at second order on circles of radius 10, 20 and 40 cells, each at 10
random centres: the largest |κR − 1| over the cells that a circle crosses is 9.86e-3, 2.06e-3 and
4.84e-4 (orders 2.26 and 2.09; smaller circles in
[vof_curvature.jl](vof_curvature.jl)). The advection keeps each fluid's volume to
rounding and c within [0, 1]: on Rider & Kothe's single vortex, back within 8.69e-2 and 1.91e-2 of
the circle on 64² and 128² cells, and on a disk carried diagonally across periodic sides, within
6.63e-3 and 2.23e-3 after one period on 32² and 64² cells. A drop at rest comes to rest to rounding
by t = 2, between walls and across periodic sides, with fluids of one density and of two, and its
pressure jump nears σ/R at second order. With two fluids SwirlCFD's tests check the smoothed density and
the harmonic viscosity, and that after five steps of the 1000:1 bubble the velocity is
divergence-free to 1e-12 and a repeated projection moves it by less than 1e-6 of itself. They also
check what a volume fraction refuses, the default step, and that a step allocates nothing with
every time scheme. Runs without a volume fraction repeat the earlier arithmetic bit for bit.

## Conservative level sets (MAC2)

[test/test_level_set.jl](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/test/test_level_set.jl). Across a flat
interface the profile inverted is linear and the 0.5-contour exact, to 1e-16; around a circle of
radius 0.15 the contour is within 1.05e-3, 3.13e-4 and 9.05e-5 on 32², 64² and 128² cells. The
curvature converges at second order on circles of radius 10, 20 and 40 cells, each at 10 random
centres: the largest |κR − 1| over the cells within two of the circle is 3.09e-3, 6.89e-4 and
1.64e-4 (orders 2.17 and 2.07). The advection keeps each fluid's volume to rounding and ψ within
[0, 1]: on the single vortex, back within 1.47e-1 and 4.57e-2 of the circle on 64² and 128² cells,
and on the disk carried across periodic sides, within 6.72e-3 and 4.54e-3 after one period on 32²
and 64² cells. The reinitialization brings the profile of a flat interface twice as wide back to
within 0.0102 of the profile by τ = 16Δ, keeping the volume to rounding. From the profile of a
circle a drop's pressure jump nears σ/R faster than at second order (by 0.0052 and 0.00049 on 32²
and 64² cells), and its currents fall about fourfold, to 5.0e-4 on 64² cells, and decay to 1.3e-6
by t = 2, between walls and across periodic sides. The tests also check the fluids' density and
viscosity, the settled projections, the default step, and that a step allocates nothing with every
time scheme. Runs without a level set, volumes of fluid among them, repeat the earlier arithmetic
bit for bit.

## Immersed bodies (MAC2)

[test/test_bodies.jl](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/test/test_bodies.jl). Around a cylinder of
radius R turning at ω in a fluid that turns rigidly at A far from it, u_θ = Ar + B/r with
B = (ω − A)R² and p = A²r²/2 + 2AB ln r − B²/(2r²) is a steady solution of the Navier–Stokes
equations at any viscosity, neither part of u_θ having a viscous term, and the torque of the fluid
on the cylinder is −4πνB. With the cylinder at the centre of the unit box, R = 0.2, A = 1 and
ν = 0.05, the box's sides taking the exact velocity, MAC2 converges at second order in the velocity
outside the cylinder and in the torque from the forcing points' forces, at rest and turning at
ω = 2 (RK3-CN to the steady state, the torque's error relative;
[turning_cylinder.jl](turning_cylinder.jl)):

| N | velocity, at rest | order | torque | velocity, turning | order | torque |
|---|---|---|---|---|---|---|
| 32 | 3.759e-3 | | +2.00% | 3.770e-3 | | +2.00% |
| 64 | 1.594e-3 | 1.24 | +0.739% | 1.596e-3 | 1.24 | +0.740% |
| 128 | 5.458e-4 | 1.55 | +0.219% | 5.465e-4 | 1.55 | +0.219% |
| 256 | 1.305e-4 | 2.06 | +0.052% | 1.304e-4 | 2.07 | +0.052% |
| 512 | 3.273e-5 | 2.00 | +0.012% | 3.277e-5 | 1.99 | +0.012% |

The pressure in the fluid's cells converges more slowly, at orders from 0.5 to 1.0 (1.12e-3 on 512²
cells), its largest error in the first cells outside the forcing points. The tests also check the
bodies and the problems that carry them (the other features' wrappers keep them), what MAC2 refuses
along with them, that every forcing point lies outside the bodies with a neighbour inside, that a
random field projected is divergence-free to rounding and that a second projection changes nothing,
that at the steady states above the forcing points miss their ties by less than 1e-6, that the
steady state is the same with every time scheme (within 1e-8), and that a step allocates nothing
with every time scheme. Runs without bodies repeat the earlier arithmetic bit for bit.

## Stretched grids (MAC2)

The exact and manufactured flows above run again on three kinds of
stretched cells, and on uniform ones for comparison: clustered toward both ends of each direction
(β = 1.5, from 0.31 to 1.66 times the uniform width on 64 cells), toward the west and the north
(β = 2, from 0.15 to 2.07 times), and laid out by maps, along x a cubic (0.43 to 1.30 times) and
along y a geometric progression (0.32 to 2.28 times), each cell e^(2/N) times as wide as the one
below it. Across a periodic side the widths of the last two jump: 14-fold where the cells cluster
toward the west and north, 7-fold along the geometric progression. The runs are those of the
variable viscosity, with central convection, and MAC2 converges at second order in velocity
through every kind of side (errors at N = 128, orders from N = 64):

| Flow | Sides | uniform | both ends | order | west and north | order | maps | order |
|---|---|---|---|---|---|---|---|---|
| generic manufactured solution | walls | 1.94e-3 | 2.80e-3 | 2.00 | 1.07e-2 | 1.99 | 1.07e-2 | 2.01 |
| the same on 2 × 1 (256 × 128) | walls | 3.06e-3 | 7.23e-3 | 2.00 | 8.46e-3 | 2.01 | 9.10e-3 | 2.09 |
| Poiseuille (256 × 128) | inflow, outflow, walls | 5.95e-5 | 1.69e-5 | 1.99 | 2.53e-4 | 1.94 | 3.12e-4 | 1.93 |
| Kovasznay (192 × 256) | inflow on every side | 3.98e-4 | 4.72e-4 | 1.99 | 1.60e-3 | 1.92 | 1.96e-3 | 1.91 |
| Couette | walls, periodic across | 4.84e-6 | 2.78e-5 | 2.00 | 2.41e-5 | 2.00 | 1.96e-5 | 2.00 |
| Taylor–Green | periodic | 9.99e-7 | 3.20e-4 | 2.00 | 7.02e-4 | 1.96 | 7.32e-4 | 1.84 |
| Taylor–Green | free-slip walls | 2.50e-7 | 6.40e-5 | 1.99 | 1.29e-4 | 2.00 | 1.39e-4 | 1.96 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 4.66e-4 | 6.14e-5 | 2.00 | 1.95e-3 | 1.91 | 4.69e-5 | 2.00 |

The periodic Taylor–Green vortex on the maps nears second order more slowly (1.28, 1.74 and 1.84
from N = 16 on), its cells jumping sevenfold in width across the periodic sides along y. These
smooth flows need no clustering, so the stretched cells are mostly less accurate than uniform ones,
the Taylor–Green vortices most of all: uniform cells repeat their Fourier modes almost exactly.
Where a flow has a layer the cells cluster toward, they gain. Poiseuille's flow between walls is
3.5 times as accurate on cells clustered toward both ends, and Stokes' layer by the oscillating
wall 7.6 times, and 9.9 times on the geometric progression, whose narrowest cells lie at that
wall. The pressure converges at second order too (orders 1.88 to 2.06 from N = 64), except where
an inflow meets another side, where it is first order as on uniform cells (Poiseuille 1.00 to
1.11, Kovasznay 0.88 to 0.95).

On the walls, a transported scalar under Dirichlet and Neumann sides converges at second order
too (orders 2.00 to 2.09 from N = 64), diffused implicitly through the dense lines by RK3-CN or
explicitly by RK3. So does the flow of a fluid with a variable viscosity or density: ν(x, y), the
Carreau fluid, ρ(x, y, t), and the Carreau fluid with ρ(x, y, t) (velocity 1.99 to 2.09, pressure
1.99 to 2.03). At a steady state the pressure converges at second order (1.98 to 2.07 from N = 32
to 64). On cells clustered toward both ends the time schemes keep their orders (N = 16): Euler
1.06, AB2 2.00, RK3 2.99, and RK3-CN 2.47 on the smallest steps (2.76 on the largest).

The TVD limiters compare slopes, each difference over the distance between its points, and take the
value at the face's own place between them, so on a straight profile they are exact however the
widths jump. Where the spacing is smooth they are second order (van Leer and Koren, 1.91 to 2.35
from N = 64). To put a jump on a slope of the periodic Taylor–Green vortex, the geometric progression
begins a quarter of the way along each direction, its sevenfold jump inside the domain:

| Velocity error, n | 16 | 32 | 64 | 128 | order from 64 |
|---|---|---|---|---|---|
| van Leer | 2.01e-2 | 8.92e-3 | 2.85e-3 | 5.85e-4 | 2.28 |
| Koren | 2.03e-2 | 1.14e-2 | 3.89e-3 | 9.38e-4 | 2.05 |
| central | 6.45e-2 | 5.14e-2 | 2.78e-2 | 1.16e-2 | 1.26 |

With the ratios of plain differences, as on uniform cells, van Leer's error on 64 cells is 1.56e-2.
Central convection takes the mean of the two points wherever the face lies between them, which
conserves kinetic energy but costs accuracy at a jump. On the cells clustered toward the west and
north, and on the maps, the vortex's velocity is largest right where the widths jump, across the
periodic sides. There every limiter clips, on any cells, and the velocity converges at 1.64 to
1.75, against 1.84 and 1.96 with central convection.

Clustering pays where a flow has a thin layer. In Stokes' second problem the layer by the
oscillating wall is √(2ν/ω) deep. On N × 2N cells clustered toward that wall (β = 2), the velocity
is 13.6 to 14.9 times as accurate as on uniform cells at Re = 10, where the layer is 0.18 deep, and
30 to 45 times at Re = 100 (0.056), where the uniform cells are still short of second order (1.93
from N = 64). In the lid-driven cavity at Re = 1000, against Botella & Peyret (64 × 64 cells, van
Leer, RK3-CN, cells clustered toward every wall):

| Cells | u error | v error | default dt | steps to the steady state |
|---|---|---|---|---|
| uniform | 2.05e-2 | 2.85e-2 | 1.08e-2 | 9899 |
| β = 1 | 8.23e-3 | 1.17e-2 | 6.11e-3 | 18430 |
| β = 1.5 | 7.39e-3 | 7.80e-3 | 3.38e-3 | 34057 |
| β = 2 | 1.05e-2 | 7.81e-3 | 1.69e-3 | 69560 |

The default step follows the narrowest cells, so the steps grow with β. The tests also check the
stretched kernels directly. Cells of equal width laid out by a map (`MappedSpacing(identity)`) run
the stretched kernels and the dense lines and repeat the uniform runs to rounding, with scalars, a
variable viscosity and density, an outflow and periodic sides. Central convection conserves
kinetic energy to rounding between walls and across periodic sides. Under every combination of
sides, the projection, the implicit viscous step and the scalars' implicit diffusion invert MAC2's
operators to rounding. A simple shear stays exact with every scheme, a fluid stratified in height
stays at rest under gravity, and a step allocates nothing.

## Unequal elements (DGSEM)

The same flows run on the DGSEM of degree 3 with its elements spaced
as MAC2's stretched cells, and on equal elements for comparison, from 4 to 16 elements a side. Each
element has its own Jacobian, and the penalty between neighbours of sizes h₁ and h₂ is
(p + 1)²(1/h₁ + 1/h₂)/2. The velocity converges at about order p + 1 (errors at K = 16, orders from
K = 8; [stretched_mms.jl](stretched_mms.jl) with the argument `dgsem`):

| Flow | Sides | equal | both ends | order | west and north | order | maps | order |
|---|---|---|---|---|---|---|---|---|
| generic manufactured solution | walls | 2.84e-3 | 8.19e-3 | 4.14 | 9.20e-2 | 2.74 | 1.03e-1 | 2.80 |
| the same on 2 × 1 (32 × 16) | walls | 1.41e-3 | 7.63e-3 | 4.08 | 2.12e-2 | 4.10 | 8.18e-2 | 2.76 |
| Poiseuille (32 × 16) | inflow, outflow, walls | 7.49e-15 | 2.89e-15 | — | 5.22e-15 | — | 7.77e-15 | — |
| Kovasznay (24 × 32) | inflow on every side | 5.03e-5 | 1.37e-4 | 4.39 | 1.09e-3 | 4.12 | 1.51e-3 | 3.95 |
| Couette | walls, periodic across | 5.29e-8 | 2.13e-7 | 4.71 | 1.91e-6 | 4.77 | 2.33e-6 | 4.47 |
| Taylor–Green | periodic | 7.03e-4 | 4.71e-3 | 3.10 | 6.36e-3 | 3.30 | 4.52e-3 | 3.45 |
| Taylor–Green | free-slip walls | 8.05e-5 | 1.66e-4 | 4.25 | 1.52e-3 | 2.98 | 1.74e-3 | 2.83 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 8.28e-6 | 2.82e-6 | 4.58 | 2.61e-4 | 4.50 | 7.21e-7 | 4.96 |

Where the sizes change sharply, 16 elements a side are short of the asymptotic range: from K = 16 to
32 the generic solution converges at 4.84 west and north and 4.45 on the maps, 5.03 and 5.21 on the
2 × 1 domain, Kovasznay's flow at 4.22 and 4.14, and the free-slip Taylor–Green vortex at 4.01 and
3.74. The periodic Taylor–Green vortex, whose elements jump in size across the periodic sides,
converges at 3.10 to 3.45, below its 3.71 on equal elements. Poiseuille's flow is computed to
rounding on every spacing. Where the velocity has reached its order the pressure converges at 4.23
to 6.12, Kovasznay's at 2.54 to 3.15 (2.76 on equal elements); Couette's and Stokes' pressure is
zero to rounding.

On elements clustered toward both ends, a transported scalar under Dirichlet and Neumann sides
converges at 4.44 with RK3-CN and RK3, the Carreau fluid at 4.22 (pressure 4.36) and ρ(x, y, t) at
4.00 (pressure 4.18); on the other two spacings these too are short of their order at K = 16 (2.22
to 3.09). The time schemes keep their orders (K = 4, and 8 for RK3-CN): Euler 1.05, AB2 2.00, RK3
3.34 and RK3-CN 2.03, the pressure 1.05, 2.00, 2.00 and 2.00. In Stokes' second problem on K × 2K
elements clustered toward the oscillating wall (β = 2), the velocity is 4.5 to 5.1 times as
accurate as on equal elements at Re = 10, and 78 to 207 times at Re = 100, where equal elements
reach their order only from K = 8 (3.15, then 4.34) and clustered ones from the start (4.49, 4.41).

The tests also check the unequal lines directly. On faces at 0.05, 0.3, 0.45 and 0.95 the
derivative, the interpolation and the weights are exact on polynomials of degree p, and the
interior-penalty Laplacian is symmetric in the nodes' weights and definite. Equal spacings repeat
the default mesh bit for bit, `MappedSpacing(identity)` repeats it to 1e-10, and a step allocates
nothing.

## 3D (MAC2)

[test/test_3d.jl](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/test/test_3d.jl). Five 2D flows extruded along z, the cavity, the
Taylor–Green vortex periodic and between free-slip walls, and Couette and Poiseuille flows on
clustered cells, repeat MAC2 in 2D with each of the four time schemes, to within 1e-12 of the
velocity scale, with w zero. The Arnold–Beltrami–Childress flow in a periodic box (Re = 100) and the
transient manufactured solution between no-slip walls (Re = 10) converge at second order, to t = 0.5
by RK3-CN at its default step (max-norm errors on n³ cells, n = 8, 16, 32;
[three_d_mms.jl](three_d_mms.jl)):

| Flow | u | orders | p | orders |
|---|---|---|---|---|
| Beltrami, RK3-CN | 4.17e-4, 1.12e-4, 2.86e-5 | 1.89, 1.97 | 1.40e-1, 3.75e-2, 9.47e-3 | 1.90, 1.98 |
| Beltrami, RK3 | 4.17e-4, 1.12e-4, 2.86e-5 | 1.89, 1.97 | 1.40e-1, 3.75e-2, 9.47e-3 | 1.90, 1.98 |
| manufactured, uniform cells | 0.868, 0.215, 0.0537 | 2.02, 2.00 | 4.18, 0.945, 0.224 | 2.14, 2.07 |
| manufactured, clustered cells (β = 1.2) | 1.95, 0.407, 0.102 | 2.26, 1.99 | 12.6, 3.78, 0.915 | 1.73, 2.05 |
| manufactured, 2:1:1.5 box, 2n × n × 3n/2 cells | 0.741, 0.163, 0.0406 | 2.19, 2.00 | 2.65, 0.670, 0.167 | 1.98, 2.00 |
| eddy viscosity, uniform cells | 0.771, 0.198, 0.0502 | 1.96, 1.98 | 6.10, 1.32, 0.323 | 2.20, 2.04 |
| eddy viscosity, clustered cells | 1.29, 0.346, 0.0868 | 1.90, 1.99 | 15.0, 4.48, 1.08 | 1.74, 2.06 |

The last two rows add a prescribed eddy viscosity, from 0.1 to 0.3 against ν = 0.1 and varying along
every direction, through the stress of large-eddy simulation, the force adjusted so that the
solution stays exact. With no eddy viscosity the stress is ν∇²u to rounding. The models are checked
against their definitions: they vanish where the velocity gradient does, WALE's and Vreman's in pure
shear too; WALE's matches the form of S^d:S^d in the invariants of S and Ω that Silvis, Remmerswaal
& Verstappen (2017) give, and Vreman's his matrix form of B_β; and all three are unchanged by a
rotation of the axes. In a cavity at Re = 5000 every model's eddy viscosity is finite and not
negative, and the dynamic model averaged along z (along x and z in the channel) takes one
coefficient along each line in z (each plane). The solves invert the box's Laplacian to rounding
between walls and across periodic sides, and a step allocates nothing.

## 3D (DGSEM)

[test/test_dgsem_3d.jl](https://github.com/SwirlCFD/SwirlCFD-Core/blob/master/test/test_dgsem_3d.jl). The cavity, the Taylor–Green vortex and
Poiseuille flow extruded along z repeat the DGSEM in 2D over 100 steps of RK3-CN to within 1e-11,
with w zero. The flows of MAC2's section, to t = 0.5 by RK3-CN at its default step, on K³ elements of
degree p (2K × K × 3K/2 in the box): max-norm errors at K = 8, orders from K = 4 in brackets
([three_d_mms.jl](three_d_mms.jl) with the argument `dgsem`):

| Flow | | p = 2 | p = 3 | p = 4 |
|---|---|---|---|---|
| manufactured, uniform elements | u | 2.96e-1 (2.82) | 2.06e-2 (4.01) | 1.16e-3 (5.57) |
| | p | 1.03 (2.79) | 6.82e-2 (4.06) | 4.69e-3 (4.93) |
| manufactured, clustered elements (β = 0.8) | u | 4.91e-1 (2.47) | 2.80e-2 (4.51) | 1.95e-3 (4.84) |
| | p | 1.41 (2.60) | 1.21e-1 (3.52) | 9.13e-3 (4.75) |
| manufactured, 2:1:1.5 box | u | 1.93e-1 (2.71) | 1.24e-2 (4.43) | 5.38e-4 (5.58) |
| | p | 3.72e-1 (3.75) | 2.39e-2 (4.83) | 1.28e-3 (5.45) |
| Beltrami, Re = 1 | u | 3.70e-3 (3.07) | 5.46e-5 (4.71) | 8.05e-6 (4.47) |
| | p | 3.58e-3 (2.14) | 2.94e-4 (2.61) | 1.09e-4 (1.90) |
| Beltrami, Re = 100 | u | 1.71e-1 (0.65) | 2.69e-3 (3.71) | 7.83e-4 (3.09) |
| | p | 5.57e-2 (0.48) | 4.52e-4 (4.62) | 1.42e-4 (3.31) |

The manufactured solution converges at about p + 1, still nearing it at p = 2 on these meshes. The
Beltrami flow falls short of it for two reasons. At Re = 1 and p = 4 the pressure's error is the
time step's: on 4³ elements half the step divides it by 3.2 and leaves the velocity's alone. At
Re = 100 the meshes are too coarse for the rate, whatever the step. The Taylor–Green vortex in 2D
starts as slowly at this Re, at orders 0.69, 2.96 and 2.11 of the velocity from K = 2 to 4 at p = 2, 3
and 4, and reaches 2.15, 4.61 and 4.92 from K = 8 to 16.

## Running the studies

Once the environment is installed (see the [main README](../README.md#running-it-yourself)):

```bash
julia --project=. convergence/mms.jl                # manufactured-solution orders in space and time, MAC2 (also on rectangles) and MAC4
julia --project=. convergence/dgsem_mms.jl          # the DGSEM: its operators' orders, orders in h and in p, the time schemes' orders, rectangles
julia --project=. convergence/temporal_order.jl     # temporal order on the cavity (Euler, AB2, RK3, RK3-CN)
julia --project=. convergence/convergence.jl        # spatial self-convergence on the cavity (~2nd order)
julia --project=. convergence/stokes_eigenvalue.jl  # slowest Stokes decay rate, MAC2 and MAC4 vs 52.3447, and on a 2:1 rectangle (MAC2, DGSEM)
julia --project=. convergence/mms_stability.jl      # Re at which the steady manufactured flow loses stability, square and 2:1
julia --project=. convergence/scalar_mms.jl         # transported scalars: orders in space through every kind of side and in time, a front's bounds
julia --project=. convergence/buoyancy_mms.jl       # buoyancy: orders of coupled manufactured solutions in space (pressure too) and in time
julia --project=. convergence/viscosity_mms.jl      # variable viscosity, MAC2 and the DGSEM (argument mac2 or dgsem for one): orders in space through every kind of side (pressure too) and in time
julia --project=. convergence/density_mms.jl        # variable density, MAC2 and the DGSEM (argument mac2 or dgsem for one): orders in space through every kind of side (pressure too), carried by the flow, and in time
julia --project=. convergence/kepsilon_mms.jl       # the k-ε models: orders in space (velocity, pressure, k and ε; the low-Reynolds-number models uniform and clustered) and in time
julia --project=. convergence/komega_sa_mms.jl      # the k-ω models and Spalart–Allmaras: orders in space (velocity, pressure and the fields; about 5 minutes)
julia --project=. convergence/dgsem_turbulence_mms.jl   # Spalart–Allmaras on the DGSEM (with the argument komega the k-ω models, with kepsilon the k-ε ones): orders in space at p = 2, 3 and 4
julia --project=. convergence/phase_field_mms.jl           # phase fields: orders in space (velocity, pressure and φ, between walls and periodic; about a minute); with the argument dgsem on the DGSEM
julia --project=. convergence/two_fluids_mms.jl            # two fluids: orders in space (velocity, pressure and φ, densities 10:1, between walls and periodic; about a minute); with the argument dgsem on the DGSEM
julia --project=. convergence/vof_curvature.jl             # volumes of fluid: the height functions' curvature on circles of radius 2 to 40 cells, from three columns and from five (a few seconds)
julia --project=. convergence/buoyant_turbulence_mms.jl   # every turbulence model with a buoyant scalar: orders in space (velocity, pressure, the fields and the scalar; about 3 minutes)
julia --project=. convergence/stretched_mms.jl      # stretched grids, MAC2 and the DGSEM (argument mac2 or dgsem for one): orders in space through every kind of side (pressure, a scalar, TVD limiters, variable viscosity and density too) and in time, a thin layer, the cavity at Re = 1000
julia --project=. convergence/three_d_mms.jl       # MAC2 in 3D: orders on the Beltrami flow, the manufactured solution (uniform and clustered cells, a box) and with an eddy viscosity (several minutes)
julia --project=. convergence/three_d_mms.jl dgsem # the DGSEM in 3D: orders on the same flows at p = 2, 3 and 4, and 2D flows extruded along z (about 10 minutes)
julia --project=. convergence/time_schemes.jl    # wall time to steady state per time scheme
julia --project=. convergence/rk3_stability.jl   # stability margin of the RK3 / RK3-CN steps, MAC2 and MAC4
julia --project=. convergence/ab2_stability.jl   # stability margin of AB2's steps (central, limiters, blend, mac4 or cavity3d for one part)
julia --project=. convergence/dgsem_stability.jl # stability margins of the DGSEM's default steps
```
