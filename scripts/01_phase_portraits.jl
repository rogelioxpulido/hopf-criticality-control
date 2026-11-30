##################################
# Phase portraits of the closed loop
#
# Mass-spring system with linear and cubic
# viscous damping under the biparametric
# feedback control. Three scenarios, two
# panels each, one file per panel
##################################

##################################
# 1. Packages and style
##################################

using DynamicalSystems
using OrdinaryDiffEqVerner: Vern9

include("../src/style.jl")

##################################
# 2. Plant parameters
#
# Zhu and Lang (2022), Nonlinear Dynamics
##################################

const m  = 8.3       # kg
const k  = 250.0     # N/m
const c1 = 10.1      # N s/m
const c3 = 2.0e3     # N s^3/m^3

const γ  = k/m       # s^-2
const ϕ1 = c1/m      # s^-1
const ϕ3 = c3/m      # s/m^2

##################################
# 3. Design constants
##################################

const ω0 = sqrt(γ)               # crossing frequency, rad/s
const κ  = sqrt(3*ϕ3*ω0)         # quadratic gain, 1/m (minimises the quadratic distortion)
const Δ  = -1.0                  # crossing direction, d = ω0/2 > 0

const σstar = 3*ϕ3*ω0^2/κ        # threshold of l1, 1/(m s)

##################################
# 4. Scenarios
#
# μ chosen so that the predicted
# amplitude of the cycle is r
##################################

const r = 2.0e-3                 # target amplitude, m

μ_for_amplitude(σ) = r^2*(κ*σ - 3*ϕ3*ω0^2)/(4*Δ*ω0)

const SCENARIOS = [(name = "sigma_neg",  σ = -σstar),
                   (name = "sigma_zero", σ = 0.0),
                   (name = "sigma_pos",  σ = 2*σstar)]

##################################
# 5. Closed-loop system
##################################

function closed_loop(u, p, t)
    x1, x2 = u
    ω0, Δ, μ, σ, κ, ϕ3 = p

    dx1 = x2
    dx2 = -ω0^2*cos(Δ*μ)*x1 - ω0*sin(Δ*μ)*x2 + σ*x1*x2 + κ*x2^2 - ϕ3*x2^3

    return SVector(dx1, dx2)
end

parameters(μ, σ) = [ω0, Δ, μ, σ, κ, ϕ3]

const DIFFEQ = (alg = Vern9(), abstol = 1e-12, reltol = 1e-12)

##################################
# 6. Panels and initial conditions
#
# Panel (a): μ = -|μs|, origin stable
# Panel (b): μ = +|μs|, origin unstable
#
# With d > 0, a stable cycle (l1 < 0) exists in (b)
# and an unstable cycle (l1 > 0) exists in (a)
##################################

const TF = 150.0                 # s
const DT = 0.005                 # s

# Panel (b) of σ = 0 converges at half the rate of panel (b) of σ = -σ*
# (|μ| is half as large), so it is integrated twice as long: both stable
# cycles then reach the same |μ|·tf
const TF_SIGMA_ZERO_B = 300.0    # s

# Escape box, ten times the plotted window. Outside it the local
# result says nothing and the cubic damping makes the system stiff
const X_ESCAPE = 20.0*r          # m
const V_ESCAPE = 20.0*ω0*r       # m/s

# Initial conditions on the x1 axis, as fractions of r. Blue for the
# inner (or near-origin) start, vermilion for the outer one
inner(f) = (u0 = SVector(f*r, 0.0), colour = PALETTE[1])
outer(f) = (u0 = SVector(f*r, 0.0), colour = PALETTE[2])

# Each initial condition is placed where the motion it shows is clearest:
#   stable focus    one start outside, 1.2r
#   stable cycle    both sides of the cycle, away from it, 0.3r and 1.8r
#   unstable cycle  right next to it, on both sides, 1.06r and 1.12r
#                   (the cycle crosses the positive x1 axis near 1.09r,
#                   not at r: the κ x2^2 term shifts it to the right)
#   unstable focus  next to the origin, 0.2r
function panels(σ)
    μs = abs(μ_for_amplitude(σ))
    stable_cycle = κ*σ < 3*ϕ3*ω0^2

    if stable_cycle
        tf_b = σ == 0.0 ? TF_SIGMA_ZERO_B : TF
        return [(label = "a", μ = -μs, ics = [outer(1.2)], tf = TF),
                (label = "b", μ =  μs, ics = [inner(0.3), outer(1.8)], tf = tf_b)]
    else
        return [(label = "a", μ = -μs, ics = [inner(1.06), outer(1.12)], tf = TF),
                (label = "b", μ =  μs, ics = [inner(0.2)], tf = TF)]
    end
end

##################################
# 7. Trajectories
##################################

# Integration up to tf, or until the trajectory leaves the escape box.
# step!(ds, DT, true) stops exactly at every multiple of DT
function simulate(μ, σ, u0, tf)
    ds = CoupledODEs(closed_loop, u0, parameters(μ, σ); diffeq = DIFFEQ)

    x1 = [u0[1]]
    x2 = [u0[2]]
    escaped = false

    for _ in 1:round(Int, tf/DT)
        step!(ds, DT, true)
        u = current_state(ds)
        push!(x1, u[1])
        push!(x2, u[2])

        if abs(u[1]) > X_ESCAPE || abs(u[2]) > V_ESCAPE
            escaped = true
            break
        end
    end

    return x1, x2, escaped, current_time(ds)
end

##################################
# 8. Periodic orbits
#
# The periodic orbit of each panel where
# Theorem 2(i) predicts one. Start on the
# predicted orbit, (r_pred, 0). The stable orbit
# is integrated forward. The unstable one is
# integrated in reversed time, t -> -t, where
# it is attracting, with the same amplitude.
# Transient: ten radial time constants,
# 10/(ω0 sin|μ|), one period at a time.
# Convergence check: period by period with the
# fine step DT_REC, until the amplitude changes
# by less than TOL_A. Then one period is stored
##################################

const PERIOD      = 2π/ω0        # predicted period, s
const DT_REC      = 1.0e-4       # s
const TOL_A       = 1.0e-10      # m
const MAX_PERIODS = 5000         # cap of the convergence check

# Same system in reversed time
closed_loop_reversed(u, p, t) = -closed_loop(u, p, t)

# Theorem 2(i): side of μ = 0 where the orbit exists
has_orbit(μ, σ) = Δ*κ*(σ - σstar)*μ > 0

# Predicted amplitude (24), on the side where the orbit exists
r_predicted(μ, σ) = sqrt(4*ω0*abs(μ)/abs(κ*(σ - σstar)))

# Theorem 2(iii): the orbit is stable for κ(σ - σ*) < 0
stable_orbit(σ) = κ*(σ - σstar) < 0

# The origin is stable when α(μ) = -(ω0/2) sin(Δμ) < 0
stable_equilibrium(μ) = Δ*μ > 0

# Integrates one period with the fine step and returns its points
function one_period!(ds)
    x1 = Float64[]
    x2 = Float64[]
    for _ in 1:round(Int, PERIOD/DT_REC)
        step!(ds, DT_REC, true)
        u = current_state(ds)
        push!(x1, u[1])
        push!(x2, u[2])
    end
    return x1, x2
end

half_range(x) = (maximum(x) - minimum(x))/2

# Periodic orbit of the panel, or nothing if the panel has none
function periodic_orbit(μ, σ)
    has_orbit(μ, σ) || return nothing

    stable = stable_orbit(σ)
    rule   = stable ? closed_loop : closed_loop_reversed
    ds     = CoupledODEs(rule, SVector(r_predicted(μ, σ), 0.0), parameters(μ, σ);
                         diffeq = DIFFEQ)

    # Transient, one period at a time
    for _ in 1:ceil(Int, 10/(ω0*sin(abs(μ)))/PERIOD)
        step!(ds, PERIOD, true)
    end

    # Convergence check, period by period
    x1, x2 = one_period!(ds)
    A_old  = half_range(x1)
    converged = false
    for _ in 1:MAX_PERIODS
        x1, x2 = one_period!(ds)
        A_new  = half_range(x1)
        if abs(A_new - A_old) < TOL_A
            converged = true
            break
        end
        A_old = A_new
    end

    # Close the curve for drawing
    push!(x1, x1[1])
    push!(x2, x2[1])

    return (x1 = x1, x2 = x2, stable = stable, converged = converged)
end

##################################
# 9. Figures
#
# Axes in mm and mm/s
##################################

const MM   = 1.0e3               # m -> mm
const XLIM = 2.0*r*MM
const VLIM = 2.0*ω0*r*MM

# Vector field in plot units (mm, mm/s)
function field(μ, σ)
    p = parameters(μ, σ)
    return P -> begin
        du = closed_loop(SVector(P[1]/MM, P[2]/MM), p, 0.0)
        Point2f(MM*du[1], MM*du[2])
    end
end

new_axis(position; kwargs...) = Axis(position;
                                     xlabel = L"x_1\ \mathrm{(mm)}",
                                     ylabel = L"x_2\ \mathrm{(mm/s)}",
                                     limits = (-XLIM, XLIM, -VLIM, VLIM),
                                     kwargs...)

# Draws one panel on every axis in `axes`. Each trajectory is simulated
# once and drawn on all of them
function draw_panel!(axes, μ, σ, ics, tf)
    # The window is given as a rectangle: `..` is exported both by Makie
    # (IntervalSets) and by DynamicalSystems (IntervalArithmetic)
    region = Rect2f(-XLIM, -VLIM, 2*XLIM, 2*VLIM)
    for ax in axes
        streamplot!(ax, field(μ, σ), region;
                    color = x -> 0.0,
                    colormap = [FIELD_GREY, FIELD_GREY],
                    colorrange = (0.0, 1.0),
                    linewidth = FIELD_LINEWIDTH,
                    gridsize = STREAM_GRID,
                    density = STREAM_DENSITY,
                    stepsize = STREAM_STEPSIZE,
                    maxsteps = STREAM_MAXSTEPS,
                    arrow_size = ARROW_SIZE)
    end

    for ic in ics
        x1, x2, escaped, tend = simulate(μ, σ, ic.u0, tf)
        println("    from ", MM .* ic.u0, " mm: ",
                escaped ? "left the escape box at t = $(tend) s" :
                          "reached t = $(tend) s")
        for ax in axes
            lines!(ax, MM .* x1, MM .* x2;
                   color = ic.colour, linewidth = TRAJECTORY_LINEWIDTH)
            scatter!(ax, [MM*ic.u0[1]], [MM*ic.u0[2]];
                     marker = INITIAL_MARKER, markersize = INITIAL_MARKERSIZE,
                     color = ic.colour)
        end
    end

    # Periodic orbit, on top of the trajectories: solid if stable,
    # dashed if unstable
    orbit = periodic_orbit(μ, σ)
    if orbit !== nothing
        println("    periodic orbit: amplitude ", MM*half_range(orbit.x1), " mm, ",
                orbit.stable ? "stable" : "unstable",
                orbit.converged ? "" : "  NOT CONVERGED")
        for ax in axes
            lines!(ax, MM .* orbit.x1, MM .* orbit.x2;
                   color = INK, linewidth = LINEWIDTH,
                   linestyle = orbit.stable ? :solid : :dash)
        end
    end

    # Equilibrium, drawn last: filled if stable, open if unstable
    for ax in axes
        scatter!(ax, [0.0], [0.0];
                 color = stable_equilibrium(μ) ? INK : :white,
                 strokecolor = INK, strokewidth = 0.8,
                 markersize = EQUILIBRIUM_MARKERSIZE + 1)
    end

    return nothing
end

##################################
# 10. Run and save
##################################

const RESULTS = joinpath(@__DIR__, "..", "results")
mkpath(RESULTS)

println("ω0 = ", ω0, " rad/s")
println("κ  = ", κ, " 1/m")
println("σ* = ", σstar, " 1/(m s)")

# Overview of the six panels: one row per scenario, panels (a) and (b)
# side by side. PNG, for checking only, not for the manuscript
const OVERVIEW = Figure(size = (COLUMN_WIDTH, 1.5*COLUMN_WIDTH))

for (i, s) in enumerate(SCENARIOS)
    for (j, pnl) in enumerate(panels(s.σ))
        println(s.name, " (", pnl.label, "): σ = ", s.σ, ", μ = ", pnl.μ)

        side = COLUMN_WIDTH/2
        fig  = Figure(size = (side, side))
        ax_panel    = new_axis(fig[1, 1])
        ax_overview = new_axis(OVERVIEW[i, j];
                               title = "$(s.name) ($(pnl.label))",
                               titlesize = 9)

        draw_panel!([ax_panel, ax_overview], pnl.μ, s.σ, pnl.ics, pnl.tf)
        save_figure(joinpath(RESULTS, "phase_$(s.name)_$(pnl.label).eps"), fig)
    end
end

##################################
# 11. Overview (PNG)
##################################

save(joinpath(RESULTS, "phase_overview.png"), OVERVIEW; px_per_unit = 4)
