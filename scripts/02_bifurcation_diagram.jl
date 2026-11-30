##################################
# Bifurcation diagram: predicted against
# simulated amplitude and period
#
# Mass-spring system with linear and cubic
# viscous damping under the biparametric
# feedback control. For the three scenarios,
# the amplitude and period of the cycle
# predicted by Theorem 2 are compared with
# those measured on the simulated cycle
##################################

##################################
# 1. Packages and style
##################################

using DynamicalSystems
using OrdinaryDiffEqVerner: Vern9
using DelimitedFiles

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
const κ  = sqrt(3*ϕ3*ω0)         # quadratic gain, 1/m
const Δ  = -1.0                  # crossing direction, d = ω0/2 > 0

const σstar = 3*ϕ3*ω0^2/κ        # threshold of l1, 1/(m s)

const PERIOD = 2π/ω0             # predicted period, s

##################################
# 4. Scenarios and values of μ
#
# Common grid of NPOINTS evenly spaced values
# of |μ| in (0, MU_MAX]. The side of μ = 0 is
# the one given by Theorem 2(i): μ > 0 for the
# stable cycles, μ < 0 for the unstable one.
# The values of Table 2 (r0 = 2 mm) are
# computed separately for Table 3
##################################

const MU_MAX  = 0.03
const NPOINTS = 15
const R0      = 2.0e-3           # amplitude of Table 2, m

# Predicted amplitude (24); NaN on the side of μ where no cycle exists
function r_predicted(μ, σ)
    q = 4*Δ*ω0*μ/(κ*σ - 3*ϕ3*ω0^2)
    return q >= 0 ? sqrt(q) : NaN
end

μ_for_amplitude(r, σ) = r^2*(κ*σ - 3*ϕ3*ω0^2)/(4*Δ*ω0)

# Sign of μ on which the cycle of scenario σ exists
side(σ) = sign(μ_for_amplitude(1.0, σ))

const SCENARIOS = [(name = "sigma_neg",  σ = -σstar,   label = L"\sigma=-\sigma^{*}"),
                   (name = "sigma_zero", σ = 0.0,      label = L"\sigma=0"),
                   (name = "sigma_pos",  σ = 2*σstar,  label = L"\sigma=2\sigma^{*}")]

const MU_GRID = range(MU_MAX/NPOINTS, MU_MAX; length = NPOINTS)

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

# Same system in reversed time, t -> -t. The unstable cycle of
# closed_loop is an attracting cycle of this one, with the same
# amplitude and period
closed_loop_reversed(u, p, t) = -closed_loop(u, p, t)

parameters(μ, σ) = [ω0, Δ, μ, σ, κ, ϕ3]

const DIFFEQ = (alg = Vern9(), abstol = 1e-12, reltol = 1e-12)

##################################
# 6. Measurement of amplitude and period
#
# Start on the predicted cycle, (r_pred, 0).
# Transient: ten radial time constants,
# 10/(ω0 sin|μ|), integrated one period at a
# time and not stored. Convergence check:
# period by period with the fine step DT_REC,
# until the amplitude changes by less than
# TOL_A between two consecutive periods.
# Measurement: NPERIODS more periods.
# Amplitude: half the range of x1.
# Period: mean time between crossings of the
# section x2 = 0, x1 > 0, located by linear
# interpolation
##################################

const DT_REC      = 1.0e-4       # s
const TOL_A       = 1.0e-10      # m
const NPERIODS    = 5
const MAX_PERIODS = 5000         # cap of the convergence check

# Escape box, ten times the predicted amplitude
outside_box(u, r) = abs(u[1]) > 10*r || abs(u[2]) > 10*ω0*r

# Integrates n periods with the fine step and returns half the range
# of x1 and the interpolated crossing times of x2 = 0 with x1 > 0
function record!(ds, n, r)
    x1max = -Inf
    x1min =  Inf
    crossings = Float64[]

    u_old = current_state(ds)
    t_old = current_time(ds)
    for _ in 1:round(Int, n*PERIOD/DT_REC)
        step!(ds, DT_REC, true)
        u = current_state(ds)
        t = current_time(ds)
        outside_box(u, r) && return NaN, crossings

        x1max = max(x1max, u[1])
        x1min = min(x1min, u[1])

        if u[1] > 0 && sign(u_old[2]) != sign(u[2]) && u_old[2] != 0
            push!(crossings, t_old + (t - t_old)*u_old[2]/(u_old[2] - u[2]))
        end

        u_old = u
        t_old = t
    end

    return (x1max - x1min)/2, crossings
end

function measure_cycle(μ, σ)
    r_pred = r_predicted(μ, σ)
    stable = κ*σ < 3*ϕ3*ω0^2
    rule   = stable ? closed_loop : closed_loop_reversed
    ds     = CoupledODEs(rule, SVector(r_pred, 0.0), parameters(μ, σ);
                         diffeq = DIFFEQ)

    # Transient, one period at a time
    ntrans = ceil(Int, 10/(ω0*sin(abs(μ)))/PERIOD)
    for _ in 1:ntrans
        step!(ds, PERIOD, true)
        outside_box(current_state(ds), r_pred) &&
            return (A = NaN, T = NaN, converged = false)
    end

    # Convergence check, period by period
    A_old, _  = record!(ds, 1, r_pred)
    converged = false
    for _ in 1:MAX_PERIODS
        A_new, _ = record!(ds, 1, r_pred)
        isnan(A_new) && return (A = NaN, T = NaN, converged = false)
        if abs(A_new - A_old) < TOL_A
            converged = true
            break
        end
        A_old = A_new
    end

    # Measurement
    A, crossings = record!(ds, NPERIODS, r_pred)
    T = length(crossings) > 1 ?
        (crossings[end] - crossings[1])/(length(crossings) - 1) : NaN

    return (A = A, T = T, converged = converged)
end

##################################
# 7. Sweep and Table 3
##################################

const RESULTS = joinpath(@__DIR__, "..", "results")
mkpath(RESULTS)

const MM = 1.0e3                 # m -> mm

println("ω0 = ", ω0, " rad/s,  2π/ω0 = ", PERIOD, " s")
println("κ  = ", κ, " 1/m")
println("σ* = ", σstar, " 1/(m s)")

# Sweep: one row per point of the grid and scenario
sweep = Any[["sigma" "mu" "r_pred_mm" "A_sim_mm" "error_A" "T_sim_s" "error_T" "converged"]]
const BRANCHES = Dict{String, Any}()

for s in SCENARIOS
    println(s.name)
    μs = side(s.σ) .* collect(MU_GRID)
    A  = similar(μs)
    for (i, μ) in enumerate(μs)
        r = r_predicted(μ, s.σ)
        c = measure_cycle(μ, s.σ)
        A[i] = c.A
        eA = abs(c.A - r)/r
        eT = abs(c.T - PERIOD)/PERIOD
        println("    μ = ", μ, "  r = ", MM*r, " mm  A = ", MM*c.A, " mm  (",
                100*eA, " %)  T = ", c.T, " s  (", 100*eT, " %)",
                c.converged ? "" : "  NOT CONVERGED")
        push!(sweep, [s.σ μ MM*r MM*c.A eA c.T eT c.converged])
    end
    BRANCHES[s.name] = (μ = μs, A = A)
end

writedlm(joinpath(RESULTS, "bifurcation_sweep.csv"), vcat(sweep...), ',')

# Table 3: the values of Table 2, r0 = 2 mm
table = Any[["sigma" "abs_mu" "r0_mm" "A_sim_mm" "error_A_percent" "T_pred_s" "T_sim_s" "error_T_percent"]]

println("Table 3")
for s in SCENARIOS
    μ  = μ_for_amplitude(R0, s.σ)
    c  = measure_cycle(μ, s.σ)
    eA = 100*abs(c.A - R0)/R0
    eT = 100*abs(c.T - PERIOD)/PERIOD
    println("    ", s.name, "  |μ| = ", abs(μ), "  A = ", MM*c.A, " mm (", eA,
            " %)  T = ", c.T, " s (", eT, " %)", c.converged ? "" : "  NOT CONVERGED")
    push!(table, [s.σ abs(μ) MM*R0 MM*c.A eA PERIOD c.T eT])
end

writedlm(joinpath(RESULTS, "table3.csv"), vcat(table...), ',')

##################################
# 8. Figure
#
# Amplitude against μ. Lines: prediction (24).
# Markers: simulation. Solid lines and filled
# markers for stable cycles, dashed lines and
# open markers for the unstable one. The
# equilibrium x = 0 lies on the axis: stable
# for μ < 0, unstable for μ > 0 (Δ = -1).
# The vertical axis starts slightly below zero
# so that the equilibrium is not hidden by the
# frame, and the limits leave room for the
# markers at the ends of the grid
##################################

const NCURVE = 400
const X_LIM  = 0.032             # horizontal limit, |μ|
const Y_LIM  = (-0.2, 6.2)       # vertical limits, mm

fig = Figure(size = (0.65*COLUMN_WIDTH, 0.45*COLUMN_WIDTH))
ax  = Axis(fig[1, 1];
           xlabel = L"\mu",
           ylabel = L"\mathrm{amplitude\ (mm)}",
           limits = (-X_LIM, X_LIM, Y_LIM...))

# Equilibrium
lines!(ax, [-X_LIM, 0.0], [0.0, 0.0]; color = INK, linewidth = LINEWIDTH)
lines!(ax, [0.0, X_LIM], [0.0, 0.0]; color = INK, linewidth = LINEWIDTH,
       linestyle = :dash)

for (i, s) in enumerate(SCENARIOS)
    stable = κ*s.σ < 3*ϕ3*ω0^2
    colour = PALETTE[i]

    μc = side(s.σ) .* range(0.0, MU_MAX; length = NCURVE)
    lines!(ax, μc, MM .* r_predicted.(μc, s.σ);
           color = colour, linewidth = LINEWIDTH,
           linestyle = stable ? :solid : :dash, label = s.label)

    b = BRANCHES[s.name]
    keep = .!isnan.(b.A)
    scatter!(ax, b.μ[keep], MM .* b.A[keep];
             color = stable ? colour : :transparent,
             strokecolor = colour, strokewidth = 1,
             markersize = 6)
end

axislegend(ax; position = :ct)

save_figure(joinpath(RESULTS, "bifurcation_diagram.eps"), fig)