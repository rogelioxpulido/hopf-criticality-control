##################################
# Common style for the figures of the
# manuscript (Mathematics, MDPI template).
#
# Local copy of the Hopf-pendulum style. Only
# the widths in section 3 differ: they are the
# text widths of the MDPI template.
#
# Loaded once, before any figure is built:
#     include("../src/style.jl")
##################################

using CairoMakie
using LaTeXStrings
using MathTeXEngine: texfont

##################################
# 1. Colours
##################################

# One colour per trajectory
const PALETTE = ["#1F6FB2",   # blue
                 "#D1562B",   # vermilion
                 "#E3A81C",   # amber
                 "#7B3F8C",   # purple
                 "#5E9E32",   # green
                 "#A62B3C"]   # wine

const INK                = "#1A1A1A"

# Opaque grey for the background vector field.
# EPS does not keep transparency, so no alpha is used.
const FIELD_GREY = "#B4B4B4"

##################################
# 2. Line widths and markers
##################################

# Equilibrium: small filled dot in INK
const EQUILIBRIUM_MARKERSIZE = 4

# Initial condition: small cross in the colour of its trajectory
const INITIAL_MARKER     = :xcross
const INITIAL_MARKERSIZE = 6

const LINEWIDTH       = 0.8

# Trajectories in the phase portraits. Thin enough for consecutive
# turns of a slowly converging spiral to stay separate
const TRAJECTORY_LINEWIDTH = 0.2
const FIELD_LINEWIDTH = 0.6

##################################
# 3. Streamlines of the background field
#
# Seed grid, density of the streamlines,
# integration step (fraction of the window)
# and arrow size
##################################

const STREAM_GRID     = (16, 16)
const STREAM_DENSITY  = 0.7
const STREAM_STEPSIZE = 0.005
const STREAM_MAXSTEPS = 2000
const ARROW_SIZE      = 5

##################################
# 4. Widths in points
#
# MDPI layout, single column:
#   COLUMN_WIDTH  main text width
#   PAGE_WIDTH    full width, main text plus
#                 \extralength, for figures placed
#                 inside the adjustwidth environment
#
# Measured on the compiled template (PostScript
# points, the unit of pt_per_unit = 1)
#
# With pt_per_unit = 1 on saving, the figure
# comes out at its exact size and LaTeX does
# not rescale the type
##################################

const COLUMN_WIDTH = 394.8
const PAGE_WIDTH   = 524.8

##################################
# 5. Theme
#
# Transparent background: the figure takes
# the colour of the page it is placed on
##################################

const STYLE = Theme(
    fonts = (; regular     = texfont(:text),
               bold        = texfont(:bold),
               italic      = texfont(:italic),
               bold_italic = texfont(:bolditalic)),
    fontsize        = 11,
    figure_padding  = 8,
    backgroundcolor = :transparent,

    palette = (; color = PALETTE),

    Axis = (
        backgroundcolor = :transparent,
        xgridvisible = false,
        ygridvisible = false,

        # No box: only the left and bottom axes
        topspinevisible   = false,
        rightspinevisible = false,
        leftspinecolor    = INK,
        bottomspinecolor  = INK,
        spinewidth = 1.0,

        # Ticks outwards: without a frame, inward ticks invade the data
        xtickalign = 0,             ytickalign = 0,
        xtickcolor = INK,           ytickcolor = INK,
        xticksize = 4.0,            yticksize = 4.0,
        xtickwidth = 1.0,           ytickwidth = 1.0,
        xminorticksvisible = false, yminorticksvisible = false,

        xticklabelsize = 10,        yticklabelsize = 10,
        xlabelsize = 13,            ylabelsize = 13,
        xlabelpadding = 4.0,        ylabelpadding = 4.0,
    ),

    Lines   = (; linewidth = LINEWIDTH),
    Scatter = (; markersize = 8, strokewidth = 0.0),

    Legend = (; framevisible = false,
                patchsize = (16.0, 2.0),
                rowgap = 1, colgap = 8,
                labelsize = 10,
                padding = (2.0, 2.0, 1.0, 1.0)),
)

set_theme!(STYLE)

##################################
# 6. Saving
##################################

save_figure(file, figure) = save(file, figure; pt_per_unit = 1)
