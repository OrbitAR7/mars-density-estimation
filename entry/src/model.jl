# ---------------------------------------------------------------------------
# Entry dynamics: planar, non-rotating spherical Mars, inverse-square gravity
# ---------------------------------------------------------------------------

const MU = 4.2828e13            # m^3/s^2   (standard Mars value)
const R_MARS = 3396.2e3         # m
const RHO0 = 0.0158             # kg/m^3    ASSUMED
const H_SCALE = 9354.0          # m         ASSUMED

# vehicle: MSL-class mass and base radius; C_D and L/D assumed
const MASS = 2800.0
const BASE_RADIUS = 2.25
const AREA = pi * BASE_RADIUS^2
const CD = 1.45
const LD = 0.24

# entry interface (MSL-class)
const H_ENTRY = 125e3
const V_ENTRY = 5850.0
const GAMMA_ENTRY = deg2rad(-15.5)
const H_FILTER_START = 60e3
const H_DEPLOY = 10e3
const TARGET_DOWNRANGE = 632e3

struct Vehicle
    cdam::Float64     # C_D*A/m  [m^2/kg]
    ld::Float64       # lift-to-drag
    bank::Float64     # rad
end
Vehicle(; cd = CD, ld = LD, bank = 0.0, mass = MASS, area = AREA) = Vehicle(cd * area / mass, ld, bank)

@inline altitude(x) = sqrt(x[1]^2 + x[2]^2) - R_MARS
@inline rho_nom(h) = RHO0 * exp(-h / H_SCALE)

"""Derivative of [x, y, vx, vy] given the air density `rho` at the current position."""
@inline function deriv4(x, rho, p::Vehicle)
    r2 = x[1]^2 + x[2]^2
    r = sqrt(r2)
    g = -MU / (r2 * r)
    v = sqrt(x[3]^2 + x[4]^2)
    drag_k = -0.5 * rho * v * p.cdam            # drag accel = drag_k * v_vec
    ax_d, ay_d = drag_k * x[3], drag_k * x[4]
    # lift: perpendicular to v, on the side pointing away from the planet
    D = 0.5 * rho * v^2 * p.cdam
    nx, ny = -x[4] / v, x[3] / v
    s = (nx * x[1] + ny * x[2]) < 0 ? -1.0 : 1.0
    L = p.ld * cos(p.bank) * D * s
    return SVector(x[3], x[4], g * x[1] + ax_d + L * nx, g * x[2] + ay_d + L * ny)
end

@inline function rk4(f, x, h)
    k1 = f(x)
    k2 = f(x + 0.5h * k1)
    k3 = f(x + 0.5h * k2)
    k4 = f(x + h * k3)
    return x + (h / 6) * (k1 + 2k2 + 2k3 + k4)
end

"""Entry state at the interface: x = R+h, y = 0, so downrange angle is atan(y, x)."""
function entry_state(; h = H_ENTRY, v = V_ENTRY, γ = GAMMA_ENTRY)
    SVector(R_MARS + h, 0.0, v * sin(γ), v * cos(γ))
end

"""Surface arc length from the entry meridian [m]."""
downrange(x) = R_MARS * atan(x[2], x[1])

"""Integrate with density function `rho_of_h` from state `x0` to the first downward crossing of `h_stop`."""
function fly_to_altitude(x0, rho_of_h, p::Vehicle, h_stop; t_max = 3000.0, rtol = 1e-10, atol = 1e-6)
    f = x -> deriv4(x, rho_of_h(altitude(x)), p)
    g = x -> altitude(x) - h_stop
    return integrate_to_event(f, g, x0; t_max, rtol, atol, h0 = 0.05)
end

"""Nominal-density downrange [m] at 10 km for a constant bank angle."""
function nominal_downrange(bank; ld = LD)
    p = Vehicle(; bank, ld)
    xe, _ = fly_to_altitude(entry_state(), rho_nom, p, H_DEPLOY)
    return downrange(xe)
end

"""
Choose the bank angle in [0, 90] deg whose nominal downrange at 10 km is closest to
`target`: 1-degree grid, then golden-section refinement around the best cell.
Returns (bank_rad, downrange_m, grid_table).
"""
function choose_bank(; target = TARGET_DOWNRANGE, ld = LD)
    grid = collect(0.0:1.0:90.0)
    dr = [nominal_downrange(deg2rad(b); ld) for b in grid]
    i = argmin(abs.(dr .- target))
    lo, hi = grid[max(i - 1, 1)], grid[min(i + 1, length(grid))]
    φ = (sqrt(5) - 1) / 2
    cost(b) = abs(nominal_downrange(deg2rad(b); ld) - target)
    a, b = lo, hi
    c, d = b - φ * (b - a), a + φ * (b - a)
    fc, fd = cost(c), cost(d)
    for _ in 1:30
        if fc < fd
            b, d, fd = d, c, fc
            c = b - φ * (b - a); fc = cost(c)
        else
            a, c, fc = c, d, fd
            d = a + φ * (b - a); fd = cost(d)
        end
    end
    bank = deg2rad((a + b) / 2)
    return bank, nominal_downrange(bank; ld), (grid, dr)
end
