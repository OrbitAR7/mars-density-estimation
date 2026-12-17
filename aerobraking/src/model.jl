# ---------------------------------------------------------------------------
# Constants (Mars Odyssey-class aerobraking values unless marked) and nominal model
# ---------------------------------------------------------------------------
const MU      = 4.2828e13          # Mars gravitational parameter [m^3/s^2]
const R_MARS  = 3396.2e3           # [m]
const RHO_REF = 8.748923e-7        # nominal density at H_REF [kg/m^3]
const H_REF   = 90e3               # [m]
const H_SCALE = 6308.28            # nominal scale height [m]
const MASS    = 461.0              # [kg]
const AREA    = 11.03              # [m^2] (7.26 solar array + 2.2 x 1.7 body)
const CD      = 2.2                # constant: panels fixed edge-on, no guidance in the loop
const BETA    = CD * AREA / MASS   # Cd A / m [m^2/kg]
const H_ATM   = 160e3              # atmospheric interface [m]
const R_ATM   = R_MARS + H_ATM
const R_APO   = 28523.95e3         # apoapsis radius [m]
const Q_LIMIT = 0.1                # heat-rate limit [W/cm^2]

rho_nom(h) = RHO_REF * exp((H_REF - h) / H_SCALE)

"Free-molecular heat rate 0.5 rho V^3 [W/m^2]; divide by 1e4 for W/cm^2."
heat_rate(rho, V) = 0.5 * rho * V^3
const W_M2_TO_W_CM2 = 1e-4

"Inbound state at the 160 km interface on the orbit with periapsis altitude `hp` and apoapsis radius `ra` (periapsis on +x, counter-clockwise). x5 = along-track distance s."
function initial_state(hp, ra = R_APO)
    rp = R_MARS + hp
    a = (rp + ra) / 2
    e = (ra - rp) / (ra + rp)
    p = a * (1 - e^2)
    hh = sqrt(MU * p)
    ν = -acos((p / R_ATM - 1) / e)
    vr = MU / hh * e * sin(ν)
    vt = hh / R_ATM
    c, s = cos(ν), sin(ν)
    return SVector(R_ATM * c, R_ATM * s, vr * c - vt * s, vr * s + vt * c, 0.0)
end

energy(x) = 0.5 * (x[3]^2 + x[4]^2) - MU / sqrt(x[1]^2 + x[2]^2)
angmom(x) = x[1] * x[4] - x[2] * x[3]
altitude(x) = sqrt(x[1]^2 + x[2]^2) - R_MARS
speed(x) = sqrt(x[3]^2 + x[4]^2)
