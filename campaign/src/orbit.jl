# ---------------------------------------------------------------------------
# Two-body orbit between passes, apoapsis maneuvers, and the nominal heat-rate map used by every controller
# ---------------------------------------------------------------------------
const R_APO0 = AB.R_APO               # initial apoapsis radius (Odyssey-class, ../aerobraking)

"Apoapsis and periapsis radius of the osculating orbit after a pass, from its exit energy and angular momentum."
function post_orbit(p::AB.Pass)
    a = -MU / (2p.E1)
    e = sqrt(max(1 + 2p.E1 * p.L1^2 / MU^2, 0.0))
    return a * (1 + e), a * (1 - e)
end

apo_speed(rp, ra) = sqrt(2MU * rp / (ra * (ra + rp)))
peri_speed(rp, ra) = sqrt(2MU * ra / (rp * (ra + rp)))
"Periapsis radius after a tangential impulse at apoapsis that leaves the apoapsis speed at `va`."
rp_from_apo_speed(va, ra) = va^2 * ra^2 / (2MU - va^2 * ra)
period(rp, ra) = 2π * sqrt(((rp + ra) / 2)^3 / MU)

"""
Nominal-model log heat rate at periapsis [log W/m^2] for periapsis altitude `hp`, apoapsis radius `ra` and a log
density ratio `m`: log(0.5 rho_nom(hp) e^m V_p^3). The pass maximum is this plus a calibrated offset (see Calibration).
"""
logq_model(hp, ra, m) = log(0.5 * RHO_REF) + (H_REF - hp) / H_SCALE + m + 3 * log(peri_speed(R_MARS + hp, ra))

"Periapsis altitude at which `logq_model(hp, ra, m) == lq` (bisection; logq_model decreases with hp)."
function solve_hp(lq, ra, m; lo = 60e3, hi = 200e3)
    for _ in 1:80
        mid = (lo + hi) / 2
        logq_model(mid, ra, m) > lq ? (lo = mid) : (hi = mid)
        hi - lo < 0.01 && break
    end
    return (lo + hi) / 2
end

"""
Apply an apoapsis maneuver that moves periapsis from `hp` to `hp_cmd`, with relative execution error `δexec`.
Returns (achieved hp, commanded dV [m/s], executed dV [m/s]); dV > 0 raises periapsis.
"""
function apo_maneuver(hp, hp_cmd, ra, δexec)
    va0 = apo_speed(R_MARS + hp, ra)
    dv = apo_speed(R_MARS + hp_cmd, ra) - va0
    dva = dv * (1 + δexec)
    return rp_from_apo_speed(va0 + dva, ra) - R_MARS, dv, dva
end
