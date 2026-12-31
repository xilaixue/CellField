"""Small, offline electrochemical reference problems. All inputs are synthetic."""
from math import exp, sqrt

import numpy as np
from scipy.constants import R, physical_constants
from scipy.integrate import solve_ivp

from .engine import VERSION, run, template
from .separator import response, operator, kinetics
from scipy.sparse import diags
from scipy.sparse.linalg import splu

F = physical_constants["Faraday constant"][0]
TEXT = "A. J. Bard & L. R. Faulkner, Electrochemical Methods: Fundamentals and Applications, 2nd ed., Wiley, 2001. ISBN 0-471-04372-9"
IUPAC = "https://goldbook.iupac.org/terms/view/09143"


def cathodic_current(value, *, positive):
    """Change convention once. Preserve units, area basis and input array."""
    if positive not in ("cathodic", "anodic"):
        raise ValueError("Specify the measured positive direction explicitly.")
    return np.asarray(value, dtype=float) * (1 if positive == "cathodic" else -1)


def _planar_limits(record, inputs):
    """Solve flux and concentration steps on the same mesh as a 1-D slab.

    Unit electrode area. The far boundary is reflecting at ten diffusion lengths.
    The current step uses a fixed outward molar flux until the nominal Sand time.
    """
    d, bulk, end = 1e-9, 1., 1.
    n, count = 500, 1000
    h, dt = 10*sqrt(d*end)/n, end/count
    applied = .5*bulk*sqrt(np.pi*d/end)
    inputs["planar"] = dict(D_m2_s=d, bulk_mol_m3=bulk, end_s=end, cells=n, steps=count,
                            cell_width_m=h, applied_mol_m2_s=applied)
    lap, half, _, _ = operator(np.full((n, 1), d), 1., np.full(n, h))
    mass = np.full(n, h/dt)
    galvanostatic = splu((lap+diags(mass)).tocsc())
    boundary = np.zeros(n)
    boundary[0] = 1/half[0, 0]
    absorbing = splu((lap+diags(mass+boundary)).tocsc())
    cv, cc = np.full(n, bulk), np.full(n, bulk)
    q = 0.
    for k in range(1, count+1):
        cv = absorbing.solve(mass*cv)
        rhs = mass*cc
        rhs[0] -= applied
        cc = galvanostatic.solve(rhs)
        current = F * boundary[0] * cv[0]
        q += current * dt
        if k in (count//4, count):
            t = k*dt
            target = F * bulk * sqrt(d/(np.pi*t))
            record(f"cottrell_{k}", current, target, .002*target, "A/m²",
                   "B&F 2e (5.2.11), planar absorbing boundary at t="+str(t)+" s")
            record(f"charge_{k}", q, 2*t*target, .002*2*t*target, "C/m²",
                   "B&F 2e (5.8.1), integrated diffusion charge only")
            record(f"constant_flux_surface_{k}", cc[0]-half[0, 0]*applied,
                   bulk-2*applied*sqrt(t/(np.pi*d)), .001*bulk, "mol/m³",
                   "B&F 2e (8.2.13–14), planar flux to nominal depletion")


def evaluate():
    """Return each numerical observation, absolute tolerance and source scope."""
    records = {}
    checks = {}
    inputs = {}

    def record(key, value, target, tol, unit, basis):
        delta = abs(float(value) - float(target))
        records[key] = dict(observed=float(value), expected=float(target), unit=unit,
                            absolute_error=delta, absolute_tolerance=float(tol), basis=basis)
        checks[key] = bool(np.isfinite(delta) and delta <= tol)

    def demo(label, name, **changes):
        cfg = template(name, True)
        cfg["params"].update(changes)
        inputs[label] = cfg
        result = run(cfg)
        record(label + "_failed_internal_checks", sum(not x for x in result["checks"].values()),
               0, 0, "count", "CellField model diagnostics")
        return result

    # Unit conversion is intentionally separate from the solvers.
    for label in ("separator", "moving"):
        result = demo(label, label, deficit=0., ea=0., nx=12, nl=3,
                      current=2., duration=60., vm=13.)
        mol_per_m2 = (2e-3 / 1e-4) * 60. / F
        record(label + "_thickness", result["metrics"]["平均等效厚度 (µm)"],
               mol_per_m2 * 13e-6 * 1e6, 1e-8, "µm",
               "B&F 2e (1.4.1, 11.3.11) + unit efficiency and dense molar volume")

    # Invert the discrete boundary map at zero surface concentration.
    D, bulk, length = 1e-9, 1., 50e-6
    inputs["film"] = dict(D_m2_s=D, bulk_mol_m3=bulk, thickness_m=length, n=1)
    spacing = np.array([.1, .2, .3, .4]) * length
    z = response(np.full((4, 6), D), 5e-6, spacing)[0]
    current = F * np.linalg.solve(z, np.full(6, bulk))
    record("film_limit", np.mean(current), F*D*bulk/length, 1e-9, "A/m²",
           "B&F 2e (1.4.3–9), diffusion only")
    record("film_lateral_spread", np.ptp(current), 0, 1e-9, "A/m²",
           "Translational symmetry of the homogeneous slab")

    _planar_limits(record, inputs)
    # Compare the inverse symmetric kinetics against the textbook exponential form.
    p = dict(template("separator", True)["params"], ea=0., film=0., i0=5., salt=1.)
    inputs["activation"] = dict(j_A_m2=20., j0_A_m2=50., alpha=.5, T_K=298.15)
    zeros = np.zeros((1, 1))
    eta_loss = kinetics(zeros, zeros, np.array([1000.]), 20., p, 298.15,
                        np.array([p["preload"]]), np.array([20.]))[3][0]
    eta = -eta_loss
    record("symmetric_bv", 50*(exp(-F*eta/(2*R*298.15))-exp(F*eta/(2*R*298.15))),
           20, 1e-7, "A/m²", "B&F 2e (3.4.11), uniform interface, cathodic positive")
    # Invert the Nernst relation only where both fractions are well resolved.
    ref = demo("cv", "cv", scan_mV_s=50., temperature_C=25., formal_V=.2,
               diffusion_m2_s=1e-9, concentration_mM=1., window_mV=250., steps=1000)
    series = ref["series"]
    E = series["电势 (V)"]
    fraction = series["表面氧化态分数"]
    mid = np.abs(E-.2) < .1
    ratio = fraction[mid] / (1-fraction[mid])
    voltage = .2 + R*298.15/F*np.log(ratio)
    record("nernst_max_residual", np.max(np.abs(E[mid]-voltage)), 0, 1e-10, "V",
           "B&F 2e (1.4.12), one electron, ideal reversible couple")
    j = cathodic_current(series["电流密度 (mA/cm²)"], positive="anodic")
    record("cv_peak_directions", int(j[:1001].max() > 0 and j[1001:].min() < 0),
           1, 0, "boolean", "B&F 2e p. 25, cathodic positive after conversion")
    expected = .4463 * F * 1. * sqrt(1e-9 * F * .050 / (R*298.15)) / 10.
    record("cv_cathodic_peak", max(j[:1001]), expected, .01*expected, "mA/cm²",
           "B&F 2e (6.2.18), reversible Randles–Ševčík peak per geometric area")
    fast = demo("cv_fast", "cv", **dict(inputs["cv"]["params"], scan_mV_s=200.))
    record("cv_scan_scaling", fast["metrics"]["还原峰 (mA/cm²)"] / ref["metrics"]["还原峰 (mA/cm²)"],
           2., 1e-6, "ratio", "IUPAC 09143, fourfold scan rate at fixed window")

    m = ref["metrics"]
    record("cv_first_peak", m["还原峰电势 (V)"], .2-1.109*R*298.15/F, .0006, "V",
           "B&F 2e (6.2.20), equal diffusion coefficients")
    record("cv_half_peak_width", m["还原峰至半峰电位差 (mV)"], 2200*R*298.15/F, .6, "mV",
           "B&F 2e (6.2.22), potential at half height on the forward scan")
    record("cv_history_ratio", m["校正峰幅比 (1)"], 1., .01, "ratio",
           "B&F 2e section 6.5.1, stable product and modelled decaying baseline")
    record("cv_nicholson_estimate", m["Nicholson 估计峰幅比 (1)"], 1., .02, "ratio",
           "B&F 2e (6.5.4), approximate zero-background correction")
    # Two specific finite turnarounds. Do not apply a universal 59 mV target.
    for width, target in [(200, 58.3), (300, 57.8)]:
        turn = demo("turn_"+str(width), "cv",
                    **dict(inputs["cv"]["params"], window_mV=width, steps=4000))
        record("cv_separation_"+str(width), turn["metrics"]["峰间距 (mV)"],
               target, .35, "mV", "B&F 2e Table 6.5.1, 298.15 K and n=1")
    # Negative potential step, no Faradaic current. Integrate the potential and
    # charge independently of the analytic exponential used for the targets.
    step, rs, cap = -.050, 10., 20e-6
    inputs["step"] = dict(step_V=step, Rs_ohm=rs, Cd_F=cap)
    tau = rs * cap

    def rhs(t, y):
        ic = (y[0] - step) / rs
        return [-ic / cap, ic]

    sol = solve_ivp(rhs, [0, tau], [0., 0.], rtol=1e-11, atol=[1e-14, 1e-17])
    if not sol.success:
        raise RuntimeError(sol.message)
    potential, charge = sol.y[:, -1]
    record("rc_current_at_tau", (potential-step)/rs, -step/rs*exp(-1),
           1e-11, "A", "B&F 2e (1.2.6), (1.3.6)")
    record("rc_charge_at_tau", charge, -step*cap*(1-exp(-1)),
           1e-14, "C", "B&F 2e (1.2.10), magnitude for a negative step")

    # Separate finite-Rct check of the frequency-domain export and its sign.
    spec = demo("eis", "eis", rd_ohm=0., rct_ohm=100., cdl_mF=.020,
                rs_ohm=10., fmin_Hz=1., fmax_Hz=1e6)["series"]
    omega = 2*np.pi*spec["频率 (Hz)"]
    expected_z = rs + 1 / (.01 + 1j*omega*cap)
    observed_z = spec["Z′ (Ω)"] - 1j*spec["−Z″ (Ω)"]
    record("eis_complex_residual", max(abs(observed_z-expected_z)), 0., 1e-10, "Ω",
           "B&F 2e (10.4.8–10), Rs + (Rct parallel Cd), no diffusion")
    radius = 50.
    record("eis_arc_radius", max(abs(abs(observed_z-(rs+radius))-radius)), 0., 1e-10,
           "Ω", "B&F 2e (10.4.11), single RC arc")
    record("eis_sign_pair", max(abs(spec["Im(Z) (Ω)"]+spec["−Z″ (Ω)"])), 0., 1e-12,
           "Ω", "B&F 2e pp. 378, 384–385, signed imaginary vs plotted ordinate")
    pulse = demo("gitt", "gitt", seconds=300., rest_s=900., current_A_m2=20., temperature_C=25.,
                 asr_25C=10.)
    pm = pulse["metrics"]
    record("gitt_ohmic", pm["瞬时欧姆回升 (mV)"], 20., 1e-9, "mV",
           "B&F 2e (1.3.6), areal resistance times current density")
    recovery = sum(pm[k] for k in ("瞬时欧姆回升 (mV)", "模型瞬时动力学回升 (mV)", "静置扩散回升 (mV)"))
    voltage = pulse["series"]["端电压 (V)"]
    record("gitt_recovery", recovery, 1000*(voltage[-1]-voltage[inputs["gitt"]["params"]["samples"]]),
           1e-8, "mV", "CellField particle model, no double layer, voltage decomposition")
    return dict(version=VERSION, mode="synthetic", checks=checks, records=records, inputs=inputs,
                sources={"B&F 2e": TEXT, "IUPAC 09143": IUPAC},
                scope="Numerical reference cases only. No measured data or cell validation.")
