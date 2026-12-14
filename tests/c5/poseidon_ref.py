"""C5: POSEIDON reference spectrum for the forward-model check (run with the bio_iso_checks_1213 venv)."""
import os, sys, numpy as np
os.environ.setdefault("POSEIDON_input_data", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "poseidon"))
from POSEIDON.core import create_star, create_planet, define_model, read_opacities, wl_grid_constant_R, make_atmosphere, compute_spectrum
from POSEIDON.constants import R_Sun, R_J, M_J
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "c5_poseidon.npz")
star = create_star(0.939 * R_Sun, 5400.0, 4.45, 0.0)
planet = create_planet("W39", 1.27 * R_J, mass=0.28 * M_J, T_eq=1100.0)
wl = wl_grid_constant_R(2.5, 12.0, 10000)
res = {}
for sp, lx in [("CO2", -4.0), ("H2O", -3.0), ("SO2", -5.0)]:
    model = define_model("c5" + sp, ["H2", "He"], [sp], PT_profile="isotherm", cloud_model="MacMad17", cloud_type="deck")
    opac = read_opacities(model, wl, "opacity_sampling", np.array([1000., 1100., 1200.]), np.arange(-4.0, 0.41, 0.4), opacity_database="High-T")
    P = np.logspace(np.log10(0.1), -8, 120)
    for X in (lx, -30.0):
        atm = make_atmosphere(planet, model, P, 0.1, 1.27 * R_J, PT_params=[1100.0], log_X_params=[X], cloud_params=[-1.0])
        res[f"{sp}_{X}"] = compute_spectrum(planet, star, model, atm, opac, wl, spectrum_type="transmission", suppress_print=True)
np.savez(out, wl=wl, **res)
print("ok")
