#!/usr/bin/env python3
"""Generate the (pressure, temperature) tables of liquid-water properties used by the
`waterEnthalpyTable`, `waterDensityTable` and `waterViscosityTable` inputs of the compositional
fluid models.

The properties come from IAPWS-IF97 (package `iapws`):
  * enthalpy [J/mol], relative to ideal-gas steam at the enthalpy reference temperature, which is
    the basis of the ideal-gas polynomial enthalpy of the fluid model (with zero reference enthalpies)
  * mass density [kg/m3]
  * viscosity [Pa.s]

Usage:
  python3 generateWaterPropertyTables.py --outdir tables --prefix water --tref 298.15
"""

import argparse
import os

import numpy as np
from iapws import IAPWS97

MOLAR_MASS = 18.015268e-3  # kg/mol
IF97_MIN_T = 273.16
IF97_MAX_T = 623.15
IF97_MIN_VAPOR_T = 273.15
IF97_MAX_VAPOR_T = 1073.15
IF97_CRITICAL_T = 647.096
REF_STEAM_PRESSURE_MPA = 1.0e-3  # 1 kPa


def liquid_state(temperature, pressure_mpa):
    # Below the saturation pressure the liquid is metastable; use the saturated liquid state
    psat = IAPWS97(T=temperature, x=0).P
    return IAPWS97(T=temperature, P=max(pressure_mpa, psat * (1.0 + 1.0e-9)))


def reference_steam_enthalpy(tref):
    # Ideal-gas limit steam enthalpy at tref: use 1 kPa when strictly below Psat(tref)
    # (or supercritical), and saturated vapor when Psat(tref) <= 1 kPa (tref <= ~280.1 K)
    # so the reference state never falls into the compressed-liquid region.
    if tref <= IF97_CRITICAL_T:
        psat = IAPWS97(T=tref, x=1).P
        if psat * (1.0 - 1.0e-6) <= REF_STEAM_PRESSURE_MPA:
            return IAPWS97(T=tref, x=1).h
    return IAPWS97(T=tref, P=REF_STEAM_PRESSURE_MPA).h


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", default=".")
    parser.add_argument("--prefix", default="water")
    parser.add_argument("--tref", type=float, default=298.15, help="enthalpy reference temperature [K]")
    parser.add_argument("--tmin", type=float, default=274.0, help="minimum temperature [K]")
    parser.add_argument("--tmax", type=float, default=620.0, help="maximum temperature [K]")
    parser.add_argument("--dt", type=float, default=5.0, help="temperature step [K]")
    parser.add_argument("--pressures", type=float, nargs="+",
                        default=[0.1, 1, 2, 5, 10, 15, 20, 30, 40, 50, 60, 80, 100],
                        help="pressures [MPa]")
    args = parser.parse_args()

    if args.dt <= 0.0:
        parser.error("temperature step --dt must be positive")
    if args.tmin < IF97_MIN_T or IF97_MAX_T < args.tmax:
        parser.error(f"temperature range must lie within [{IF97_MIN_T}, {IF97_MAX_T}] K")
    if args.tmin >= args.tmax:
        parser.error("--tmin must be strictly less than --tmax")
    if args.tref < IF97_MIN_VAPOR_T or args.tref > IF97_MAX_VAPOR_T:
        parser.error(f"--tref must lie within [{IF97_MIN_VAPOR_T}, {IF97_MAX_VAPOR_T}] K")

    # Avoid overshooting args.tmax (and IF97_MAX_T) while keeping args.tmax when it lands on the grid
    temperatures = np.arange(args.tmin, args.tmax + 1.0e-9 * args.dt, args.dt)
    if temperatures[-1] > args.tmax:
        temperatures[-1] = args.tmax
    if len(temperatures) < 2:
        parser.error("temperature grid must contain at least two points")

    pressures = np.array(sorted(args.pressures), dtype=float)
    if len(pressures) < 2:
        parser.error("at least two pressure values are required")
    if pressures[0] <= 0.0 or pressures[-1] > 100.0:
        parser.error("IAPWS-IF97 liquid region pressures must lie within (0, 100] MPa")
    if np.any(np.diff(pressures) <= 0.0):
        parser.error("pressures must be strictly increasing (no duplicates)")

    h_ref = reference_steam_enthalpy(args.tref)

    # Pressure varies fastest
    states = [[liquid_state(t, p) for p in pressures] for t in temperatures]
    tables = {
        "pressure": pressures * 1.0e6,
        "temperature": temperatures,
        "enthalpy": np.array([[(s.h - h_ref) * 1.0e3 * MOLAR_MASS for s in row] for row in states]).ravel(),
        "density": np.array([[s.rho for s in row] for row in states]).ravel(),
        "viscosity": np.array([[s.mu for s in row] for row in states]).ravel(),
    }

    os.makedirs(args.outdir, exist_ok=True)
    for name, data in tables.items():
        np.savetxt(os.path.join(args.outdir, f"{args.prefix}_{name}.txt"), data, fmt="%.10e")

    coordinates = f"{args.outdir}/{args.prefix}_pressure.txt, {args.outdir}/{args.prefix}_temperature.txt"
    print("Add to the Functions block and set waterEnthalpyTable, waterDensityTable and waterViscosityTable on the fluid:")
    for name in ("enthalpy", "density", "viscosity"):
        print(f"""        <TableFunction name="{args.prefix}_{name}" inputVarNames="{{ pressure, temperature }}"
            interpolation="linear"
            coordinateFiles="{{ {coordinates} }}"
            voxelFile="{args.outdir}/{args.prefix}_{name}.txt" />""")


if __name__ == "__main__":
    main()
