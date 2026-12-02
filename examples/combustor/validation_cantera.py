"""Compare Bilt exports with independent Cantera 3.2.0 calculations.

Run in a separate Python environment; deliberately does not import Bilt.
"""

import argparse
import json
from math import isclose, isfinite
from pathlib import Path

import cantera as ct

CASES = Path(__file__).with_name("validation_cases.json")
SPECIES = ("C12H26", "CH4", "CO2", "H2", "H2O", "N2", "O2")
FUELS = ("CH4", "H2", "C12H26")
PROPERTY_TEMPERATURES = (300.0, 700.0, 1200.0, 1800.0, 2500.0, 4500.0)
PRESSURE = 101325.0


def check(label: str, actual: float, reference: float, *, absolute: float, relative: float = 0.0) -> float:
    if not (
        isfinite(actual) and isfinite(reference) and isclose(actual, reference, abs_tol=absolute, rel_tol=relative)
    ):
        raise AssertionError(f"{label}: Bilt={actual}, Cantera/reference={reference}")
    return abs(actual - reference)


def ideal_gas():
    # Read the original mechanism, not Bilt's transcribed NASA coefficients.
    source = ct.Species.list_from_file("nDodecane_Reitz.yaml")
    selected = [species for species in source if species.name.upper() in SPECIES]
    gas = ct.Solution(thermo="ideal-gas", species=selected)
    gas.basis = "molar"
    return gas


def stream_power(gas, rates: dict[str, float], temperature: float) -> float:
    total = sum(rates.values())
    if total == 0:
        return 0.0
    gas.TPX = temperature, PRESSURE, {name.lower(): value for name, value in rates.items()}
    return gas.enthalpy_mole * total / 1000  # J/kmol times mol/s -> W


def streams(gas, case: dict, fuel_rate: float) -> tuple[dict, dict, dict]:
    fuel = dict(zip(FUELS, (fuel_rate * fraction for fraction in case["fractions"]), strict=True))
    air = {"O2": 0.21 * case["air_rate"], "N2": 0.79 * case["air_rate"]}
    # Derive complete-combustion products from Cantera's element counts,
    # independently of the Bilt reaction declarations and exported flows.
    carbon = sum(rate * gas.n_atoms(name.lower(), "C") for name, rate in fuel.items())
    hydrogen = sum(rate * gas.n_atoms(name.lower(), "H") for name, rate in fuel.items())
    oxygen = air["O2"] - carbon - hydrogen / 4
    if oxygen < -1e-10:
        raise ValueError("Oxygen-deficient reference case")
    outlet = dict.fromkeys(SPECIES, 0.0)
    outlet.update(CO2=carbon, H2O=hydrogen / 2, N2=air["N2"], O2=max(0.0, oxygen))
    return fuel, air, outlet


def reference_case(gas, case: dict) -> dict:
    fuel, air, outlet = streams(gas, case, case["fuel_rate"])
    inlet_power = stream_power(gas, fuel, case["fuel_temperature"])
    inlet_power += stream_power(gas, air, case["air_temperature"])
    target_power = inlet_power - case["heat_loss"]
    gas.TPX = case["air_temperature"], PRESSURE, {name.lower(): rate for name, rate in outlet.items()}
    # Cantera's own HP state solver, at fixed exhaust composition; no equilibration.
    gas.HP = target_power * 1000 / sum(outlet.values()), PRESSURE
    temperature = gas.T
    if not 300 <= temperature <= 5000:
        raise ValueError(f"Reference temperature outside shared NASA7 range: {temperature}")
    return {"temperature": temperature, "outlet": outlet, "inlet_power": inlet_power}


def compare_properties(gas, results: list[dict]) -> dict:
    if [row["temperature"] for row in results] != list(PROPERTY_TEMPERATURES):
        raise AssertionError("Unexpected property temperature grid")
    cp_error, h_error = 0.0, 0.0
    for row in results:
        temperature = row["temperature"]
        if set(row["cp"]) != set(SPECIES) or set(row["enthalpy"]) != set(SPECIES):
            raise AssertionError("Unexpected property species")
        for name in SPECIES:
            gas.TPX = temperature, PRESSURE, {name.lower(): 1.0}
            cp_error = max(
                cp_error,
                check(f"{name} cp at {temperature}", row["cp"][name], gas.cp_mole / 1000, absolute=1e-6),
            )
            h_error = max(
                h_error,
                check(f"{name} h at {temperature}", row["enthalpy"][name], gas.enthalpy_mole / 1000, absolute=1e-5),
            )
    return {"max_cp_error_j_mol_k": cp_error, "max_enthalpy_error_j_mol": h_error}


def compare_case(gas, case: dict, actual: dict) -> dict:
    name = case["name"]
    reference = reference_case(gas, case)
    temperature = actual["outlet_temperature"]
    delta_t = check(name, temperature, reference["temperature"], absolute=1e-5)
    if set(actual["outlet"]) != set(SPECIES):
        raise AssertionError(f"{name}: unexpected outlet species")
    flow_error = max(
        check(f"{name} {species}", actual["outlet"][species], reference["outlet"][species], absolute=1e-9)
        for species in SPECIES
    )
    # Check energy conservation at Bilt's temperature against Cantera enthalpies.
    outlet_power = stream_power(gas, reference["outlet"], temperature)
    residual = reference["inlet_power"] - outlet_power - case["heat_loss"]
    check(f"{name} Cantera energy residual", residual, 0.0, absolute=1e-3)
    check(f"{name} Bilt energy residual", actual["energy_residual"], 0.0, absolute=1e-5)
    # Independently check the inverse result by reconstructing its physical streams.
    inverse = actual["inverse_fuel_rate"]
    check(f"{name} inverse fuel", inverse, case["fuel_rate"], absolute=1e-8)
    fuel, air, outlet = streams(gas, case, max(0.0, inverse))
    inverse_residual = (
        stream_power(gas, fuel, case["fuel_temperature"])
        + stream_power(gas, air, case["air_temperature"])
        - stream_power(gas, outlet, temperature)
        - case["heat_loss"]
    )
    check(f"{name} inverse energy residual", inverse_residual, 0.0, absolute=1e-3)
    return {
        "name": name,
        "bilt_temperature_k": temperature,
        "cantera_temperature_k": reference["temperature"],
        "absolute_temperature_error_k": delta_t,
        "max_species_flow_error_mol_s": flow_error,
        "cantera_energy_residual_w": residual,
        "cantera_inverse_residual_w": inverse_residual,
        "inverse_fuel_error_mol_s": abs(inverse - case["fuel_rate"]),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bilt_results", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    if ct.__version__ != "3.2.0":
        raise RuntimeError(f"Expected Cantera 3.2.0, got {ct.__version__}")
    cases = json.loads(CASES.read_text())
    exported = json.loads(args.bilt_results.read_text())
    if [row["name"] for row in exported["cases"]] != [case["name"] for case in cases]:
        raise AssertionError("Missing or unexpected validation cases")
    gas = ideal_gas()
    report = {
        "cantera_version": ct.__version__,
        "property_comparison": compare_properties(gas, exported["properties"]),
        "cases": [compare_case(gas, case, row) for case, row in zip(cases, exported["cases"], strict=True)],
    }
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
