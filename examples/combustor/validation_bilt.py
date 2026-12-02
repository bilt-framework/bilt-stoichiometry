"""Export Bilt results for independent Cantera comparison (Python 3.15)."""

import argparse
import json
from pathlib import Path

from bilt.units import absolute_kelvin, joule, kelvin, mole, watt

from bilt_stoichiometry.thermodynamics import SpeciesThermodynamics, select_nasa7_band, species_thermodynamics
from examples.combustor.chemistry import SPECIES_ORDER
from examples.combustor.energy import FLOW_UNIT, combustor_energy, prepare_combustor, solve_outlet_temperature
from examples.combustor.model import combustor, combustor_process
from examples.combustor.thermodynamics import THERMO_DATA

CASES = Path(__file__).with_name("validation_cases.json")
PROPERTY_TEMPERATURES = (300.0, 700.0, 1200.0, 1800.0, 2500.0, 4500.0)


def named_values(values) -> dict[str, float]:
    return {species.name: float(value) for species, value in zip(SPECIES_ORDER, values, strict=True)}


def properties(temperature: float) -> dict:
    band = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, temperature)
    with species_thermodynamics:
        model = SpeciesThermodynamics(temperature=temperature * absolute_kelvin, **band.coefficients)
        cp = named_values(model.cp.convert_to(joule / mole / kelvin).values)
        enthalpy = named_values(model.enthalpy.convert_to(joule / mole).values)
    return {"temperature": temperature, "cp": cp, "enthalpy": enthalpy}


def evaluate(case: dict) -> dict:
    fractions = tuple(float(value) for value in case["fractions"])
    fuel_rate, air_rate = float(case["fuel_rate"]), float(case["air_rate"])
    heat_loss = float(case["heat_loss"])
    prepared = prepare_combustor(fractions, float(case["fuel_temperature"]), float(case["air_temperature"]))
    temperature = solve_outlet_temperature(prepared, fuel_rate, air_rate, heat_loss)
    methane, hydrogen, dodecane = (fraction * fuel_rate * FLOW_UNIT for fraction in fractions)
    with combustor_process:
        material = combustor(
            methane=methane,
            hydrogen=hydrogen,
            dodecane=dodecane,
            air_molar_flow=air_rate * FLOW_UNIT,
        )
        outlet = named_values(material.outlet.convert_to(FLOW_UNIT).values)
    with combustor_energy:
        inverse = prepared.balance_at(temperature, air_rate=air_rate * FLOW_UNIT, heat_loss=heat_loss * watt)
        inverse_fuel = float(inverse.fuel_rate.convert_to(FLOW_UNIT).value)
        forward = prepared.balance_at(temperature, air_rate=air_rate * FLOW_UNIT, fuel_rate=fuel_rate * FLOW_UNIT)
        energy_residual = float(forward.heat_loss.convert_to(watt).value) - heat_loss
    return {
        "name": case["name"],
        "outlet_temperature": temperature,
        "outlet": outlet,
        "inverse_fuel_rate": inverse_fuel,
        "energy_residual": energy_residual,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases = json.loads(CASES.read_text())
    results = {
        "properties": [properties(temperature) for temperature in PROPERTY_TEMPERATURES],
        "cases": [evaluate(case) for case in cases],
    }
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
