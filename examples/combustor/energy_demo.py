"""Run with uv run python -m examples.combustor.energy_demo."""

from bilt.units import watt

from examples.combustor.energy import FLOW_UNIT, combustor_energy, prepare_combustor, solve_outlet_temperature


def main() -> None:
    prepared = prepare_combustor((0.4, 0.5, 0.1), fuel_temperature=300.0, air_temperature=700.0)
    temperature = solve_outlet_temperature(prepared, fuel_rate=1.0, air_rate=60.0, heat_loss=10000.0)
    with combustor_energy:
        inverse = prepared.balance_at(temperature, air_rate=60.0 * FLOW_UNIT, heat_loss=10000.0 * watt)
        fuel_rate = float(inverse.fuel_rate.convert_to(FLOW_UNIT).value)
    prepared.validate_rates(fuel_rate, 60.0)
    print(f"Outlet temperature: {temperature:.3f} K")
    print(f"Inverse fuel rate: {fuel_rate:.6f} mol/s")


if __name__ == "__main__":
    main()
