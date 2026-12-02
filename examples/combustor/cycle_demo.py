"""Run with uv run python -m examples.combustor.cycle_demo."""

from examples.combustor.cycle import run_cycle


def main() -> None:
    result = run_cycle((1.0, 0.0, 0.0), 700.0, turbine_inlet_temperature=1450.0)
    forward = run_cycle((1.0, 0.0, 0.0), 700.0, fuel_rate=result.fuel_rate)
    print(f"HP compressor exit: {result.hp_compressor_exit_temperature:.2f} K")
    print(f"Fuel flow: {result.fuel_mass_flow:.4f} kg/s")
    print(f"Recovered turbine inlet: {forward.turbine_inlet_temperature:.2f} K")
    print(f"Useful shaft power: {result.shaft_power / 1e6:.3f} MW")
    print(f"Thermal efficiency (300 K LHV): {result.thermal_efficiency:.2%}")
    print(f"Direct exhaust CO2: {result.co2_mass_flow:.4f} kg/s")


if __name__ == "__main__":
    main()
