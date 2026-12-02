"""Run with uv run python -m examples.combustor.demo."""

from bilt.units import UNITLESS, kilogram, mole, second

from examples.combustor.chemistry import SPECIES_ORDER
from examples.combustor.model import combustor, combustor_process


def main() -> None:
    with combustor_process:
        model = combustor(
            methane=1.0 * mole / second,
            hydrogen=2.0 * mole / second,
            dodecane=2.0 * mole / second,
            air_ratio=1.5 * UNITLESS,
        )
        flows = model.outlet.convert_to(mole / second).values
        print(f"Exhaust (mol/s): {dict(zip((item.name for item in SPECIES_ORDER), flows, strict=True))}")
        for name in ("fuel_mass_flow", "air_mass_flow", "exhaust_mass_flow"):
            print(f"{name} (kg/s): {getattr(model, name).convert_to(kilogram / second).value}")


if __name__ == "__main__":
    main()
