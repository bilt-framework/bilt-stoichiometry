"""Run with uv run python -m examples.rwgs.demo."""

from bilt.units import UNITLESS, kilogram, mole, second

from examples.rwgs.chemistry import CHEMISTRY_INPUTS, SPECIES_ORDER
from examples.rwgs.model import RWGSProcess, rwgs_process


def main() -> None:
    with rwgs_process:
        model = RWGSProcess(
            **CHEMISTRY_INPUTS,
            fresh_co2=20.0 * mole / second,
            conversion=0.5 * UNITLESS,
            selectivity=0.8 * UNITLESS,
            co2_recycle_fraction=0.5 * UNITLESS,
            h2_recycle_fraction=0.5 * UNITLESS,
            syngas_ratio=2.0 * UNITLESS,
        )
        for name in ("fresh_mass", "product_mass", "waste_mass"):
            flows = getattr(model, name).convert_to(kilogram / second).values
            print(f"{name} (kg/s): {dict(zip((item.name for item in SPECIES_ORDER), flows, strict=True))}")


if __name__ == "__main__":
    main()
