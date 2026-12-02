import pytest
from bilt import axis, tensor
from bilt.units import absolute_celsius, absolute_kelvin, joule, kelvin, mole

from bilt_stoichiometry import SPECIES
from bilt_stoichiometry.thermodynamics import (
    Nasa7Data,
    SpeciesThermodynamics,
    select_nasa7_band,
    species_thermodynamics,
)
from examples.combustor.chemistry import CH4, SPECIES_ORDER
from examples.combustor.thermodynamics import THERMO_DATA

CP_UNIT = joule / mole / kelvin
H_UNIT = joule / mole


def test_constant_heat_capacity_polynomial() -> None:
    # Synthetic NASA7 coefficients give cp/R=4 and h/R=4T-1000.
    data = {CH4: Nasa7Data(300, 1000, 5000, (4, 0, 0, 0, 0, -1000, 0), (4, 0, 0, 0, 0, -1000, 0))}
    band = select_nasa7_band((CH4,), data, 500)
    with species_thermodynamics:
        model = SpeciesThermodynamics(temperature=226.85 * absolute_celsius, **band.coefficients)
        assert model.cp.convert_to(CP_UNIT).values.tolist() == pytest.approx([33.25785047261296])
        assert model.enthalpy.convert_to(H_UNIT).values.tolist() == pytest.approx([8314.46261815324])


@pytest.mark.parametrize(
    "temperature,cp,enthalpy",
    [
        (
            300,
            [281.45424235, 35.26130462, 37.28019859, 28.87705161, 33.46789279, 29.07548121, 29.33133386],
            [
                -291135.4896853,
                -74828.95362332,
                -393479.74179181,
                55.86531284,
                -241784.42576361,
                55.21443679,
                53.40033625,
            ],
        ),
        (
            1200,
            [689.17311443, 78.71424273, 56.20566398, 31.07699162, 43.87391107, 33.70749593, 35.59295679],
            [
                185878.39413031,
                -21555.44299201,
                -349059.90502136,
                26791.45295252,
                -207328.50913813,
                28119.95874602,
                29774.30663467,
            ],
        ),
        (
            1800,
            [776.33162558, 91.78913039, 59.73813517, 33.52207906, 49.70546537, 35.59505782, 37.29579585],
            [
                628767.19571517,
                30024.92692765,
                -314148.58588952,
                46194.02498625,
                -179129.11474785,
                48972.38758967,
                51659.32902151,
            ],
        ),
    ],
)
def test_source_polynomials(temperature: float, cp: list[float], enthalpy: list[float]) -> None:
    # References independently evaluated from the published coefficients by direct summation.
    band = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, temperature)
    with species_thermodynamics:
        model = SpeciesThermodynamics(temperature=temperature * absolute_kelvin, **band.coefficients)
        assert model.cp.convert_to(CP_UNIT).values.tolist() == pytest.approx(cp)
        assert model.enthalpy.convert_to(H_UNIT).values.tolist() == pytest.approx(enthalpy)


@pytest.mark.parametrize("temperature", [700.0, 1200.0, 1800.0])
def test_enthalpy_derivative_is_cp(temperature: float) -> None:
    band = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, temperature)
    step = 0.01
    with species_thermodynamics:
        centre = SpeciesThermodynamics(temperature=temperature * absolute_kelvin, **band.coefficients)
        lower = SpeciesThermodynamics(temperature=(temperature - step) * absolute_kelvin, **band.coefficients)
        upper = SpeciesThermodynamics(temperature=(temperature + step) * absolute_kelvin, **band.coefficients)
        derivative = (upper.enthalpy.convert_to(H_UNIT).values - lower.enthalpy.convert_to(H_UNIT).values) / (2 * step)
        assert derivative.tolist() == pytest.approx(centre.cp.convert_to(CP_UNIT).values.tolist(), rel=1e-7)


def test_band_selection_and_boundaries() -> None:
    low = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, 1000)
    middle = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, 1391)
    high = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, 1800)
    assert (low.minimum, low.maximum) == (300, 1000)
    assert (middle.minimum, middle.maximum) == (1000, 1391)
    assert (high.minimum, high.maximum) == (1391, 5000)
    assert low.contains(300) and low.contains(1000)
    assert not middle.contains(1000) and middle.contains(1391)
    assert not high.contains(1391) and high.contains(5000)
    with pytest.raises(ValueError, match="outside NASA7 range"):
        select_nasa7_band(SPECIES_ORDER, THERMO_DATA, 299)
    with pytest.raises(ValueError, match="Missing NASA7 data"):
        select_nasa7_band(SPECIES_ORDER, {}, 700)


def test_operating_point_broadcasting() -> None:
    scenario = axis("scenario")
    band = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, 700)
    with species_thermodynamics:
        model = SpeciesThermodynamics(
            temperature=tensor([600.0, 800.0], over=scenario, unit=absolute_kelvin),
            **band.coefficients,
        )
        cp = model.cp.convert_to(CP_UNIT)
        enthalpy = model.enthalpy.convert_to(H_UNIT)
        for result, name, unit in ((cp, "cp", CP_UNIT), (enthalpy, "enthalpy", H_UNIT)):
            assert set(result.domain.axes) == {SPECIES, scenario}
            values = result.values if result.domain.axes[0] == scenario else result.values.T
            for temperature, row in zip((600.0, 800.0), values, strict=True):
                scalar = SpeciesThermodynamics(temperature=temperature * absolute_kelvin, **band.coefficients)
                assert row.tolist() == pytest.approx(getattr(scalar, name).convert_to(unit).values.tolist())
