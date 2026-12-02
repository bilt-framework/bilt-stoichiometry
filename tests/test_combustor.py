import pytest
from bilt import axis, tensor
from bilt.units import UNITLESS, kilogram, mole, second

from bilt_stoichiometry import SPECIES
from examples.combustor.chemistry import C12H26, CH4, CO2, H2, H2O, N2, O2, SPECIES_ORDER
from examples.combustor.model import combustor, combustor_process

FLOW_UNIT = mole / second
MASS_UNIT = kilogram / second


@pytest.mark.parametrize(
    "methane,hydrogen,dodecane,air_ratio,oxygen,carbon_dioxide,water",
    [
        (1.0, 0.0, 0.0, 1.0, 2.0, 1.0, 2.0),
        (0.0, 2.0, 0.0, 2.0, 1.0, 0.0, 2.0),
        (0.0, 0.0, 2.0, 1.2, 37.0, 24.0, 26.0),
        (1.0, 2.0, 2.0, 1.5, 40.0, 25.0, 30.0),
        (0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0),
    ],
)
def test_complete_combustion(
    methane: float,
    hydrogen: float,
    dodecane: float,
    air_ratio: float,
    oxygen: float,
    carbon_dioxide: float,
    water: float,
) -> None:
    with combustor_process:
        model = combustor(
            methane=methane * FLOW_UNIT,
            hydrogen=hydrogen * FLOW_UNIT,
            dodecane=dodecane * FLOW_UNIT,
            air_ratio=air_ratio * UNITLESS,
        )
        inlet = dict(zip(SPECIES_ORDER, model.inlet.convert_to(FLOW_UNIT).values, strict=True))
        outlet = dict(zip(SPECIES_ORDER, model.outlet.convert_to(FLOW_UNIT).values, strict=True))
        assert float(model.oxygen_required.convert_to(FLOW_UNIT).value) == pytest.approx(oxygen)
        assert float(model.air_molar_flow.convert_to(FLOW_UNIT).value) == pytest.approx(oxygen * air_ratio / 0.21)
        fuel_mass = float(model.fuel_mass_flow.convert_to(MASS_UNIT).value)
        air_mass = float(model.air_mass_flow.convert_to(MASS_UNIT).value)
        exhaust_mass = float(model.exhaust_mass_flow.convert_to(MASS_UNIT).value)

    nitrogen = oxygen * air_ratio * 79 / 21
    assert inlet == pytest.approx(
        {CH4: methane, H2: hydrogen, C12H26: dodecane, O2: oxygen * air_ratio, N2: nitrogen, CO2: 0, H2O: 0}
    )
    assert outlet == pytest.approx(
        {CH4: 0, H2: 0, C12H26: 0, O2: oxygen * (air_ratio - 1), N2: nitrogen, CO2: carbon_dioxide, H2O: water}
    )
    assert all(value >= -1e-10 for value in outlet.values())
    assert fuel_mass == pytest.approx((16 * methane + 2 * hydrogen + 170 * dodecane) / 1000)
    assert air_mass == pytest.approx((32 * oxygen * air_ratio + 28 * nitrogen) / 1000)
    assert exhaust_mass == pytest.approx(fuel_mass + air_mass)
    for element in ("C", "H", "O", "N"):
        residual = sum(dict(item.atoms).get(element, 0) * (inlet[item] - outlet[item]) for item in SPECIES_ORDER)
        assert residual == pytest.approx(0.0, abs=1e-10)


def test_operating_point_broadcasting() -> None:
    scenario = axis("scenario")
    with combustor_process:
        model = combustor(
            methane=tensor([1.0, 0.0], over=scenario, unit=FLOW_UNIT),
            hydrogen=tensor([0.0, 2.0], over=scenario, unit=FLOW_UNIT),
            dodecane=0.0 * FLOW_UNIT,
            air_ratio=tensor([1.0, 2.0], over=scenario, unit=UNITLESS),
        )
        assert model.oxygen_required.convert_to(FLOW_UNIT).values.tolist() == pytest.approx([2.0, 1.0])
        outlet = model.outlet.convert_to(FLOW_UNIT)
    assert set(outlet.domain.axes) == {SPECIES, scenario}
    values = outlet.values if outlet.domain.axes[0] == scenario else outlet.values.T
    expected = [
        {CH4: 0, H2: 0, C12H26: 0, O2: 0, N2: 2 * 79 / 21, CO2: 1, H2O: 2},
        {CH4: 0, H2: 0, C12H26: 0, O2: 1, N2: 2 * 79 / 21, CO2: 0, H2O: 2},
    ]
    for row, reference in zip(values, expected, strict=True):
        assert row.tolist() == pytest.approx([reference[item] for item in SPECIES_ORDER])


def test_inverse_air_ratio() -> None:
    with combustor_process:
        model = combustor(
            methane=1.0 * FLOW_UNIT,
            hydrogen=2.0 * FLOW_UNIT,
            dodecane=2.0 * FLOW_UNIT,
            air_molar_flow=(60 / 0.21) * FLOW_UNIT,
        )
        assert float(model.air_ratio.convert_to(UNITLESS).value) == pytest.approx(1.5)
