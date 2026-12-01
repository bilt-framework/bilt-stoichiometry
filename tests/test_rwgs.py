import pytest
from bilt import axis, tensor
from bilt.units import UNITLESS, kilogram, mole, second

from bilt_stoichiometry import SPECIES
from examples.rwgs.chemistry import CH4, CO, CO2, H2, H2O, SPECIES_ORDER
from examples.rwgs.model import rwgs, rwgs_process

FLOW_UNIT = mole / second
MASS_UNIT = kilogram / second
DEFAULTS = {
    "conversion": 0.5 * UNITLESS,
    "selectivity": 0.8 * UNITLESS,
    "co2_recycle_fraction": 0.5 * UNITLESS,
    "h2_recycle_fraction": 0.5 * UNITLESS,
    "syngas_ratio": 2.0 * UNITLESS,
}


def test_process_reference_case() -> None:
    with rwgs_process:
        model = rwgs(**DEFAULTS, fresh_co2=20.0 * FLOW_UNIT)
        fresh = dict(zip(SPECIES_ORDER, model.fresh.convert_to(FLOW_UNIT).values, strict=True))
        product = dict(zip(SPECIES_ORDER, model.product.convert_to(FLOW_UNIT).values, strict=True))
        waste = dict(zip(SPECIES_ORDER, model.waste.convert_to(FLOW_UNIT).values, strict=True))
        recycle = dict(zip(SPECIES_ORDER, model.recycle.convert_to(FLOW_UNIT).values, strict=True))
        assert float(model.reactor_co2.convert_to(FLOW_UNIT).value) == pytest.approx(80 / 3)
        assert float(model.recycled_co2.convert_to(FLOW_UNIT).value) == pytest.approx(20 / 3)
        assert float(model.unreacted_co2.convert_to(FLOW_UNIT).value) == pytest.approx(40 / 3)
        # Independent hand-derived results: gross CO2 = 80/3, converted = 40/3.
        assert fresh == pytest.approx({CO2: 20.0, H2: 128 / 3, CO: 0, CH4: 0, H2O: 0})
        assert product == pytest.approx({CO2: 0, H2: 64 / 3, CO: 32 / 3, CH4: 0, H2O: 0})
        assert waste == pytest.approx({CO2: 20 / 3, H2: 0, CO: 0, CH4: 8 / 3, H2O: 16})
        assert recycle == pytest.approx({CO2: 20 / 3, H2: 64 / 3, CO: 0, CH4: 0, H2O: 0})
        assert sum(model.fresh_mass.convert_to(MASS_UNIT).values) == pytest.approx(
            sum(model.product_mass.convert_to(MASS_UNIT).values) + sum(model.waste_mass.convert_to(MASS_UNIT).values)
        )
    for element in ("C", "H", "O"):
        residual = sum(
            dict(item.atoms).get(element, 0) * (fresh[item] - product[item] - waste[item]) for item in SPECIES_ORDER
        )
        assert residual == pytest.approx(0.0, abs=1e-10)


@pytest.mark.parametrize("selectivity,expected_co,expected_ch4", [(1.0, 10.0, 0.0), (0.0, 0.0, 10.0)])
def test_zero_recycle_selectivity_limits(selectivity: float, expected_co: float, expected_ch4: float) -> None:
    inputs = DEFAULTS | {
        "selectivity": selectivity * UNITLESS,
        "co2_recycle_fraction": 0.0 * UNITLESS,
        "h2_recycle_fraction": 0.0 * UNITLESS,
    }
    with rwgs_process:
        model = rwgs(**inputs, fresh_co2=20.0 * FLOW_UNIT)
        product = dict(zip(SPECIES_ORDER, model.product.convert_to(FLOW_UNIT).values, strict=True))
        waste = dict(zip(SPECIES_ORDER, model.waste.convert_to(FLOW_UNIT).values, strict=True))
        fresh = dict(zip(SPECIES_ORDER, model.fresh.convert_to(FLOW_UNIT).values, strict=True))
        assert model.recycle.convert_to(FLOW_UNIT).values.tolist() == pytest.approx([0.0] * len(SPECIES_ORDER))
    assert product[CO] == pytest.approx(expected_co)
    assert product[H2] == pytest.approx(2 * expected_co)
    assert waste[CH4] == pytest.approx(expected_ch4)
    assert fresh[H2] == pytest.approx(3 * expected_co + 4 * expected_ch4)


def test_inverse_from_co_production() -> None:
    with rwgs_process:
        model = rwgs(**DEFAULTS, rwgs_extent=(32 / 3) * FLOW_UNIT)
        assert float(model.fresh_co2.convert_to(FLOW_UNIT).value) == pytest.approx(20.0)


def test_operating_point_broadcasting() -> None:
    scenario = axis("scenario")
    with rwgs_process:
        model = rwgs(**DEFAULTS, fresh_co2=tensor([20.0, 40.0], over=scenario, unit=FLOW_UNIT))
        co2 = model.fresh_co2.convert_to(FLOW_UNIT)
        extent = model.rwgs_extent.convert_to(FLOW_UNIT)
        assert co2.values.tolist() == pytest.approx([20.0, 40.0])
        assert extent.values.tolist() == pytest.approx([32 / 3, 64 / 3])
        product = model.product.convert_to(FLOW_UNIT)
    assert set(product.domain.axes) == {SPECIES, scenario}
    values = product.values if product.domain.axes[0] == scenario else product.values.T
    assert values[1].tolist() == pytest.approx((2 * values[0]).tolist())
