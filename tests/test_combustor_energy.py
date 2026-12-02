import pytest
from bilt.units import UNITLESS, watt

from examples.combustor.chemistry import SPECIES_ORDER
from examples.combustor.energy import (
    FLOW_UNIT,
    H_UNIT,
    combustor_energy,
    prepare_combustor,
    solve_outlet_temperature,
    species_enthalpy,
)
from examples.combustor.model import combustor, combustor_process


@pytest.mark.parametrize(
    "fractions,air_rate,heat_loss,expected_temperature",
    [
        ((1.0, 0.0, 0.0), 40.0, 0.0, 1263.8926548554537),
        ((0.0, 1.0, 0.0), 20.0, 0.0, 1048.9830320904866),
        ((0.0, 0.0, 1.0), 300.0, 0.0, 1402.8764182148884),
        ((0.4, 0.5, 0.1), 60.0, 10000.0, 1260.5491319828334),
    ],
)
def test_forward_and_inverse_energy_balance(
    fractions: tuple[float, float, float], air_rate: float, heat_loss: float, expected_temperature: float
) -> None:
    # Independent direct-summation NASA7 reference with hand-balanced exhaust.
    prepared = prepare_combustor(fractions, fuel_temperature=300, air_temperature=700)
    temperature = solve_outlet_temperature(prepared, fuel_rate=1, air_rate=air_rate, heat_loss=heat_loss)
    assert temperature == pytest.approx(expected_temperature, abs=1e-6)

    with combustor_energy:
        inverse = prepared.balance_at(expected_temperature, air_rate=air_rate * FLOW_UNIT, heat_loss=heat_loss * watt)
        assert float(inverse.fuel_rate.convert_to(FLOW_UNIT).value) == pytest.approx(1.0)
        forward = prepared.balance_at(temperature, air_rate=air_rate * FLOW_UNIT, fuel_rate=1.0 * FLOW_UNIT)
        assert float(forward.heat_loss.convert_to(watt).value) == pytest.approx(heat_loss, abs=1e-5)

    # Check the decomposition against the original network's actual streams.
    methane, hydrogen, dodecane = fractions
    with combustor_process:
        material = combustor(
            methane=methane * FLOW_UNIT,
            hydrogen=hydrogen * FLOW_UNIT,
            dodecane=dodecane * FLOW_UNIT,
            air_molar_flow=air_rate * FLOW_UNIT,
        )
        fuel = material.fuel.convert_to(FLOW_UNIT).values
        air = material.air.convert_to(FLOW_UNIT).values
        outlet = material.outlet.convert_to(FLOW_UNIT).values
        assert float(material.air_ratio.convert_to(UNITLESS).value) >= 1
    h_fuel = species_enthalpy(300).convert_to(H_UNIT).values
    h_air = species_enthalpy(700).convert_to(H_UNIT).values
    h_out = species_enthalpy(temperature).convert_to(H_UNIT).values
    assert len(outlet) == len(SPECIES_ORDER)
    assert all(value >= -1e-10 for value in outlet)
    assert float(sum(fuel * h_fuel + air * h_air - outlet * h_out)) == pytest.approx(heat_loss, abs=1e-5)


def test_no_fuel_returns_air_temperature() -> None:
    prepared = prepare_combustor((1.0, 0.0, 0.0), fuel_temperature=300, air_temperature=700)
    assert solve_outlet_temperature(prepared, fuel_rate=0, air_rate=40) == pytest.approx(700.0, abs=1e-6)


def test_invalid_conditions() -> None:
    with pytest.raises(ValueError, match="sum to one"):
        prepare_combustor((0.5, 0.0, 0.0), fuel_temperature=300, air_temperature=700)
    prepared = prepare_combustor((1.0, 0.0, 0.0), fuel_temperature=300, air_temperature=700)
    with pytest.raises(ValueError, match="Insufficient oxygen"):
        solve_outlet_temperature(prepared, fuel_rate=1, air_rate=1)
    with pytest.raises(ValueError, match="positive air"):
        solve_outlet_temperature(prepared, fuel_rate=1, air_rate=0)
    with pytest.raises(ValueError, match="nonnegative"):
        solve_outlet_temperature(prepared, fuel_rate=1, air_rate=40, heat_loss=-1)
    with pytest.raises(ValueError, match="No energy-balance root"):
        solve_outlet_temperature(prepared, fuel_rate=1, air_rate=40, heat_loss=1e9)
