import pytest

from examples.combustor.cycle import CycleDesign, run_cycle


@pytest.mark.parametrize(
    "fractions,fuel_rate,shaft_power,efficiency,co2",
    [
        ((1.0, 0.0, 0.0), 25.839636252830946, 8118724.035076651, 0.39160684943952967, 1.1369439951245615),
        ((0.0, 1.0, 0.0), 87.49193740373909, 7942264.847943029, 0.375318290495045, 0.0),
        ((0.0, 0.0, 1.0), 2.696135338330261, 8151957.690125764, 0.3991615172785851, 1.4235594586383777),
        ((0.4, 0.5, 0.1), 17.157063409793448, 8122570.80872454, 0.39473579345500065, 1.2078572640494587),
    ],
)
def test_cycle_reference(
    fractions: tuple[float, float, float], fuel_rate: float, shaft_power: float, efficiency: float, co2: float
) -> None:
    # Independent direct evaluation of the compressor, NASA7 enthalpy and shaft equations.
    result = run_cycle(fractions, 700.0, turbine_inlet_temperature=1450.0)
    assert result.lp_compressor_exit_temperature == pytest.approx(359.6771959214647)
    assert result.hp_compressor_exit_temperature == pytest.approx(639.2678480990812)
    assert result.air_mass_flow == pytest.approx(20.188)
    assert result.fuel_rate == pytest.approx(fuel_rate)
    assert result.shaft_power == pytest.approx(shaft_power)
    assert result.thermal_efficiency == pytest.approx(efficiency)
    assert result.co2_mass_flow == pytest.approx(co2, abs=1e-10)
    assert result.exhaust_mass_flow == pytest.approx(result.air_mass_flow + result.fuel_mass_flow)
    assert result.hp_compressor_power == pytest.approx(0.99 * result.hp_turbine_power)
    assert result.lp_compressor_power + result.shaft_power == pytest.approx(0.99 * result.lp_turbine_power)
    assert result.hp_compressor_power == pytest.approx(
        result.air_mass_flow * 1005 * (result.hp_compressor_exit_temperature - result.lp_compressor_exit_temperature)
    )
    assert result.hp_turbine_power == pytest.approx(
        result.exhaust_mass_flow * 1150 * (result.turbine_inlet_temperature - result.hp_turbine_exit_temperature)
    )
    assert result.turbine_inlet_temperature > result.hp_turbine_exit_temperature > result.exhaust_temperature
    forward = run_cycle(fractions, 700.0, fuel_rate=result.fuel_rate)
    assert forward.turbine_inlet_temperature == pytest.approx(1450.0, abs=1e-7)
    assert forward.shaft_power == pytest.approx(result.shaft_power)


def test_heat_loss_and_flow_scaling() -> None:
    fractions = (0.4, 0.5, 0.1)
    baseline = run_cycle(fractions, 700.0, turbine_inlet_temperature=1450.0)
    lossy = run_cycle(fractions, 700.0, turbine_inlet_temperature=1450.0, heat_loss=100000.0)
    scaled = run_cycle(fractions, 1400.0, turbine_inlet_temperature=1450.0, heat_loss=200000.0)
    assert lossy.fuel_rate > baseline.fuel_rate
    assert lossy.thermal_efficiency < baseline.thermal_efficiency
    assert scaled.fuel_rate == pytest.approx(2 * lossy.fuel_rate)
    assert scaled.shaft_power == pytest.approx(2 * lossy.shaft_power)
    assert scaled.thermal_efficiency == pytest.approx(lossy.thermal_efficiency)
    forward = run_cycle(fractions, 700.0, fuel_rate=lossy.fuel_rate, heat_loss=100000.0)
    assert forward.turbine_inlet_temperature == pytest.approx(1450.0, abs=1e-7)


def test_invalid_operating_conditions() -> None:
    fractions = (1.0, 0.0, 0.0)
    with pytest.raises(ValueError, match="exactly one"):
        run_cycle(fractions, 700.0)
    with pytest.raises(ValueError, match="exactly one"):
        run_cycle(fractions, 700.0, fuel_rate=10.0, turbine_inlet_temperature=1450.0)
    with pytest.raises(ValueError, match="Insufficient oxygen"):
        run_cycle(fractions, 700.0, fuel_rate=1000.0)
    with pytest.raises(ValueError, match="powered turbine expansion"):
        run_cycle(fractions, 700.0, turbine_inlet_temperature=1450.0, design=CycleDesign(exhaust_temperature=1300.0))
    with pytest.raises(ValueError, match="Efficiencies"):
        CycleDesign(hp_shaft_efficiency=1.1)
