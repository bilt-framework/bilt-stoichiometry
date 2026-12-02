"""Two-shaft demonstration with the validated complete-combustion model.

Compressor equations adapted from Bilt's two-shaft worked example at 0.5.0rc2.
The scalar driver explicitly crosses the nonlinear combustor boundary.
"""

from dataclasses import dataclass
from math import isfinite
from typing import Annotated

from bilt import Implementation, Interface, Quantity, equation, field, system
from bilt.units import UNITLESS, absolute_kelvin, joule, kelvin, kilogram, second, watt
from bilt.units.dimensions import DIMENSIONLESS, ENERGY, MASS, POWER, TEMPERATURE, TIME

from bilt_stoichiometry.thermodynamics import AbsoluteTemperature
from examples.combustor.chemistry import CO2, SPECIES_ORDER
from examples.combustor.energy import FLOW_UNIT, H_UNIT, combustor_energy, prepare_combustor, solve_outlet_temperature
from examples.combustor.model import combustor, combustor_process

SpecificHeat = Annotated[Quantity, ENERGY / (MASS * TEMPERATURE)]
SpecificWork = Annotated[Quantity, ENERGY / MASS]
MassFlow = Annotated[Quantity, MASS / TIME]
Power = Annotated[Quantity, POWER]
Ratio = Annotated[Quantity, DIMENSIONLESS]
MASS_UNIT = kilogram / second
CP_UNIT = joule / kilogram / kelvin
WORK_UNIT = joule / kilogram


@system
class Compressor(metaclass=Interface):
    inlet_temperature: AbsoluteTemperature = field()
    outlet_temperature: AbsoluteTemperature = field()
    pressure_ratio: Ratio = field()
    isentropic_efficiency: Ratio = field()
    gamma: Ratio = field()
    specific_heat: SpecificHeat = field()
    specific_work: SpecificWork = field()


@equation
def compressor_temperature_relation(
    inlet_temperature: AbsoluteTemperature,
    outlet_temperature: AbsoluteTemperature,
    pressure_ratio: Ratio,
    isentropic_efficiency: Ratio,
    gamma: Ratio,
) -> bool:
    return (outlet_temperature - inlet_temperature) * isentropic_efficiency == (
        inlet_temperature - (0.0 * absolute_kelvin)
    ) * (pressure_ratio ** ((gamma - 1.0) / gamma) - 1.0)


@equation
def compressor_work_relation(
    specific_work: SpecificWork,
    specific_heat: SpecificHeat,
    inlet_temperature: AbsoluteTemperature,
    outlet_temperature: AbsoluteTemperature,
) -> bool:
    return specific_work == specific_heat * (outlet_temperature - inlet_temperature)


compressor_model = Implementation(
    Compressor,
    [
        compressor_temperature_relation,
        compressor_work_relation,
    ],
)


@system
class ShaftTrain(metaclass=Interface):
    """Shaft power balances with distinct compressor and turbine mass flows."""

    air_mass_flow: MassFlow = field()
    gas_mass_flow: MassFlow = field()
    lp_compressor_work: SpecificWork = field()
    hp_compressor_work: SpecificWork = field()
    lp_compressor_power: Power = field()
    hp_compressor_power: Power = field()
    turbine_specific_heat: SpecificHeat = field()
    turbine_inlet_temperature: AbsoluteTemperature = field()
    hp_turbine_exit_temperature: AbsoluteTemperature = field()
    exhaust_temperature: AbsoluteTemperature = field()
    hp_turbine_power: Power = field()
    lp_turbine_power: Power = field()
    hp_shaft_efficiency: Ratio = field()
    lp_shaft_efficiency: Ratio = field()
    shaft_power: Power = field()
    chemical_power: Power = field()
    thermal_efficiency: Ratio = field()


@equation
def lp_compressor_power_relation(
    lp_compressor_power: Power, lp_compressor_work: SpecificWork, air_mass_flow: MassFlow
) -> bool:
    return lp_compressor_power == air_mass_flow * lp_compressor_work


@equation
def hp_compressor_power_relation(
    hp_compressor_power: Power, hp_compressor_work: SpecificWork, air_mass_flow: MassFlow
) -> bool:
    return hp_compressor_power == air_mass_flow * hp_compressor_work


@equation
def hp_turbine_power_relation(
    hp_turbine_power: Power,
    gas_mass_flow: MassFlow,
    turbine_specific_heat: SpecificHeat,
    turbine_inlet_temperature: AbsoluteTemperature,
    hp_turbine_exit_temperature: AbsoluteTemperature,
) -> bool:
    return hp_turbine_power == gas_mass_flow * turbine_specific_heat * (
        turbine_inlet_temperature - hp_turbine_exit_temperature
    )


@equation
def lp_turbine_power_relation(
    lp_turbine_power: Power,
    gas_mass_flow: MassFlow,
    turbine_specific_heat: SpecificHeat,
    hp_turbine_exit_temperature: AbsoluteTemperature,
    exhaust_temperature: AbsoluteTemperature,
) -> bool:
    return lp_turbine_power == gas_mass_flow * turbine_specific_heat * (
        hp_turbine_exit_temperature - exhaust_temperature
    )


@equation
def hp_shaft_balance(hp_compressor_power: Power, hp_turbine_power: Power, hp_shaft_efficiency: Ratio) -> bool:
    return hp_compressor_power == hp_shaft_efficiency * hp_turbine_power


@equation
def lp_shaft_balance(
    lp_compressor_power: Power, lp_turbine_power: Power, lp_shaft_efficiency: Ratio, shaft_power: Power
) -> bool:
    return lp_shaft_efficiency * lp_turbine_power == lp_compressor_power + shaft_power


@equation
def efficiency_relation(thermal_efficiency: Ratio, chemical_power: Power, shaft_power: Power) -> bool:
    return thermal_efficiency * chemical_power == shaft_power


shaft_train = Implementation(
    ShaftTrain,
    [
        lp_compressor_power_relation,
        hp_compressor_power_relation,
        hp_turbine_power_relation,
        lp_turbine_power_relation,
        hp_shaft_balance,
        lp_shaft_balance,
        efficiency_relation,
    ],
)


@dataclass(frozen=True)
class CycleDesign:
    """Scalar operating assumptions in SI units; outlet pressure is not solved."""

    inlet_temperature: float = 288.0
    fuel_temperature: float = 300.0
    exhaust_temperature: float = 800.0
    lp_pressure_ratio: float = 2.0
    hp_pressure_ratio: float = 6.0
    lp_compressor_efficiency: float = 0.88
    hp_compressor_efficiency: float = 0.86
    hp_shaft_efficiency: float = 0.99
    lp_shaft_efficiency: float = 0.99
    air_gamma: float = 1.4
    air_cp: float = 1005.0
    gas_cp: float = 1150.0

    def __post_init__(self) -> None:
        positive = (
            self.inlet_temperature,
            self.fuel_temperature,
            self.exhaust_temperature,
            self.air_cp,
            self.gas_cp,
        )
        efficiencies = (
            self.lp_compressor_efficiency,
            self.hp_compressor_efficiency,
            self.hp_shaft_efficiency,
            self.lp_shaft_efficiency,
        )
        if not all(isfinite(value) and value > 0 for value in positive):
            raise ValueError("Temperatures and specific heats must be positive and finite")
        if not all(isfinite(value) and 0 < value <= 1 for value in efficiencies):
            raise ValueError("Efficiencies must be in (0, 1]")
        if not all(isfinite(value) and value >= 1 for value in (self.lp_pressure_ratio, self.hp_pressure_ratio)):
            raise ValueError("Compressor pressure ratios must be finite and at least one")
        if not isfinite(self.air_gamma) or self.air_gamma <= 1:
            raise ValueError("Air gamma must be finite and greater than one")


@dataclass(frozen=True)
class CycleResult:
    """Scalar SI outputs; thermal efficiency is based on gas-phase LHV at 300 K."""

    lp_compressor_exit_temperature: float
    hp_compressor_exit_temperature: float
    turbine_inlet_temperature: float
    hp_turbine_exit_temperature: float
    exhaust_temperature: float
    fuel_rate: float
    air_mass_flow: float
    fuel_mass_flow: float
    exhaust_mass_flow: float
    co2_mass_flow: float
    lp_compressor_power: float
    hp_compressor_power: float
    hp_turbine_power: float
    lp_turbine_power: float
    shaft_power: float
    chemical_power: float
    thermal_efficiency: float


def compressor_stage(
    temperature: float, pressure_ratio: float, efficiency: float, design: CycleDesign
) -> tuple[float, Quantity]:
    with compressor_model:
        stage = Compressor(
            inlet_temperature=float(temperature) * absolute_kelvin,
            pressure_ratio=float(pressure_ratio) * UNITLESS,
            isentropic_efficiency=float(efficiency) * UNITLESS,
            gamma=float(design.air_gamma) * UNITLESS,
            specific_heat=float(design.air_cp) * CP_UNIT,
        )
        return float(stage.outlet_temperature.convert_to(absolute_kelvin).value), stage.specific_work


def run_cycle(
    fractions: tuple[float, float, float],
    air_rate: float,
    *,
    fuel_rate: float | None = None,
    turbine_inlet_temperature: float | None = None,
    heat_loss: float = 0.0,
    design: CycleDesign = CycleDesign(),
) -> CycleResult:
    """Prescribe either fuel mol/s or turbine inlet K, with fixed air mol/s.

    The combustor uses NASA7 enthalpies; turbomachinery retains constant cp
    and the LP exit temperature boundary of the original worked example.
    """
    if (fuel_rate is None) == (turbine_inlet_temperature is None):
        raise ValueError("Specify exactly one of fuel rate and turbine inlet temperature")
    if not isfinite(air_rate) or air_rate <= 0 or not isfinite(heat_loss) or heat_loss < 0:
        raise ValueError("Require positive air flow and nonnegative finite heat loss")
    fractions = tuple(float(value) for value in fractions)
    air_rate, heat_loss = float(air_rate), float(heat_loss)
    t2, lp_work = compressor_stage(
        design.inlet_temperature, design.lp_pressure_ratio, design.lp_compressor_efficiency, design
    )
    t3, hp_work = compressor_stage(t2, design.hp_pressure_ratio, design.hp_compressor_efficiency, design)
    prepared = prepare_combustor(fractions, float(design.fuel_temperature), t3)
    if fuel_rate is None:
        t4 = float(turbine_inlet_temperature)
        with combustor_energy:
            balance = prepared.balance_at(t4, air_rate=air_rate * FLOW_UNIT, heat_loss=heat_loss * watt)
            fuel_rate = float(balance.fuel_rate.convert_to(FLOW_UNIT).value)
    else:
        fuel_rate = float(fuel_rate)
        t4 = solve_outlet_temperature(prepared, fuel_rate, air_rate, heat_loss)
    prepared.validate_rates(fuel_rate, air_rate)
    if fuel_rate <= 0 or t4 <= t3:
        raise ValueError("The powered cycle requires positive fuel and temperature rise")

    methane, hydrogen, dodecane = (fraction * fuel_rate * FLOW_UNIT for fraction in fractions)
    with combustor_process:
        material = combustor(
            methane=methane,
            hydrogen=hydrogen,
            dodecane=dodecane,
            air_molar_flow=air_rate * FLOW_UNIT,
        )
        air_mass = material.air_mass_flow
        fuel_mass = material.fuel_mass_flow
        gas_mass = material.exhaust_mass_flow
        co2 = material.outlet_mass.convert_to(MASS_UNIT).values[SPECIES_ORDER.index(CO2)]

    # The same enthalpy balance gives the molar gas-phase heat of combustion
    # when all streams are at 300 K. Water remains vapour (LHV convention).
    reference = prepare_combustor(fractions, 300.0, 300.0)
    with combustor_energy:
        lhv_model = reference.balance_at(300.0)
        lhv = float(lhv_model.fuel_energy.convert_to(H_UNIT).value)
    chemical_power = fuel_rate * lhv
    if not isfinite(chemical_power) or chemical_power <= 0:
        raise ValueError("Expected positive finite chemical power")

    with shaft_train:
        train = ShaftTrain(
            air_mass_flow=air_mass,
            gas_mass_flow=gas_mass,
            lp_compressor_work=lp_work,
            hp_compressor_work=hp_work,
            turbine_specific_heat=float(design.gas_cp) * CP_UNIT,
            turbine_inlet_temperature=t4 * absolute_kelvin,
            exhaust_temperature=float(design.exhaust_temperature) * absolute_kelvin,
            hp_shaft_efficiency=float(design.hp_shaft_efficiency) * UNITLESS,
            lp_shaft_efficiency=float(design.lp_shaft_efficiency) * UNITLESS,
            chemical_power=chemical_power * watt,
        )
        t5 = float(train.hp_turbine_exit_temperature.convert_to(absolute_kelvin).value)
        shaft_power = float(train.shaft_power.convert_to(watt).value)
        if not design.exhaust_temperature < t5 <= t4 or shaft_power <= 0:
            raise ValueError("Prescribed exhaust temperature does not yield a powered turbine expansion")
        return CycleResult(
            t2,
            t3,
            t4,
            t5,
            design.exhaust_temperature,
            fuel_rate,
            float(air_mass.convert_to(MASS_UNIT).value),
            float(fuel_mass.convert_to(MASS_UNIT).value),
            float(gas_mass.convert_to(MASS_UNIT).value),
            float(co2),
            float(train.lp_compressor_power.convert_to(watt).value),
            float(train.hp_compressor_power.convert_to(watt).value),
            float(train.hp_turbine_power.convert_to(watt).value),
            float(train.lp_turbine_power.convert_to(watt).value),
            shaft_power,
            chemical_power,
            float(train.thermal_efficiency.convert_to(UNITLESS).value),
        )
