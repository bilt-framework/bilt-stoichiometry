import pytest
from bilt import Implementation, Interface, equation, field, system, tensor
from bilt.units import gram, kilogram, mole, second

from bilt_stoichiometry import (
    REACTIONS,
    SPECIES,
    Reaction,
    ReactionFlow,
    ReactionNetwork,
    Species,
    network_inputs,
    reaction_flow,
    reaction_inputs,
    reaction_network,
)
from bilt_stoichiometry.models import Coefficients, MolarFlow, SpeciesFlows

WATER = Species("H2O", H=2, O=1)
HYDROGEN = Species("H2", H=2)
OXYGEN = Species("O2", O=2)
ELECTROLYSIS = Reaction({WATER: -2, HYDROGEN: 2, OXYGEN: 1})


@pytest.mark.parametrize("extent", [0.0, 1.0, 5.0])
def test_electrolysis_forward(extent: float) -> None:
    species, _, coefficients = network_inputs({"electrolysis": ELECTROLYSIS})
    with reaction_network:
        result = ReactionNetwork(
            coefficients=coefficients, extent_rates=tensor([extent], over=REACTIONS, unit=mole / second)
        )
        actual = dict(zip(species, result.changes.convert_to(mole / second).values, strict=True))
    assert actual == pytest.approx({WATER: -2 * extent, HYDROGEN: 2 * extent, OXYGEN: extent})


@pytest.mark.parametrize("reference,change", [(WATER, -10.0), (HYDROGEN, 10.0), (OXYGEN, 5.0)])
def test_scalar_inverse_preserves_species_order(reference: Species, change: float) -> None:
    species, coefficients, weights = reaction_inputs(ELECTROLYSIS, reference=reference)
    assert species == (HYDROGEN, WATER, OXYGEN)
    assert weights.values.tolist() == [float(item == reference) for item in species]
    with reaction_flow:
        result = ReactionFlow(
            coefficients=coefficients, reference_weights=weights, reference_change=change * mole / second
        )
        assert float(result.extent_rate.convert_to(mole / second).value) == pytest.approx(5.0)
        actual = dict(zip(species, result.changes.convert_to(mole / second).values, strict=True))
    assert actual == pytest.approx({WATER: -10.0, HYDROGEN: 10.0, OXYGEN: 5.0})


def test_mass_flow_forward_and_inverse() -> None:
    species, _, coefficients = network_inputs({"electrolysis": ELECTROLYSIS})
    masses = {WATER: 18.0, HYDROGEN: 2.0, OXYGEN: 32.0}
    feed = {WATER: 9.0}
    expected = {WATER: 0.0, HYDROGEN: 1.0, OXYGEN: 8.0}
    inputs = {
        "coefficients": coefficients,
        "extent_rates": tensor([250.0], over=REACTIONS, unit=mole / second),
        "molar_masses": tensor([masses[item] for item in species], over=SPECIES, unit=gram / mole),
    }
    with reaction_network:
        forward = ReactionNetwork(
            **inputs,
            inlet_mass_flow=tensor([feed.get(item, 0.0) for item in species], over=SPECIES, unit=kilogram / second),
        )
        outlet = dict(zip(species, forward.outlet_mass_flow.convert_to(kilogram / second).values, strict=True))
        inverse = ReactionNetwork(
            **inputs,
            outlet_mass_flow=tensor([expected[item] for item in species], over=SPECIES, unit=kilogram / second),
        )
        inlet = dict(zip(species, inverse.inlet_mass_flow.convert_to(kilogram / second).values, strict=True))
    assert outlet == pytest.approx(expected)
    assert inlet == pytest.approx({item: feed.get(item, 0.0) for item in species})
    assert sum(outlet.values()) == pytest.approx(sum(inlet.values()))


@system
class Plant(metaclass=Interface):
    coefficients: Coefficients = field()
    reference_weights: Coefficients = field()
    hydrogen_output: MolarFlow = field()
    material_changes: SpeciesFlows = field()


@equation
def connect_coefficients(coefficients: Coefficients, cell: ReactionFlow) -> bool:
    return coefficients == cell.coefficients


@equation
def connect_reference(reference_weights: Coefficients, cell: ReactionFlow) -> bool:
    return reference_weights == cell.reference_weights


@equation
def connect_hydrogen(hydrogen_output: MolarFlow, cell: ReactionFlow) -> bool:
    return hydrogen_output == cell.reference_change


@equation
def connect_changes(material_changes: SpeciesFlows, cell: ReactionFlow) -> bool:
    return material_changes == cell.changes


def test_reaction_composes_as_subsystem() -> None:
    species, coefficients, weights = reaction_inputs(ELECTROLYSIS, reference=HYDROGEN)
    plant = Implementation(
        Plant,
        [connect_coefficients, connect_reference, connect_hydrogen, connect_changes],
        internal_implementations={"cell": reaction_flow},
    )
    with plant:
        result = Plant(coefficients=coefficients, reference_weights=weights, hydrogen_output=10 * mole / second)
        actual = dict(zip(species, result.material_changes.convert_to(mole / second).values, strict=True))
    assert actual == pytest.approx({WATER: -10.0, HYDROGEN: 10.0, OXYGEN: 5.0})
