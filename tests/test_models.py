import pytest
from bilt import Implementation, Interface, equation, field, system
from bilt.units import kilogram, mole, second

from bilt_stoichiometry import (
    Reaction,
    ReactionFlow,
    Species,
    extent_from_change,
    molar_changes,
    reaction_flow,
    reaction_inputs,
)
from bilt_stoichiometry.models import Coefficients, MolarFlow, SpeciesFlows

WATER = Species("H2O", H=2, O=1)
HYDROGEN = Species("H2", H=2)
OXYGEN = Species("O2", O=2)
ELECTROLYSIS = Reaction({WATER: -2, HYDROGEN: 2, OXYGEN: 1})


@pytest.mark.parametrize("extent", [0.0, 1.0, 5.0])
def test_electrolysis_forward(extent: float) -> None:
    result = molar_changes(ELECTROLYSIS, extent * mole / second)
    actual = {species: float(value.convert_to(mole / second).value) for species, value in result.items()}
    assert actual == pytest.approx({WATER: -2 * extent, HYDROGEN: 2 * extent, OXYGEN: extent})


@pytest.mark.parametrize("species,change", [(WATER, -10.0), (HYDROGEN, 10.0), (OXYGEN, 5.0)])
def test_electrolysis_inverse(species: Species, change: float) -> None:
    extent = extent_from_change(ELECTROLYSIS, species, change * mole / second)
    assert float(extent.convert_to(mole / second).value) == pytest.approx(5.0)


def test_mass_flow_with_independent_molar_masses() -> None:
    # Rounded atomic masses H=1 and O=16 g/mol, for an idealised example.
    masses = {WATER: 0.018, HYDROGEN: 0.002, OXYGEN: 0.032}
    extent = extent_from_change(ELECTROLYSIS, HYDROGEN, 500 * mole / second)
    changes = molar_changes(ELECTROLYSIS, extent)
    flows = {
        species: float((change * (masses[species] * kilogram / mole)).convert_to(kilogram / second).value)
        for species, change in changes.items()
    }
    assert flows == pytest.approx({WATER: -9.0, HYDROGEN: 1.0, OXYGEN: 8.0})
    assert sum(flows.values()) == pytest.approx(0.0)


def test_wrong_direction_rejected() -> None:
    with pytest.raises(ValueError, match="reaction direction"):
        extent_from_change(ELECTROLYSIS, HYDROGEN, -1 * mole / second)


@pytest.mark.parametrize("rate", [-1.0, float("inf"), float("nan")])
def test_invalid_extent_rejected(rate: float) -> None:
    with pytest.raises(ValueError, match="finite scalar"):
        molar_changes(ELECTROLYSIS, rate * mole / second)


@pytest.mark.parametrize("reference", [WATER, HYDROGEN, OXYGEN])
def test_native_reaction_system(reference: Species) -> None:
    species, coefficients = reaction_inputs(ELECTROLYSIS, reference=reference)
    assert species[0] == reference
    assert tuple(coefficients.values) == tuple(ELECTROLYSIS.coefficient(item) for item in species)
    with reaction_flow:
        result = ReactionFlow(
            coefficients=coefficients, reference_change=5 * ELECTROLYSIS.coefficient(reference) * mole / second
        )
        assert float(result.extent_rate.convert_to(mole / second).value) == pytest.approx(5.0)
        changes = result.changes.convert_to(mole / second).values
    assert dict(zip(species, changes, strict=True)) == pytest.approx({WATER: -10.0, HYDROGEN: 10.0, OXYGEN: 5.0})


def test_native_forward_reference_change() -> None:
    _, coefficients = reaction_inputs(ELECTROLYSIS, reference=OXYGEN)
    with reaction_flow:
        result = ReactionFlow(coefficients=coefficients, extent_rate=5 * mole / second)
        assert float(result.reference_change.convert_to(mole / second).value) == pytest.approx(5.0)


@system
class Plant(metaclass=Interface):
    coefficients: Coefficients = field()
    hydrogen_output: MolarFlow = field()
    material_changes: SpeciesFlows = field()


@equation
def connect_coefficients(coefficients: Coefficients, cell: ReactionFlow) -> bool:
    return coefficients == cell.coefficients


@equation
def connect_hydrogen(hydrogen_output: MolarFlow, cell: ReactionFlow) -> bool:
    return hydrogen_output == cell.reference_change


@equation
def connect_changes(material_changes: SpeciesFlows, cell: ReactionFlow) -> bool:
    return material_changes == cell.changes


def test_reaction_composes_as_subsystem() -> None:
    species, coefficients = reaction_inputs(ELECTROLYSIS, reference=HYDROGEN)
    plant = Implementation(
        Plant,
        [connect_coefficients, connect_hydrogen, connect_changes],
        internal_implementations={"cell": reaction_flow},
    )
    with plant:
        result = Plant(coefficients=coefficients, hydrogen_output=10 * mole / second)
        changes = result.material_changes.convert_to(mole / second).values
    assert dict(zip(species, changes, strict=True)) == pytest.approx({WATER: -10.0, HYDROGEN: 10.0, OXYGEN: 5.0})
