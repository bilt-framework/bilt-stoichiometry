from typing import Annotated

import pytest
from bilt import Domain, Implementation, Interface, QuantityTensor, axis, equation, field, system, tensor
from bilt.units import UNITLESS, mole, second
from bilt.units.dimensions import DIMENSIONLESS

from bilt_stoichiometry import (
    REACTIONS,
    SPECIES,
    Reaction,
    ReactionNetwork,
    Species,
    named_reactions,
    network_inputs,
    reaction_network,
)
from bilt_stoichiometry.models import MolarFlow, SpeciesFlows
from bilt_stoichiometry.network import ExtentRates, StoichiometricMatrix

ReactionShares = Annotated[QuantityTensor, DIMENSIONLESS, Domain((REACTIONS,))]

CO2 = Species("CO2", C=1, O=2)
H2 = Species("H2", H=2)
CO = Species("CO", C=1, O=1)
H2O = Species("H2O", H=2, O=1)
CH4 = Species("CH4", C=1, H=4)
N2 = Species("N2", N=2)
RWGS = Reaction({CO2: -1, H2: -1, CO: 1, H2O: 1})
METHANATION = Reaction({CO2: -1, H2: -4, CH4: 1, H2O: 2})
REACTION_SET = {"rwgs": RWGS, "methanation": METHANATION}
FEED = {CO2: 20.0, H2: 30.0, N2: 3.0}
EXPECTED_CHANGES = {CO2: -10.0, H2: -16.0, CO: 8.0, H2O: 12.0, CH4: 2.0, N2: 0.0}
EXPECTED_OUTLET = {CO2: 10.0, H2: 14.0, CO: 8.0, H2O: 12.0, CH4: 2.0, N2: 3.0}


def test_network_matrix() -> None:
    species, names, coefficients = network_inputs(REACTION_SET, inert_species=(N2,))
    assert names == ("rwgs", "methanation")
    assert [item.name for item in species] == ["CH4", "CO", "CO2", "H2", "H2O", "N2"]
    assert coefficients.values.tolist() == [[0, 1], [1, 0], [-1, -1], [-1, -4], [1, 2], [0, 0]]


@pytest.mark.parametrize("reactions", [REACTION_SET, dict(reversed(tuple(REACTION_SET.items())))])
def test_network_material_balances(reactions: dict[str, Reaction]) -> None:
    species, names, coefficients = network_inputs(reactions, inert_species=(N2,))
    rates = {"rwgs": 8.0, "methanation": 2.0}
    with reaction_network:
        result = ReactionNetwork(
            coefficients=coefficients,
            extent_rates=tensor([rates[name] for name in names], over=REACTIONS, unit=mole / second),
            inlet=tensor([FEED.get(item, 0.0) for item in species], over=SPECIES, unit=mole / second),
        )
        changes = dict(zip(species, result.changes.convert_to(mole / second).values, strict=True))
        outlet = dict(zip(species, result.outlet.convert_to(mole / second).values, strict=True))
    assert changes == pytest.approx(EXPECTED_CHANGES)
    assert outlet == pytest.approx(EXPECTED_OUTLET)
    # Independent elemental balances, not another evaluation of S times extent.
    assert outlet[CO2] + outlet[CO] + outlet[CH4] == pytest.approx(20.0)
    assert 2 * outlet[H2] + 2 * outlet[H2O] + 4 * outlet[CH4] == pytest.approx(60.0)
    assert 2 * outlet[CO2] + outlet[CO] + outlet[H2O] == pytest.approx(40.0)


def test_inverse_inlet_balance() -> None:
    species, names, coefficients = network_inputs(REACTION_SET, inert_species=(N2,))
    rates = {"rwgs": 8.0, "methanation": 2.0}
    with reaction_network:
        result = ReactionNetwork(
            coefficients=coefficients,
            extent_rates=tensor([rates[name] for name in names], over=REACTIONS, unit=mole / second),
            outlet=tensor([EXPECTED_OUTLET[item] for item in species], over=SPECIES, unit=mole / second),
        )
        inlet = dict(zip(species, result.inlet.convert_to(mole / second).values, strict=True))
    assert inlet == pytest.approx({item: FEED.get(item, 0.0) for item in species})


def test_empty_network_rejected() -> None:
    with pytest.raises(ValueError, match="named reaction"):
        network_inputs({})


def test_conflicting_species_identity_rejected() -> None:
    with pytest.raises(ValueError, match="Conflicting composition"):
        network_inputs(REACTION_SET, inert_species=(Species("CO2", C=1, O=1),))


@system
class Reactor(metaclass=Interface):
    coefficients: StoichiometricMatrix = field()
    inlet: SpeciesFlows = field()
    converted_co2: MolarFlow = field()
    shares: ReactionShares = field()
    outlet: SpeciesFlows = field()
    extent_rates: ExtentRates = field()


@equation
def connect_matrix(coefficients: StoichiometricMatrix, network: ReactionNetwork) -> bool:
    return coefficients == network.coefficients


@equation
def connect_inlet(inlet: SpeciesFlows, network: ReactionNetwork) -> bool:
    return inlet == network.inlet


@equation
def connect_outlet(outlet: SpeciesFlows, network: ReactionNetwork) -> bool:
    return outlet == network.outlet


@equation
def allocate_extent(converted_co2: MolarFlow, shares: ReactionShares, extent_rates: ExtentRates) -> bool:
    return extent_rates == shares * converted_co2


@equation
def connect_extent(extent_rates: ExtentRates, network: ReactionNetwork) -> bool:
    return extent_rates == network.extent_rates


def test_process_composes_with_network() -> None:
    species, _, coefficients = network_inputs(REACTION_SET, inert_species=(N2,))
    implementation = Implementation(
        Reactor,
        [connect_matrix, connect_inlet, connect_outlet, allocate_extent, connect_extent],
        internal_implementations={"network": reaction_network},
    )
    with implementation:
        result = Reactor(
            coefficients=coefficients,
            inlet=tensor([FEED.get(item, 0.0) for item in species], over=SPECIES, unit=mole / second),
            converted_co2=10 * mole / second,
            shares=tensor([0.8, 0.2], over=REACTIONS, unit=UNITLESS),
        )
        outlet = dict(zip(species, result.outlet.convert_to(mole / second).values, strict=True))
    assert outlet == pytest.approx(EXPECTED_OUTLET)


def test_network_broadcasts_operating_points() -> None:
    species, _, coefficients = network_inputs(REACTION_SET, inert_species=(N2,))
    scenario = axis("scenario")
    with reaction_network:
        result = ReactionNetwork(
            coefficients=coefficients,
            extent_rates=tensor([[8.0, 2.0], [4.0, 1.0]], over=(scenario, REACTIONS), unit=mole / second),
            inlet=tensor([FEED.get(item, 0.0) for item in species], over=SPECIES, unit=mole / second),
        )
        outlet = result.outlet.convert_to(mole / second)
    # Axes follow Bilt's evaluation order, not the order of supplied extent_rates.
    assert set(outlet.domain.axes) == {SPECIES, scenario}
    values = outlet.values
    if outlet.domain.axes[0] == SPECIES:
        values = values.T
    assert values[0].tolist() == pytest.approx([EXPECTED_OUTLET[item] for item in species])
    assert values[1].tolist() == pytest.approx([FEED.get(item, 0.0) + EXPECTED_CHANGES[item] / 2 for item in species])


def test_named_network_preserves_species_order_reaction_order_and_inert_rows() -> None:
    registry = {item.name: item for item in (CO2, H2, CO, H2O, CH4, N2)}
    declarations = {
        "methanation": {"CO2": -1, "H2": -4, "CH4": 1, "H2O": 2},
        "rwgs": {"CO2": -1, "H2": -1, "CO": 1, "H2O": 1},
    }
    named = named_reactions(registry, declarations)
    species, names, coefficients = network_inputs(named, inert_species=(N2,))
    expected_species, expected_names, expected = network_inputs(
        {"methanation": METHANATION, "rwgs": RWGS}, inert_species=(N2,)
    )
    assert species == expected_species
    assert names == expected_names == ("methanation", "rwgs")
    assert coefficients.domain == expected.domain
    assert coefficients.values.tolist() == expected.values.tolist()
