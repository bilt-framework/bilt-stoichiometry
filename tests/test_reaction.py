import pytest

from bilt_stoichiometry import Reaction, Species, named_reactions


def test_species_identity_and_composition() -> None:
    assert Species("H2O", H=2, O=1) == Species("H2O", O=1, H=2)
    assert Species("H2O", H=2, O=1) != Species("steam", H=2, O=1)


@pytest.mark.parametrize("count", [0, -1, 1.5, True])
def test_invalid_counts(count: int) -> None:
    with pytest.raises(ValueError, match="positive integers"):
        Species("invalid", H=count)


def test_balanced_reaction() -> None:
    water, hydrogen, oxygen = Species("H2O", H=2, O=1), Species("H2", H=2), Species("O2", O=2)
    reaction = Reaction({water: -2, hydrogen: 2, oxygen: 1})
    assert reaction.coefficient(water) == -2
    assert reaction.coefficient(hydrogen) == 2


def test_unbalanced_reaction() -> None:
    with pytest.raises(ValueError, match="not elementally balanced"):
        Reaction({Species("H2O", H=2, O=1): -1, Species("H2", H=2): 1, Species("O2", O=2): 1})


@pytest.mark.parametrize("coefficient", [0, -1.5, True])
def test_invalid_coefficients(coefficient: int) -> None:
    with pytest.raises(ValueError, match="nonzero integers"):
        Reaction({Species("H2O", H=2, O=1): coefficient, Species("H2", H=2): 1})


def test_named_reaction_preserves_validation_and_identity() -> None:
    water, hydrogen, oxygen = Species("H2O", H=2, O=1), Species("H2", H=2), Species("O2", O=2)
    registry = {item.name: item for item in (water, hydrogen, oxygen)}
    named = named_reactions(registry, {"electrolysis": {"H2O": -2, "H2": 2, "O2": 1}})
    assert named == {"electrolysis": Reaction({water: -2, hydrogen: 2, oxygen: 1})}
    assert any(item is water for item, _ in named["electrolysis"].coefficients)


@pytest.mark.parametrize(
    "coefficients,match",
    [
        ({"H2O": -2, "H2": 2, "oxygen": 1}, "Unknown species"),
        ({"H2O": -1, "H2": 1, "O2": 1}, "not elementally balanced"),
        ({"H2O": -2, "H2": 2, "O2": 0}, "nonzero integers"),
    ],
)
def test_named_reaction_rejects_invalid_declarations(coefficients: dict[str, int], match: str) -> None:
    registry = {item.name: item for item in (Species("H2O", H=2, O=1), Species("H2", H=2), Species("O2", O=2))}
    with pytest.raises(ValueError, match=match):
        named_reactions(registry, {"electrolysis": coefficients})


def test_named_reaction_rejects_registry_alias() -> None:
    with pytest.raises(ValueError, match="does not match"):
        named_reactions({"water": Species("H2O", H=2, O=1)}, {})


def test_named_reaction_rejects_blank_name() -> None:
    with pytest.raises(ValueError, match="must not be empty"):
        named_reactions({}, {" ": {}})
