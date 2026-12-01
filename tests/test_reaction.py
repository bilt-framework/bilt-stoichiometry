import pytest

from bilt_stoichiometry import Reaction, Species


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
