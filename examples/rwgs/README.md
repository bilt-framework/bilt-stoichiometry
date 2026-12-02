# RWGS with competing methanation

A steady-state illustrative reverse water-gas shift (RWGS) process. This is
a material-balance example, not a calibrated reactor, equilibrium model or
implementation of the AIA fuels model. See the
[chemical engineering review](../../docs/chemical-engineering-review.md)
for the decisions we would like reviewers to help make.

## Process boundary

```mermaid
flowchart LR
    FC["Fresh CO₂"] --> M["Mixer"]
    FH["Fresh H₂"] --> M
    M -->|"CO₂ + H₂"| R["Reactor: RWGS + methanation"]
    R -->|"CO₂, H₂, CO, CH₄, H₂O"| S["Ideal separation and splitting"]
    S -->|"CO + unrecycled H₂"| P["Dry syngas"]
    S -->|"CH₄, H₂O, unrecycled CO₂"| W["Other outlets"]
    S -->|"Recycled CO₂ and H₂"| M
```

The separator is an ideal bookkeeping operation, not a real separation
technology. The label "other outlets" corresponds to the model's `waste`
field; methane is not assumed to be physically worthless. The classification
of coproducts and purge streams is a question for review.

## Reactions and material balances

- RWGS: CO₂ + H₂ ⇌ CO + H₂O
- CO₂ methanation: CO₂ + 4H₂ ⇌ CH₄ + 2H₂O

The reversible arrows denote the chemical reactions, not an equilibrium
calculation. The example prescribes net forward extents using conversion
and selectivity.

| Species | RWGS | Methanation |
| --- | ---: | ---: |
| CO₂ | −1 | −1 |
| H₂ | −1 | −4 |
| CO | 1 | 0 |
| CH₄ | 0 | 1 |
| H₂O | 1 | 2 |

The table is in explanatory order; the implementation sorts species by name
and preserves reaction declaration order. The generic network uses the
same stoichiometric matrix for all operating conditions. In vector form,
outlet molar flow equals inlet molar flow plus the stoichiometric matrix
times the reaction extent-rate vector. Elemental balance is checked when
declaring the reactions.

Let $F_C$ denote fresh CO₂, $I_C$ reactor-inlet CO₂, $X$ single-pass
CO₂ conversion, $S$ CO selectivity (fraction of converted CO₂ forming CO),
$r_C$ and $r_H$ the fractions of unreacted CO₂ and H₂ recycled, and $R$
the dry product H₂/CO molar ratio. Flows and extent rates below are in mol/s.

The carbon feed, conversion and recycle balances imply:

$$
I_C = F_C + r_C(1-X)I_C
$$

$$
\dot{\xi}_{RWGS}=SXI_C,\qquad
\dot{\xi}_{meth}=(1-S)XI_C
$$

Both reactions consume one mole of CO₂ per mole of extent. All CO goes to
product, so the product hydrogen flow is $R\dot{\xi}_{RWGS}$.
The hydrogen balance requires fresh hydrogen to replace reaction
consumption and product hydrogen:

$$
F_H=\dot{\xi}_{RWGS}+4\dot{\xi}_{meth}+R\dot{\xi}_{RWGS}
$$

Unreacted reactor hydrogen is the product hydrogen divided by $1-r_H$;
the remainder of that unreacted hydrogen, after product removal, is recycled.
Hydrogen recycle changes internal circulation but not fresh hydrogen demand
under these ideal assumptions.

These are derived relationships for explanation and hand checking. In the
implementation, mixing, conversion, separation and recycle are expressed as
separate equations, and Bilt determines the coupled solution without using
a pre-eliminated recycle formula.

## Independent specifications

The reference forward calculation supplies six independent scalar
operating conditions in addition to the fixed reaction chemistry, molar
masses and separation rules:

| Specification | Value | Meaning |
| --- | ---: | --- |
| Fresh CO₂ feed | 20 mol/s | External carbon supply |
| Single-pass conversion | 0.50 | Fraction of reactor-inlet CO₂ consumed |
| CO selectivity | 0.80 | Fraction of converted CO₂ forming CO |
| CO₂ recycle fraction | 0.50 | Fraction of unreacted CO₂ returned |
| H₂ recycle fraction | 0.50 | Fraction of unreacted H₂ returned |
| Product H₂/CO ratio | 2.0 | Dry molar ratio |

An alternative tested specification replaces fresh CO₂ with CO production
(the RWGS extent rate); the model recovers the required fresh CO₂. The
remaining five conditions stay fixed. These are demonstrated well-posed
requests, not a claim that arbitrary combinations of six fields are
independent.

## Worked reference case

The carbon balance gives reactor-inlet CO₂ = 80/3 mol/s, converted CO₂ =
40/3 mol/s, RWGS extent rate = 32/3 mol/s and methanation extent rate =
8/3 mol/s. The product H₂ requirement is 64/3 mol/s; fresh hydrogen is
128/3 mol/s.

| Species (mol/s) | Fresh | Reactor inlet | Reactor outlet | Recycle | Syngas | Other outlets |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CO₂ | 20.000 | 26.667 | 13.333 | 6.667 | 0 | 6.667 |
| H₂ | 42.667 | 64.000 | 42.667 | 21.333 | 21.333 | 0 |
| CO | 0 | 0 | 10.667 | 0 | 10.667 | 0 |
| CH₄ | 0 | 0 | 2.667 | 0 | 0 | 2.667 |
| H₂O | 0 | 0 | 16.000 | 0 | 0 | 16.000 |

Using the rounded textbook molar masses in the example, the overall
material balance (before rounding) is:

| Check | Fresh | Syngas | Other outlets | Residual (fresh − outlets) |
| --- | ---: | ---: | ---: | ---: |
| Total mass (kg/s) | 0.965333 | 0.341333 | 0.624000 | 0 |
| Carbon (mol atoms/s) | 20 | 10.666667 | 9.333333 | 0 |
| Hydrogen (mol atoms/s) | 85.333333 | 42.666667 | 42.666667 | 0 |
| Oxygen (mol atoms/s) | 40 | 10.666667 | 29.333333 | 0 |

Internal recycle cancels at the overall process boundary. Total molecular
molar flow need not be conserved by a reaction; elemental and mass balances
are the relevant checks.

The [reference tests](../../tests/test_rwgs.py) independently assert the
external molar flows, recycle, total mass and elemental residuals, and test
inverse CO sizing, zero-recycle selectivity limits and scenario batching.
The internal stream table above is derived from the model equations;
displayed values are rounded.

## Assumptions and limits

Fresh feed contains only CO₂ and H₂, with no accumulation. All CO and
unrecycled H₂ become syngas. All methane, water and unrecycled CO₂ leave
through the other-outlet boundary. The model has no temperature, pressure,
phase, catalyst, equilibrium, kinetic or energy balance.

For the forward calculation, conversion and selectivity must lie in [0,1],
CO₂ recycle in [0,1], H₂ recycle in [0,1), and fresh feed and target ratio
must be non-negative. The carbon equation must be nonsingular:
$1-r_C(1-X)>0$. At zero CO production the ratio equation specifies zero
product hydrogen rather than a defined H₂/CO ratio. These are caller
assumptions, not enforced inequalities; other inverse requests may require
additional feasibility checks.

Rounded molar masses are supplied explicitly. No realistic separation
duties, compression, heat input or downstream FT chemistry are calculated.

## Questions for chemical engineers

1. Is the CO selectivity definition appropriate for this reaction set?
   What other reactions or conversion bases matter in a reference case?
2. How should the separator, recycle and purge be represented, and should
   methane be treated as a fuel, coproduct or waste?
3. Which specifications would be known in a real design or operating
   calculation? Which should be predicted from equilibrium or kinetics?
4. What thermodynamic state, enthalpy reference and energy duties should
   be added first?
5. Which feasibility and conservation checks should be mandatory, and
   what independent numerical reference case should we use next?

## Run and inspect

```sh
uv sync
uv run python -m examples.rwgs.demo
uv run pytest tests/test_rwgs.py
```

The [demo](demo.py) prints external mass flows by species. The
[chemistry](chemistry.py) declares the reaction set and rounded molar masses;
the [process model](model.py) specifies the process equations.
The `rwgs(...)` constructor supplies fixed chemistry tensors and returns
an ordinary `RWGSProcess` system; evaluate fields within
`with rwgs_process:`. It does not hide a solver or numerical calculation.
Species and reaction selections use masks, not special positions.

The example is independent of private data. Comparison against AIA's actual
process boundary and assumptions is a separate experiment.
