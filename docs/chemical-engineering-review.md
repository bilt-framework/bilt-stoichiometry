# Chemical engineering review

This prototype explores how to represent reactions and steady-state material
balances in reusable process models. It is a companion to the
[chemical engineering review in Bilt Fuels](https://github.com/aviation-impact-accelerator/bilt-fuels/blob/main/docs/chemical-engineering-review.md),
which explores pathway boundaries, process reuse and production sizing.
The two prototypes are not integrated; neither is a validated plant model.

## What to review

No programming or Bilt knowledge is needed. Start with the
[worked RWGS process](../examples/rwgs/README.md), which introduces competing
reactions, conversion, selectivity, ideal separation and recycle. Review the
physical assumptions, balances and useful specifications before looking at
the implementation.

The generic reaction network is separate from the process-specific
relationships. A reaction declares species, elemental compositions and
signed stoichiometric coefficients. Negative coefficients denote reactants;
positive coefficients denote products. Reaction extent rates are in mol/s.

For a species-by-reaction stoichiometric matrix $N$, extent-rate vector
$\dot{\boldsymbol{\xi}}$ and species molar-flow vectors:

$$
\dot{\mathbf n}_{out}=\dot{\mathbf n}_{in}+N\dot{\boldsymbol{\xi}}
$$

If $A$ is the element-by-species composition matrix, a balanced reaction
satisfies $AN=0$. Species mass flows are obtained by multiplying each
species molar flow by its molar mass. This formulation is independent of
conversion, kinetics, equilibrium and the arrangement of equipment.

The library checks elemental balance exactly when declaring a reaction.
It does not automatically balance reactions or infer molar masses. A caller
can supply raw coefficient tensors and signed algebraic flows, so the
declaration check is not a universal guarantee of physical validity.

## What is demonstrated and what is missing

| Topic | Demonstrated | Not yet represented or guaranteed |
| --- | --- | --- |
| Chemistry | Several balanced reactions with shared species; inert species supported by the network | Reaction database, automatic balancing, charge balance |
| Material balances | Molar and mass flows; mixing and ideal recycle in the RWGS example | General separation, phase splits, accumulation |
| Specifications | Extent rates; prescribed conversion and selectivity in RWGS | Kinetics, equilibrium, feasibility bounds |
| Inverse calculations | Inlet from outlet and supplied extents; selected scalar inverse calculations; RWGS fresh CO₂ from CO production | Arbitrary inverse extent calculations, underdetermined or nonlinear problems |
| Stream representation | Named species axis with explicit order; operating-point axes | Species-labelled coordinate alignment, thermodynamic state and property models |
| Energy | No energy balance | Enthalpy, heat duty, shaft work and reference states |

A numerical solution is not necessarily physically feasible. Non-negative
flows, valid fractions, reactant availability and independent specifications
need to be checked separately. The RWGS example has explicit regression
checks for mass and elemental conservation, not a general runtime
conservation or feasibility validator.

## Questions for review

| Decision | Questions for chemical engineers |
| --- | --- |
| Reaction definitions | Is the species/stoichiometric-matrix representation suitable? Which charge, phase or identity information is required? |
| Specifications | Which conversion bases and selectivity definitions should be explicit? When should extent, equilibrium or rate expressions replace them? |
| Streams | What is the minimum state needed to connect equipment? How should species ordering, missing species, phases and thermodynamic properties be handled? |
| Unit operations | Should reaction, mixing, separation, heating and recycle each have distinct interfaces? Which belong inside one process boundary? |
| Conservation and feasibility | What should be enforced by construction, checked after solving, or reported as an engineering warning? How should inconsistent specifications be handled? |
| Inverse sizing | Which inverse requests are meaningful in practice? What independent information is needed to make them well posed? |
| Fidelity and energy | What reference states and thermodynamic property methods are required to add heat duty and replace simple energy surrogates? |

## Suggested feedback

Review the RWGS flowsheet and numerical example. Identify an incorrect or
missing physical assumption, a useful alternative specification, or a
different boundary between processes. If possible, provide a small
hand-checkable reference case (inputs, expected outputs, units and tolerance).
That is more useful at this stage than proposing new software abstractions.

The next modelling step should be selected with the Fuels reviewers, rather
than assuming the current reaction network or stream representation is the
final architecture.
