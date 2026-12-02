# RWGS with competing methanation

A steady-state illustrative process, not a calibrated reactor or the AIA fuels model.

- Fresh feed consists only of CO2 and H2; no accumulation.
- Both reactions consume one CO2 per extent. A specified single-pass conversion and CO selectivity determine their extents.
- Perfect separation recycles specified fractions of unreacted CO2 and H2.
- All CO and unrecycled H2 become syngas. Methane, water and unrecycled CO2 are waste.
- Fresh hydrogen is determined by consumption and the target dry product H2/CO ratio, with hydrogen recycle accounted for.
- CO2 and H2 recycle are expressed as separate mixing, conversion and separation balances. Bilt is responsible for determining the coupled solve, rather than an analytically eliminated recycle formula. The generic network determines net consumption and production.
- Rounded textbook molar masses are supplied explicitly. No energy, pressure, catalyst, kinetic or equilibrium model is included.

Inputs are physically meaningful when conversion and selectivity are in [0,1], CO2 recycle is in [0,1], H2 recycle is in [0,1), the fresh feed and target ratio are non-negative, and the CO2 feed equation is nonsingular. At zero CO selectivity the ratio equation specifies zero product H2, rather than a defined H2/CO ratio. These are caller assumptions, not enforced inequality constraints.

The `rwgs(...)` constructor supplies the fixed chemistry tensors and returns an ordinary `RWGSProcess` system. It does not evaluate or solve anything; use it within `with rwgs_process:`. The underlying interface still declares these tensors because the pinned Bilt API has no public fixed tensor binding mechanism. Species and reaction selections use masks, not special positions. Direct mass conversion equations remain preferable to three stream subsystems requiring nine connection equations.

Run `uv run python -m examples.rwgs.demo`. The example is independent of any private model or data. Numerical comparison against AIA's actual process boundary and assumptions is a separate experiment.
