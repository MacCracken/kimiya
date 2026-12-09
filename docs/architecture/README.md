# Architecture notes

Non-obvious constraints, quirks, and invariants that a reader cannot derive from the code alone. Numbered chronologically — never renumber.

Not decisions (those live in [`../adr/`](../adr/)) and not guides (those live in [`../guides/`](../guides/)). An item here describes *how the world is*, not *what we chose* or *how to do something*.

## Items

- [001 — The vendored correctly rounded set is a contract](001-vendored-mathx.md): who copies `src/mathx.cyr`'s primitives and tables by name, the roots and internals they call, their layouts and error bounds, the tables' `const` form (2.0.2), and the rule that a change to any of it is versioned and announced.
