# Claims of `paper/main.pdf`, with status

Each row names one statement of the note, its status and the evidence that supports it.
Status vocabulary:

* **proved** - the note gives an analytic argument. Independent review applies to the deposited version, not this untagged revision.
* **computed** - an exact identity, sign or rational enclosure, in exact or
  outward-interval arithmetic, replayed by a named script.
* **numerical evidence** - finite-cutoff diagonalization or sampled floating-point
  evaluation; never a hypothesis of a theorem.
* **open** - stated as an open problem.

| # | Statement | Status | Evidence |
| :-- | :-- | :-- | :-- |
| 1 | Released inequality `k_B T_pair^cold <= 2^26 (t^2/U) e^{-7U/(8 Omega)}` for polaronic pairing on even occupations with at most `M` phonons after the first rotation | input | “Model, notation, and the lifted quantity” |
| 2 | Five route families lose specified estimates: energy-resolving Schrieffer-Wolff, Gaussian domination, reflection positivity, Brascamp-Lieb log-concavity and cut Schrieffer-Wolff | analytic scaling, exact identities and finite examples; hot-bond comparison heuristic | “Five route families and their obstructions”; `replay/replay-fullgibbs.py` checks selected finite witnesses |
| 3 | Ground doublet of the full singlet operator: gap at most `U exp(-c_0 X)` with exponent `c_0 >= 0.655326` for `X >= X_0(x)` | proved upper bound; no sharp fixed-`x` rate asserted | Appendix B, weighted matrix estimate, parity min-max and scalar endpoint enclosure |
| 4 | Sub-barrier doublet splitting and the level count | proved | Appendix B, parity min-max and heat trace; `replay/replay-valley.py` samples thresholds and finite-cutoff gaps |
| 5 | All-temperature excursion probability for the canonical two-electron dimer, wall-strip pair-transfer matrix element between cutoff components of sub-barrier singlets, and fixed-wall commutator | proved | Appendix B, singlet and triplet heat traces and weighted strip mass and derivative |
| 6 | Volume-uniform barrier tensorization for replacements with magnitude `U` and `mu v'_x <= 0` on the changed sites | proved | pinching and trace-norm bound in “The many-body barrier does not soften” |
| 7 | Directed kernel exact bound with exponent `e^{-(U/Omega) coth(beta Omega/4)}` | proved, constants computed | `replay/replay-kernel.py` |
| 8 | Non-factorization: the conditional free Gaussian ratio `W_4/W_N` for a legal four-hop history exceeds the free directed maximum by a log margin of at least `3/4` for `U/Omega >= 20` at `beta Omega = 1`; separate finite interval enclosure at `U=40` | proved, finite margin enclosed | `replay/replay-kernel.py` |
| 9 | Short closed loops: the specified closed four-hop pair-return loop has combined two-site influence and odd-site atomic cost at most `3` at the stated times, including the strong-coupling limit | proved, constant computed | `replay/replay-kernel.py` |
| 10 | Facing plateaus: one-site cost at least `3UW/22`; additivity along a spatial skeleton is unproved | proved locally | `replay/replay-kernel.py` checks finite constants |
| 11 | Bare-frame hot-sector probability on the particle-hole-symmetric dimer is at least `(t/U)^2/4096` in the stated windows. The specified first-order channel coefficient tends to `1/4` in either frame. | proved; separate dimer Duhamel argument with its own constants; no rotated Gibbs lower bound | `replay/replay-vtail.py` (eight converged dimer diagonalizations as numerical evidence) |
| 12 | Same bare-frame floor at every site of a nearest-neighbour torus (`d >= 1`, `L >= 3`, `q = 2d`) or a finite vertex-transitive simple graph of degree `q >= 1`, with the stated degree-dependent constants | proved by the local commutator argument, not the dimer Duhamel expansion | “Hot-sector proof and virtual channels”; `replay/replay-vtail.py` |
| 13 | Charge order: full-Fock transform, strict local window at positive hopping (bipartite compression), and fixed-history trace with resolved cold labels | local bounds proved; no decorated-contour lemma or ordering theorem | Appendix G derives the bounds; the charge-order replays check local identities, coefficient enclosures and constants, not the trace-label convention or a normalized contour expansion |
| - | **Open problem:** normalized charged-skeleton influence bound. Neither necessity nor sufficiency for the full-Gibbs ceiling is proved. | open | “The remaining statement: a charged-skeleton influence bound” |

## What the scripts do and do not establish

The replays check exact identities, signs, rational and interval enclosures,
floating-point finite-dimensional diagonalizations and sampled thresholds.
The cutoff-dependent eigenvalues and sampled thresholds do not establish the
analytic bounds. None of the scripts certifies a thermodynamic statement.
`replay/replay-fullgibbs.py`, `replay/replay-cdw.py` and
`replay/replay-valley.py` additionally reject deliberately broken variants of
themselves, nine, twelve and six respectively, each of which must exit with status 1.

## What the note does not claim

The proposed exponentially small pairing ceiling for the full Gibbs state at fixed
frequency is neither proved nor disproved. No bound is proved or disproved for any critical temperature. No
material is claimed, no superconductivity is claimed, and no phase transition is proved
or excluded. The obstructions concern the specified estimates at the specified constants,
not the impossibility of the underlying questions. No released result changes status.
