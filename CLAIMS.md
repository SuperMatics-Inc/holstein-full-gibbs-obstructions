# Claims of `paper/main.pdf`, with status

Each row names one statement of the note, its status and the evidence that supports it.
Status vocabulary:

* **proved** - the note gives an analytic argument. Independent review applies to the deposited version, not this untagged revision.
* **computed** - an exact identity, sign or rational enclosure, in exact or
  outward-interval arithmetic, replayed by a named script.
* **numerical evidence** - converged finite-dimensional diagonalization; never a
  hypothesis of any theorem.
* **open** - stated as an open problem.

| # | Statement | Status | Evidence |
| --- | --- | --- | --- |
| 1 | Cold-projected ceiling of the released argument: `k_B T_pair^cold <= 2^26 (t^2/U) e^{-7U/(8 Omega)}` on the cold manifold | used as an input, not re-derived | cited by DOI under “Model, notation and the cold-projected input” |
| 2 | Five route families lose the specified estimates: resonant energy-resolving Schrieffer-Wolff, Gaussian domination of the influence, reflection positivity, Brascamp-Lieb log-concavity and cut Schrieffer-Wolff | exact or finite witnesses as stated; the hot-bond norm comparison is heuristic | “Five routes and where their estimates fail”; `replay/replay-fullgibbs.py` |
| 3 | Ground doublet: the distortion-coordinate two-site problem has a ground doublet with threshold constant `c_0 >= 0.655326` | proved; downward-rounded constant | “Distortion-coordinate bounds and locality”; see [errata](CHANGES-READABLE.md#statement-corrections) |
| 4 | All sub-barrier doublets and the counting bound that follows | proved | `replay/replay-valley.py` |
| 5 | Excursion bound at every temperature for the distortion coordinate; the wall commutator uses a fixed localized profile | proved | `replay/replay-valley.py` checks finite arithmetic, not the wall estimate |
| 6 | Volume-uniform barrier tensorization for replacements with magnitude `U` and `mu v'_x <= 0` on the changed sites | proved | pinching and trace-norm bound in “The many-body barrier does not soften” |
| 7 | Directed kernel exact bound with exponent `e^{-(U/Omega) coth(beta Omega/4)}` | proved, constants computed | `replay/replay-kernel.py` |
| 8 | Non-factorization: an explicit legal history with four bond charges exceeds the free directed maximum by at least `3/4` for every `U/Omega >= 20` at `beta Omega = 1`, with an interval margin | proved, margin computed | `replay/replay-kernel.py` |
| 9 | Short closed loops: the specified closed four-hop pair-return loop costs action at most `3`, independently of `U/Omega` | proved, constant computed | `replay/replay-kernel.py` |
| 10 | Facing plateaus: local cost `3UW/22` per facing plateau, which does not add along a spatial skeleton | proved, constant computed | `replay/replay-kernel.py` |
| 11 | Bare-frame hot-sector weight on the half-filled dimer is at least `(t/U)^2/4096` in a fixed `beta Omega` window and for the stated small `Omega/U` and `t = O(Omega^3/U^2)`. The specified normalized first-order channel tends to `1/4` in either frame. | proved; separate dimer Duhamel argument with its own constants; no rotated Gibbs lower bound | `replay/replay-vtail.py` (eight converged dimer diagonalizations as numerical evidence) |
| 12 | Same bare-frame floor at every site of a nearest-neighbour torus (`d >= 1`, `L >= 3`, `q = 2d`) or a finite vertex-transitive simple graph of degree `q >= 1`, with the stated degree-dependent constants | proved by the local commutator argument, not the dimer Duhamel expansion | “Hot-sector proof and virtual channels”; `replay/replay-vtail.py` |
| 13 | Charge order: the full-Fock transform of the pseudospin theory, the local frequency window, the fixed-history trace bound, and the observation that the nearest rigorous theorem does not supply the decorated-contour lemma | lemmas proved; the charge-order conclusion is open | `replay/replay-cdw.py` and `replay/independent-cdw.py` |
| - | **Open problem:** a normalized charged-skeleton influence bound. Neither necessity nor sufficiency for the full-Gibbs ceiling is proved. | open | “A precise open problem” |

## What the scripts do and do not establish

The replay scripts check finite arithmetic: identities, signs, rational enclosures,
determinants and finite-dimensional diagonalizations, in exact rational or
outward-interval arithmetic with floats never used for admission. They are not
certificates for any thermodynamic statement, and passing them proves none of the
analytic steps. `replay/replay-fullgibbs.py`, `replay/replay-cdw.py` and
`replay/replay-valley.py` additionally reject deliberately broken variants of
themselves, nine, twelve and six respectively, each of which must exit with status 1.

## What the note does not claim

No pairing ceiling is proved or disproved for the Gibbs state of the unprojected
Hamiltonian, and no bound is proved or disproved for any critical temperature. No
material is claimed, no superconductivity is claimed, and no phase transition is proved
or excluded. The obstructions concern the specified estimates at the specified constants,
not the impossibility of the underlying questions. No released result changes status.
