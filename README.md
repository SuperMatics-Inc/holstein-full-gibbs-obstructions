# Obstructions to lifting cold-phonon pairing bounds to the full Gibbs state in the Holstein model

For the spinful Holstein model with strong on-site attraction relative to the phonon frequency, a released pairing-temperature bound is known only after restricting to even occupations and a bounded phonon number. This note leaves open whether the bound holds for the full Gibbs state and does not establish a phase transition or material claim. It identifies five specified proof estimates that fail, a dimer distortion bound that does not solve the lattice locality step, and a full-Gibbs hot-sector lower bound. The related positive-temperature charge-order question also remains open.

![Status map of the argument and open questions](paper/figures/argument-map.png)

| Finding | Scope | Status |
| :-- | :-- | :-- |
| Cold-projected pairing ceiling | Even site occupations and phonon number at most `M` | input |
| Five route estimates | Explicit witnesses at the stated parameters; hot-bond norm comparison heuristic | exact or computed as stated |
| Distortion-coordinate bounds | Dimer splitting and volume-uniform barrier, under stated hypotheses | proved |
| Hot-sector population | Dimer and stated graph classes, in fixed temperature windows | proved |
| Full-Gibbs pairing ceiling and charge order | Both questions remain unresolved | open |

Research record: [Obstructions to lifting cold-phonon pairing bounds to the full Gibbs state in the Holstein model](https://supermatics.io/research/full-gibbs-pairing-obstructions).

Davis Rens, SuperMatics Inc., [davisrens@gmail.com](mailto:davisrens@gmail.com), [ORCID 0000-0001-5839-5197](https://orcid.org/0000-0001-5839-5197)

| | |
| :-- | :-- |
| Preprint | [10.5281/zenodo.24419885](https://doi.org/10.5281/zenodo.24419885) |
| Replay supplement | [10.5281/zenodo.24419889](https://doi.org/10.5281/zenodo.24419889) |
| Version | Public preprint 1.0.0, 21 November 2026; readable revision untagged |
| Manuscript | [Local readable PDF](paper/main.pdf), 32 pages; the deposited PDF has 28 pages |

This checkout preserves the public release's replay supplement and includes an untagged readability revision. The two DOIs still identify version 1.0.0. The local PDF is neither a new deposit nor an independently reviewed revision. The [change record](CHANGES-READABLE.md) records the statement audit and exact corrections. [`MANIFEST.sha256`](MANIFEST.sha256) pins the current checkout; [`replay/SHA256SUMS`](replay/SHA256SUMS) is unchanged from the release.

## What the paper does

For the spinful Holstein model at large `U/Omega`, a released argument bounds the polaronic
pair-decay temperature by `2^26 (t^2/U) exp(-7U/(8 Omega))`, but only on a cold manifold
that keeps the odd-site occupation zero and the phonon occupation below
`M = floor(U/(64 Omega))` at every site. Whether the same ceiling holds for the Gibbs state
of the unprojected Hamiltonian is open, and this note does not close it. It records why five
natural route families fail at the level of specified estimates, quantifies what any
surviving route must control, and isolates the remaining statement.

1. **Five obstructed route families.** Operator Schrieffer-Wolff with phonon-number
   Lyapunov bounds, Gaussian domination of the Lang-Firsov influence functional, reflection
   positivity in the phonon coordinate, log-concavity of the phonon marginal
   (Brascamp-Lieb), and cut Schrieffer-Wolff without a global projection are each obstructed
   by an explicit witness at the constants the released route would need. What survives is a
   volume-uniform single-site bound.
2. **The cutoff-free directed kernel.** The directed pair-transfer kernel obeys an exact
   bound carrying the same `exp(-(U/Omega) coth(beta Omega/4))` exponent, but the influence
   weight of an electron history does not factorize over disjoint time segments: an explicit
   legal history with four bond charges has conditional log weight exceeding the free
   directed maximum by at least `3/4` for all `U/Omega >= 20` at `beta Omega = 1`, and the
   specified closed four-hop pair-return loop costs action at most `3` independently of `U/Omega`. A
   facing-plateau lemma survives with the weaker constant `3/22` and does not add along a
   spatial skeleton.
3. **A sixth route in the distortion coordinate.** Distortion coordinates remove the cold
   projection at the level of the two-site problem and give a non-asymptotic splitting
   bound, an excursion bound at every temperature and a volume-uniform many-body barrier
   bound with the replacement sign condition below. The ground-doublet constant is
   conservatively rounded down to `c_0 >= 0.655326`. The route stops at locality:
   the valley-projector witness leaks at order `t^2/U` rather than exponentially.
4. **The hot sector in the full Gibbs state.** In the bare Lang-Firsov frame the population
   of the hot region `N_z > M` is at least `c_2 (t/U)^2` with `c_2 = 1/4096`, on the dimer
   and, with volume-uniform constants, on nearest-neighbour tori (`d >= 1`, `L >= 3`,
   degree `q = 2d`) and finite vertex-transitive simple graphs of degree `q >= 1`,
   at particle-hole symmetry in the stated fixed `beta Omega` window and explicit
   small-`Omega/U` and `t < c_1 Omega^3/U^2` windows. A separate dimer Duhamel bound
   has its own constants. The normalized first-order virtual channel tends to `1/4`
   in both frames; this does not give a Gibbs lower bound after the first rotation.
5. **Charge order, from the other side.** The strong-coupling pseudospin theory of the same
   model is a known easy-axis model; this note adds the first full-Fock transform, an
   explicit local frequency window and a fixed-history trace bound. Positive-temperature
   charge order remains open at a decorated-contour lemma that the nearest rigorous theorem
   cannot supply.

The paper isolates a normalized charged-skeleton influence bound as an open target.
It proves neither that this bound implies the full-Gibbs ceiling nor that the ceiling requires it.

## What the paper does not claim

No pairing ceiling is proved or disproved, and no bound is proved or disproved on any
critical temperature. No material is claimed, no superconductivity is claimed, and no phase
transition is proved or excluded. The five obstructions are obstructions for the specified
estimates at the specified constants, not impossibility statements for the underlying
questions. The finite arithmetic witnesses are checked by the replay scripts; they verify
finite arithmetic, not analysis, and they are not certificates for any thermodynamic
statement.

## Errata in the local manuscript

- The graph extension excludes isolated vertices (`q >= 1`); the single-site entropy bound takes an integer phonon cutoff `M >= 0`.
- The ground-doublet bound uses `0.655326`, not the upward-rounded `0.655327`.
- The excursion commutator uses a fixed `C^2` profile with wall width `sqrt(U Omega)`, not an arbitrary cutoff.
- At nonzero chemical potential, the barrier comparison applies for replacements `|v'_x| = U` with `mu v'_x <= 0` on the modified sites. At `mu = 0` either sign is allowed. The revised proof uses pinching and bounds the trace norm of the omitted edges.

See the [exact old and new text](CHANGES-READABLE.md#statement-corrections). The replay files are unchanged and do not certify the analytic corrections.

## Contents

| Path | What it is |
| :-- | :-- |
| `paper/main.pdf` | Local readability revision, built from a clean Git archive, 32 pages. |
| `paper/main.tex` | The LaTeX source that produces that PDF. |
| `paper/refs.bib` | The bibliography. |
| `paper/figures/argument-map.pdf` and `.png` | Vector schematic and PNG export of the overview status map. |
| `paper/figures/directed-kernel-bound.pdf` and `.png` | Vector plot and PNG export of the free directed-kernel bound at `U/Omega = 20`. |
| `paper/figures/generate_figures.py` | Reproducible source for both vector figures and PNG exports. |
| `replay/README.md` | What each replay script checks, how to run it and its byte custody. |
| `replay/replay-kernel.py` | Kernel route: oscillator traces, directed kernel bound, the four-charge counterexample history, the four-hop loop, the facing-plateau constant `3/22`. |
| `replay/replay-vtail.py` | Hot sector: channel limits, exact CAR blocks, the Duhamel route, eight converged dimer diagonalizations. |
| `replay/replay-cdw.py` | Charge order: pseudospin coefficients, enclosures, window constants, trace witnesses, twelve mutants under `--all-mutants`. |
| `replay/independent-cdw.py` | The same enclosures in an independent representation. |
| `replay/replay-fullgibbs.py` | The five obstructed route families, with nine guarded mutants. |
| `replay/replay-valley.py` | The distortion-valley route, with six mutants under `--mutants`. |
| `replay/SHA256SUMS` | Pins for the seven other files of the replay directory. |
| `MANIFEST.sha256` | Pins for every other tracked file of this repository. |
| `CLAIMS.md` | The claim list, with each statement's status and the evidence that supports it. |
| `CHANGES-READABLE.md` | Reorganization, figure sources, exact statement changes and verification record. |
| `BUILD.md` | How the PDF is built, with the compiler version, the pinned inputs and the observed log counts. |
| `CITATION.cff` | Citation metadata for the preprint and the supplement. |
| `LICENSE` | Apache-2.0 for the code, CC-BY-4.0 for the manuscript, as stated in its first lines. |

## Reproduce

### The replay

Python 3.12 or later. `replay-cdw.py` and `independent-cdw.py` need only the standard
library; the other four scripts also need NumPy, SciPy, mpmath and sympy:

```sh
python -m pip install numpy scipy mpmath sympy
```

From the `replay/` directory of an unpacked release:

```sh
cd replay
python -B replay-kernel.py
python -B replay-kernel.py --mutants
python -B replay-vtail.py
python -B replay-vtail.py --mutants
python -B replay-cdw.py
python -B replay-cdw.py --all-mutants
python -B independent-cdw.py
python -B replay-fullgibbs.py
python -B replay-valley.py
python -B replay-valley.py --mutants
```

Each command exits `0` and prints nothing on standard error. The closing lines are
`REPLAY exit=0`, `MUTANTS all 10 refused with exit 1; driver exit=0`,
`PASS: endpoint arithmetic, exact CAR blocks, independent channels, 8 converged dimer ED
points.`, `PASS: 8/8 mutants rejected by their designated guards; each exit 1.`,
`CERTIFICATE OK: exact algebra/intervals only; full-Gibbs CDW LRO OPEN`,
`ALL 12 MUTANTS REJECTED; aggregate exit=0`,
`INDEPENDENT CERTIFICATE OK; analytic proof drafts unreviewed; full-model LRO OPEN`,
`ALL CHECKS PASSED in ... s.`, `ALL REPLAY CHECKS PASSED in ...s` and `ALL 6/6 MUTANTS
CAUGHT in ...s`. Timings vary by more than an order of magnitude with machine and load; the
reason strings do not. [`replay/README.md`](replay/README.md) maps every script to the paper
section it checks and lists the observed final lines.

### The paper

```sh
cd paper
SOURCE_DATE_EPOCH=1795132800 tectonic -X compile --keep-logs main.tex
```

Tectonic 0.17.0 and the fixed epoch reproduced the local PDF byte for byte from independent
clean commit archives. The builds had no box warnings or undefined references or citations.
[`BUILD.md`](BUILD.md) records the clean-archive recipe, digests and the separate v1.0.0 record.

### Continuous integration

[`.github/workflows/ci.yml`](.github/workflows/ci.yml) pins the Tectonic release it
installs, rebuilds the manuscript, checks the rebuilt text against the tracked PDF,
verifies both manifests, archives the commit, unpacks it and runs all
six scripts plus the mutant suites on the unpacked copy, with NumPy, SciPy, mpmath and
sympy installed by `pip`.

## Byte custody

`MANIFEST.sha256` pins every other tracked file in this checkout, including `replay/SHA256SUMS`.
`replay/SHA256SUMS` separately pins the unchanged files of the replay directory:

```sh
sha256sum -c MANIFEST.sha256
(cd replay && sha256sum -c SHA256SUMS)
```

The deposited supplement archive is `git archive` of the `v1.0.0` tag, so its members are
the files listed by `git ls-files` at that commit, unchanged.

## Licences

The manuscript (`paper/main.tex`, `paper/refs.bib`, `paper/main.pdf`) is licensed under
Creative Commons Attribution 4.0 International (CC-BY-4.0). The replay scripts and all
remaining files are licensed under the Apache License 2.0. The first lines of
[`LICENSE`](LICENSE) state that split; the full Apache-2.0 text follows.

## Review and AI assistance

AI tools were used for drafting, calculation and checking under D. Rens' direction and
review, and separate AI systems carried out independent reviews of the argument and of the
replay scripts, whose comments led to several corrections. This preprint has not been peer
reviewed.
