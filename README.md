# Obstructions to lifting cold-phonon pairing bounds to the full Gibbs state in the Holstein model

For the spinful Holstein model with strong on-site attraction relative to the phonon frequency, a released polaronic pairing-temperature bound applies only to even occupations with at most `M` phonons per site after the first Schrieffer-Wolff rotation. This note leaves open whether the bound holds for the full Gibbs state and does not establish a phase transition or material claim. It identifies obstacles to five specified proof routes, a dimer distortion bound that does not solve the lattice locality step, and a full-Gibbs hot-sector lower bound. The related positive-temperature charge-order question also remains open.

![Status map of the argument and open questions](paper/figures/argument-map.png)

| Finding | Scope | Status |
| :-- | :-- | :-- |
| Cold-projected pairing ceiling | Even occupations and at most `M` phonons per site after the first rotation | input |
| Five route estimates | Exact identities, analytic scaling and finite-cutoff witnesses; hot-bond norm comparison is separate | exact, analytic, numerical or heuristic as stated |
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
| Manuscript | [Local readable PDF](paper/main.pdf), 35 pages, 390,532 bytes; the deposited PDF has 28 pages |
| Local PDF SHA-256 | `c51b2ea8173d64ebe013dec5246ec367abd7648510eec487030cafa3c621ecac` |

This checkout preserves the public release's replay supplement and includes an untagged readability revision. The two DOIs still identify version 1.0.0. The local PDF is neither a new deposit nor an independently reviewed revision. The [change record](CHANGES-READABLE.md) records the statement audit and exact corrections. [`MANIFEST.sha256`](MANIFEST.sha256) pins the current checkout; [`replay/SHA256SUMS`](replay/SHA256SUMS) is unchanged from the release.

## What the paper does

For the spinful Holstein model at large `U/Omega`, a released argument bounds the polaronic
pair-clustering energy threshold `k_B T_pair^cold` by `2^26 (t^2/U) exp(-7U/(8 Omega))`, but only on the cold
manifold after the first Schrieffer-Wolff rotation. It keeps even site occupations
and at most `M = floor(U/(64 Omega))` phonons per site. The proposed lift concerns the
full-Gibbs threshold at each fixed frequency, with clustering constants uniform in
volume and chemical potential. It remains open. The note identifies specific estimates
that fail and formulates an open normalized influence bound for interacting histories.

1. **Five obstructed route families.** Operator Schrieffer-Wolff with phonon-number
   Lyapunov bounds, Gaussian domination of the Lang-Firsov influence functional, reflection
   positivity in the phonon coordinate, log-concavity of the phonon marginal
   and cut Schrieffer-Wolff. The specified estimates are tested by analytic
   scaling arguments, exact identities and finite-cutoff matrix examples.
   The hot-bond norm comparison at `beta Omega = 1` is heuristic and its strict
   gain lies outside the cold theorem's window. A slower, volume-uniform single-site
   estimate survives.
2. **The cutoff-free directed kernel.** The integrated free pair-transfer kernel has an
   upper bound with exponent `-(U/Omega) coth(beta Omega/4)`. For a legal four-hop
   chronology, the conditional Gaussian factor `W_4/W_N` exceeds the free directed
   maximum by a log margin of at least `3/4` for `U/Omega >= 20` at `beta Omega = 1`.
   These are normalized free oscillator traces over both bond endpoints, not full signed
   history weights. The short return loop has combined phonon and atomic action at most
   `3`. The facing-plateau bound gives a single-site cost with constant `3/22`, not an
   additive cost along a skeleton.
3. **A sixth route in the distortion coordinate.** Distortion coordinates remove the cold
   projection at the level of the two-site problem and give a non-asymptotic splitting
   bound, an excursion bound at every temperature and a volume-uniform many-body barrier
   bound with the replacement sign condition below. The ground-doublet constant is
   conservatively rounded down to `c_0 >= 0.655326`. A three-site electronic witness at
   fixed distortion gives leakage close to `sqrt(2) t^2/(2U)` at `U=20, t=2`. It is not a
   lattice Gibbs estimate.
4. **The hot sector in the full Gibbs state.** In the bare Lang-Firsov frame the population
   of the hot region `N_z > M` is at least `c_2 (t/U)^2` with `c_2 = 1/4096`, on the dimer
   and, with volume-uniform constants, on nearest-neighbour tori (`d >= 1`, `L >= 3`,
   degree `q = 2d`) and finite vertex-transitive simple graphs of degree `q >= 1`,
   at particle-hole symmetry in the stated fixed `beta Omega` window and explicit
   small-`Omega/U` and `t < c_1 Omega^3/U^2` windows. A separate dimer Duhamel bound
   has its own constants. The specified first-order virtual channel coefficient tends to
   `1/4` in both frames; this does not give a Gibbs lower bound after the first rotation.
5. **Charge order, from the other side.** The strong-coupling pseudospin theory of the same
   model is a known easy-axis model; this note adds the first full-Fock transform, an
   explicit local frequency window and a fixed-history trace bound. Positive-temperature
   charge order remains open at a decorated-contour lemma that the nearest rigorous theorem
   cannot supply.

The paper isolates a normalized charged-skeleton influence bound as an open target.
It proves neither that this bound implies the full-Gibbs ceiling nor that the ceiling requires it.

## What the paper does not claim

The proposed exponentially small full-Gibbs pairing ceiling is neither proved nor disproved.
The released cold-projected ceiling is an input, not a critical-temperature bound. No
material or superconductivity claim is made, and no phase transition is proved or excluded.
The five obstructions are obstructions for the specified
estimates at the specified constants, not impossibility statements for the underlying
questions. The replays check exact identities, finite interval enclosures,
floating-point diagonalizations and sampled thresholds. None replaces the
analytic arguments or certifies a thermodynamic statement.

## Errata in the local manuscript

- The graph extension excludes isolated vertices (`q >= 1`); the single-site entropy bound takes an integer phonon cutoff `M >= 0`.
- The ground-gap exponent uses `0.655326`, not the upward-rounded `0.655327`. Appendix B derives the matrix gap upper bounds, but does not assert a sharp fixed-`x` rate. Sub-barrier doublet indices are integers.
- The excursion probability is for the canonical two-electron dimer. The wall-strip matrix element is the pair transfer between cutoff components of normalized sub-barrier singlets, not their ordinary overlap. The commutator uses a fixed `C^2` profile with wall width `sqrt(U Omega)`.
- At nonzero chemical potential, the barrier comparison applies for replacements `|v'_x| = U` with `mu v'_x <= 0` on the modified sites. At `mu = 0` either sign is allowed. The revised proof uses pinching and bounds the trace norm of the omitted edges.
- The strict charge-order window requires positive hopping and a bipartite lattice for the compressed remainder. The fixed-history trace uses separate rank-one cold labels; the unresolved cold projector contributes two, not one.
- At particle-hole symmetry, the one-site curvature at the origin equals `1/U - 1/(2 tau)`; `-0.475` is the value at `U=40, tau=1`. The quoted finite reflection eigenvalues, variance and dimer curvatures are rounded.
- The cold projection retains empty and doubly occupied electronic states with the allowed phonon numbers; it does not remove those occupations from the static one-site witness.
- The clustering definition takes infima in energy units (`k_B T = tau`). The proposed exponential bound is on the fixed-frequency full-Gibbs threshold, not the separate threshold uniform in frequency.
- The return-loop bound sums two single-site influence actions and the odd-site durations at both bond endpoints. The facing-plateau bound is for one site.
- The hot-sector proof uses `beta U > 64 + 16 ln(q+1)` for the thermal estimate; the stated windows do not require `X` to exceed that logarithmic threshold. The theorem statements are unchanged.

See the [exact old and new text](CHANGES-READABLE.md#statement-corrections). The replay files are unchanged and do not certify the analytic corrections.

## Contents

| Path | What it is |
| :-- | :-- |
| `paper/main.pdf` | Local readability revision, built from a clean Git archive, 35 pages. |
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

Use Python 3.12 or later. `independent-cdw.py` needs only the standard library;
`replay-cdw.py` imports SymPy. Install the dependencies for all six replays and
the `uv` executable invoked by `replay-kernel.py --mutants`:

```sh
python -m pip install numpy scipy mpmath sympy uv
```

From the `replay/` directory of an unpacked release:

```sh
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

The local PDF was built with Tectonic 0.17.0 and the fixed epoch from a clean source archive.
[`BUILD.md`](BUILD.md) records the byte-comparison recipe, digests and the separate v1.0.0 record.

### Continuous integration

[`.github/workflows/ci.yml`](.github/workflows/ci.yml) pins the Tectonic release it
installs, rebuilds the manuscript, checks the rebuilt text against the tracked PDF,
verifies both manifests, archives the commit, unpacks it and runs all
six scripts plus the mutant suites on the unpacked copy, with NumPy, SciPy, mpmath,
SymPy and uv installed by `pip`.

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
