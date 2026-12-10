# TESK plug — a BioEmu2 cross-check

An independent test of the C-terminal pseudosubstrate plug proposed for human TESK1/TESK2,
using **BioEmu2 equilibrium ensembles** instead of molecular dynamics.

The claim being tested comes from [koppikarp/tesk-autoinhibition-plug](https://github.com/koppikarp/tesk-autoinhibition-plug)
(Pratik Koppikar, preprint, MIT): a conserved 19-residue motif folds back into the kinase's own
substrate cleft, and mutating its anchors releases it. That work's structural evidence rests on a
4.5 µs AMBER campaign (18 × 250 ns, NIH Biowulf). This repo asks the same question a different
way, for **3.8 L40S GPU-hours ($10.02 on Modal)**.

![plug closed fraction per variant](figures/tesk_plug_bioemu2_validation.png)

## Results

`closed` = fraction of samples with plug RMSD < 4 Å to the AlphaFold docked pose, after
superposing the kinase core. n = 200 i.i.d. equilibrium samples per variant, seed 20261210.

| variant | BioEmu2 closed % | 95% CI | preprint MD % (replicate range) |
|---|---|---|---|
| TESK2 A404V (benign gnomAD control) | 93.5 | 90.0–96.5 | 99.6 (99.2–100.0) |
| TESK2 WT | 83.5 | 78.5–88.5 | 92.9 (83.1–98.4) |
| TESK2 R405A | 71.5 | 65.0–77.5 | *not simulated* |
| TESK2 N400A | 66.5 | 60.0–73.0 | *not simulated* |
| TESK2 F402A | 4.5 | 2.0–7.5 | 68.8 (9.5–99.8) |
| TESK2 N400A/F402A/R405A | 0.0 | 0.0–0.0 | 11.5 (1.9–18.8) |
| TESK1 WT | 0.0 | 0.0–0.0 | 0.8 (0.0–1.7) |
| TESK1 R384W | 0.0 | 0.0–0.0 | 17.3 (10.8–25.8) |

## What I take from this

**The ordering reproduces.** On the four TESK2 variants the preprint simulated, both methods give
A404V > WT > F402A > triple-Ala. That includes the non-obvious detail that the benign gnomAD
control ranks *above* wild type. With four items an exact ordering match is p ≈ 0.04 under a
random-permutation null — supportive, not conclusive.

**The release is specific, not global unfolding.** Every mutant core still folds to 1.33–1.47 Å
of the AlphaFold model. The mutations unseat the plug without destabilising the kinase.

**F402 carries the plug almost by itself** — a new prediction. Neither single-anchor mutant was
simulated in the preprint. N400A (66.5%) and R405A (71.5%) are mild, sitting ~12–17 points below
WT with overlapping intervals. F402A collapses to 4.5%, nearly as released as the triple mutant.
If the plug is a drug target or an engineering handle, F402 is the residue that matters.

**The preprint's intermediate MD values are not converged.** Its F402A replicates are
`[99.8, 9.5, 97.1]` — two runs where the plug never left and one where it fell off. A mean of
68.8% over that spread is not a measurement, so it is not something a disagreement can be
measured against. The same holds for its other non-saturated cases. This is the practical
argument for sampling an equilibrium rather than watching a finite window.

**The TESK1 half of the claim does not hold up, in either method.** BioEmu2 gives TESK1 WT 0.0%;
the preprint's own MD gives 0.8%. Both say the TESK1 plug does not stay docked, while the
preprint's title asserts the plug autoinhibits TESK1 *and* TESK2.

## Caveats

- **Not fully independent.** BioEmu2 is MSA-conditioned and the reference pose is an AlphaFold
  model, so agreement that the plug is docked may partly reflect shared inductive bias. The
  load-bearing result is the *mutational differential*, which AlphaFold was never asked about.
- **The 0.0% cells are floor-saturated**, so the three bottom variants cannot be ranked against
  each other.
- **MSA-locked.** A depth-1 (single-sequence) arm was run and **discarded**: it produced a core
  RMSD of 18.2 Å, i.e. it could not fold the kinase at all. Its clean-looking 0.0% rows were
  artifact. This is why `core_rmsd_to_afdb_mean` is reported for every cell — it is a validity
  guard, not decoration.
- The two sides differ in system (tethered chain vs free peptide), sampling, reference structure
  and core-fit selection. They compute the *same quantity* (core-aligned CA plug RMSD over
  residues 399–417, 4 Å cutoff), but are comparable as a rank order rather than value-for-value.
- Single seed, one construct, one model.

## Reproduce

Needs a [Modal](https://modal.com) account and an NVIDIA GPU; no local install.

```bash
modal run modal_tesk_bioemu2.py --stage smoke                      # 1 variant, 8 samples
modal run modal_tesk_bioemu2.py --stage all --run-name my-run      # all 8 variants, n=200
uvx --python 3.12 --with matplotlib,numpy python plot_tesk_validation.py
```

Sequence numbering can be checked offline, without a GPU — this asserts both plug motifs and
every mutation site against the transcribed UniProt records:

```bash
python constructs.py
```

## Files

| file | what |
|---|---|
| `constructs.py` | TESK1/TESK2 constructs from UniProt Q15569 / Q96S53, variants, and `verify()` |
| `modal_tesk_bioemu2.py` | Modal app: equilibrium sampling + closed-fraction / anchor-contact analysis |
| `plot_tesk_validation.py` | the figure |
| `tesk-pilot_results.json` | per-variant results, including all 200 per-sample plug RMSDs |

## Notes for anyone reusing this

Three things cost me time:

- AlphaFold DB serves **only the current model version**; a hard-coded `_v4` URL 404s. Resolve
  `pdbUrl` from `https://alphafold.ebi.ac.uk/api/prediction/<accession>`.
- AFDB's Q96S53 entry is 571 aa against UniProt's 573. They are identical through 571, so the
  numbering is unaffected here — but check before trusting any residue index.
- In BioEmu2, `num_steps` is an argument to `sampler_from_preset(...)`, not to
  `EmuSession.sample()`.

## Credit and license

The biological hypothesis, the MD campaign and all the comparison numbers are
[Pratik Koppikar's](https://github.com/koppikarp/tesk-autoinhibition-plug). This repo is only an
independent cross-check and is not endorsed by that author. Per-replicate MD values were read
from that repo's `results/06_biowulf_md_analysis.json`.

[BioEmu2](https://github.com/microsoft/bioemu2) is by Microsoft Research AI for Science.

MIT — Siddhant Sharma, 2026.
