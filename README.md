# TESK plug, a BioEmu2 cross-check

Independent test of the C-terminal pseudosubstrate plug proposed for human TESK1/TESK2, using
BioEmu2 equilibrium ensembles instead of molecular dynamics.

The claim comes from [koppikarp/tesk-autoinhibition-plug](https://github.com/koppikarp/tesk-autoinhibition-plug):
a conserved 19-residue motif folds back into the kinase's own substrate cleft, and mutating its
anchors releases it. Its structural evidence is a 4.5 µs AMBER campaign (18 × 250 ns). This asks
the same question for 3.8 L40S GPU-hours ($10.02 on Modal).

![plug closed fraction per variant](figures/tesk_plug_bioemu2_validation.png)

## Results

`closed` = fraction of samples with plug RMSD < 4 Å to the AlphaFold docked pose, after
superposing the kinase core. n = 200 samples per variant, seed 20261210. Each sample is an
independent draw from BioEmu2's learned distribution, so unlike MD frames they carry no
autocorrelation, but the CI is sampling error on *that* distribution and does not bound how far
the model sits from true equilibrium.

| variant | closed % | 95% CI | preprint MD % (replicate range) |
|---|---|---|---|
| TESK2 A404V (benign gnomAD control) | 93.5 | 90.0 to 96.5 | 99.6 (99.2 to 100.0) |
| TESK2 WT | 83.5 | 78.5 to 88.5 | 92.9 (83.1 to 98.4) |
| TESK2 R405A | 71.5 | 65.0 to 77.5 | *not simulated* |
| TESK2 N400A | 66.5 | 60.0 to 73.0 | *not simulated* |
| TESK2 F402A | 4.5 | 2.0 to 7.5 | 68.8 (9.5 to 99.8) |
| TESK2 N400A/F402A/R405A | 0.0 | 0.0 to 0.0 | 11.5 (1.9 to 18.8) |
| TESK1 WT | 0.0 | 0.0 to 0.0 | 0.8 (0.0 to 1.7) |
| TESK1 R384W | 0.0 | 0.0 to 0.0 | 17.3 (10.8 to 25.8) |

## Findings

**The ordering reproduces.** On the four TESK2 variants the preprint simulated, both methods give
A404V > WT > F402A > triple-Ala, including the non-obvious detail that the benign gnomAD control
ranks above wild type. With four items an exact match is p ≈ 0.04 under a permutation null:
supportive, not conclusive.

**Release is specific, not unfolding.** Every core folds to within 1.79 Å of its AlphaFold model,
and to within 1.47 Å across the TESK2 series. The plug comes off; the kinase does not.

**F402 carries the plug almost alone.** Neither single-anchor mutant was simulated in the
preprint. N400A (66.5%) and R405A (71.5%) are mild, about 12 to 17 points below WT with
overlapping intervals. F402A collapses to 4.5%, nearly as released as the triple mutant.

**The preprint's intermediate MD values are not converged.** Its F402A replicates are
`[99.8, 9.5, 97.1]`: two runs where the plug never left, one where it fell off. A mean of 68.8%
over that spread is not a measurement, so it is not something a disagreement can be measured
against. Same for its other non-saturated cases.

**The TESK1 half of the claim does not hold up in either method.** BioEmu2 gives TESK1 WT 0.0%,
the preprint's own MD gives 0.8%, while its title asserts the plug autoinhibits TESK1 *and*
TESK2.

## Caveats

- **Not fully independent.** BioEmu2 is MSA-conditioned and the reference pose is an AlphaFold
  model, so agreement that the plug is docked may partly reflect shared bias. The load-bearing
  result is the mutational differential, which AlphaFold was never asked about.
- **The 0.0% cells are floor-saturated**, so the bottom three cannot be ranked against each other.
- **MSA-locked.** A single-sequence arm was run and discarded: core RMSD 18.2 Å, i.e. it could not
  fold the kinase at all, and its clean-looking 0.0% rows were artifact. This is why
  `core_rmsd_to_afdb_mean` is reported per cell. It is a validity guard, not decoration.
- Both sides compute the same quantity (core-aligned CA plug RMSD over residues 399 to 417, 4 Å
  cutoff) but differ in system (tethered chain vs free peptide), sampling, reference and core-fit
  selection, so they compare as a rank order rather than value for value.
- Single seed, one construct, one model.

## Reproducing

Needs a [Modal](https://modal.com) account and an NVIDIA GPU. No local install.

```bash
modal run modal_tesk_bioemu2.py --stage smoke                    # 1 variant, 8 samples
modal run modal_tesk_bioemu2.py --stage all --run-name my-run    # 8 variants, n=200
uvx --python 3.12 --with matplotlib,numpy python plot_tesk_validation.py
```

Sequence numbering is checkable offline, no GPU. This asserts both plug motifs and every mutation
site against the transcribed UniProt records:

```bash
python constructs.py
```

| file | what |
|---|---|
| `constructs.py` | constructs from UniProt Q15569 / Q96S53, variants, `verify()` |
| `modal_tesk_bioemu2.py` | Modal app: sampling plus closed-fraction and anchor-contact analysis |
| `plot_tesk_validation.py` | the figure |
| `tesk-pilot_results.json` | per-variant results including all 200 per-sample plug RMSDs |

## Gotchas worth knowing

- AlphaFold DB serves only the current model version, so a hard-coded `_v4` URL 404s. Resolve
  `pdbUrl` from `https://alphafold.ebi.ac.uk/api/prediction/<accession>`.
- AFDB's Q96S53 entry is 571 aa against UniProt's 573. Identical through 571, so numbering is
  unaffected here, but check before trusting any residue index.
- In BioEmu2, `num_steps` belongs to `sampler_from_preset(...)`, not `EmuSession.sample()`.

## Credit

The hypothesis, the MD campaign and all comparison numbers are
[Pratik Koppikar's](https://github.com/koppikarp/tesk-autoinhibition-plug). This is an independent
cross-check and is not endorsed by that author. Per-replicate MD values were read from that repo's
`results/06_biowulf_md_analysis.json`. [BioEmu2](https://github.com/microsoft/bioemu2) is by
Microsoft Research AI for Science.

MIT, Siddhant Sharma, 2026.
