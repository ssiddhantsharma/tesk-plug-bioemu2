# TESK plug, a BioEmu2 cross-check

Independent test of the C-terminal pseudosubstrate plug proposed for human TESK1/TESK2, using
BioEmu2 equilibrium ensembles instead of molecular dynamics.

The claim comes from [koppikarp/tesk-autoinhibition-plug](https://github.com/koppikarp/tesk-autoinhibition-plug):
a conserved 19-residue motif (TESK2 399-417, TESK1 378-396) folds back into the kinase's own
substrate cleft, and mutating its anchors releases it. Its evidence is a 4.5 µs AMBER campaign
(18 × 250 ns, six variants). This asks the same question for 3.8 L40S GPU-hours ($10.02 on Modal,
end to end including alignments).

![plug closed fraction per variant](figures/tesk_plug_bioemu2_validation.png)

## Results

`closed` = fraction of samples with plug RMSD < 4 Å to the AlphaFold docked pose, after
superposing the kinase core. n = 200 samples per variant, seed 20261210. Samples are independent
draws from BioEmu2's learned distribution, so unlike MD frames they carry no autocorrelation, but
the CI is sampling error on *that* distribution and does not bound its distance from true
equilibrium.

| variant | closed % | 95% CI | preprint MD % (replicate range) |
|---|---|---|---|
| TESK2 A404V (benign gnomAD control, AC=10) | 93.5 | 90.0 to 96.5 | 99.6 (99.2 to 100.0) |
| TESK2 WT | 83.5 | 78.5 to 88.5 | 92.9 (83.1 to 98.4) |
| TESK2 R405A | 71.5 | 65.0 to 77.5 | *not simulated* |
| TESK2 N400A | 66.5 | 60.0 to 73.0 | *not simulated* |
| TESK2 F402A | 4.5 | 2.0 to 7.5 | 68.8 (9.5 to 99.8) |
| TESK2 N400A/F402A/R405A | 0.0 | 0.0 to 0.0 | 11.5 (1.9 to 18.8) |
| TESK1 WT | 0.0 | 0.0 to 0.0 | 0.8 (0.0 to 1.7) |
| TESK1 R384W | 0.0 | 0.0 to 0.0 | 17.3 (10.8 to 25.8) |

## Findings

**The ordering reproduces.** On the four TESK2 variants the preprint simulated, both methods give
A404V > WT > F402A > triple-Ala. An exact match of four items is p ≈ 0.04 under a permutation
null: supportive, not conclusive. A404V over WT is the weak link, since the preprint's three
replicates separate cleanly but n=3 vs 3 cannot do better than p = 0.05.

**Release is specific, not unfolding.** Every core folds to within 1.79 Å of its AlphaFold model,
1.47 Å across the TESK2 series. The plug comes off; the kinase does not.

**F402 carries the plug almost alone.** Neither single-anchor mutant was simulated. N400A (66.5%)
and R405A (71.5%) sit 12 to 17 points below WT with overlapping intervals; F402A collapses to
4.5%, nearly as released as the triple mutant. This is the one prediction here rather than a
check.

**On F402A the two methods disagree, and the MD cannot adjudicate.** The preprint reads its F402A
replicates `[99.8, 9.5, 97.1]` as cooperative bistability. BioEmu2 puts F402A at 4.5%, at or below
the lowest of the three. Over 3 × 250 ns bistability and non-convergence are the same observation,
so the 68.8% mean has no precision to compare against. Sampling equilibrium directly weights F402A
toward released.

**TESK1's isolated plug does not stay docked, which is the preprint's own result.** BioEmu2 gives
TESK1 WT 0.0%, its MD 0.8%, and the preprint attributes this to TESK1 relying on the downstream
14-3-3β clamp rather than the plug alone. This reproduces that, it does not refute it. The
preprint also states R384W alone does not release isolated TESK1 (p = 0.111), so the 17.3% beside
0.0% is no disagreement either. The open point is editorial: the title says the plug autoinhibits
TESK1 *and* TESK2, while the body shows the isolated TESK1 plug unlatched.

## Caveats

- **Not fully independent.** BioEmu2 is MSA-conditioned and the reference pose is an AlphaFold
  model, so agreement that the plug is docked may partly reflect shared bias. The load-bearing
  result is the mutational differential, which AlphaFold was never asked about.
- **The 0.0% cells are floor-saturated**, so the bottom three cannot be ranked against each other.
- **MSA-locked.** A single-sequence arm was run and discarded: core RMSD 18.2 Å, i.e. it could not
  fold the kinase at all, and its clean-looking 0.0% rows were artifact. Hence
  `core_rmsd_to_afdb_mean` per cell: a validity guard, not decoration.
- Both sides compute the same quantity (core-aligned CA plug RMSD over the 19-residue plug, 4 Å
  cutoff) but differ in system (tethered chain vs free peptide), sampling, reference and core-fit
  selection, so they compare as a rank order, not value for value.
- Single seed, one construct, one model.

## Running it faster

[colabfold-cuda](https://github.com/sokrypton/colabfold-cuda) ships `cf-bioemu2`, a C++/CUDA
rewrite of the same model. Rerunning this on it, same L40S, same cached 9,560-row alignment, same
200 samples at 200 EDM steps and batch 16, alignment and model load excluded from the timer. All
three `cf` arms read the same int8 weights and the same per-chunk seeds, so they are paired and
can be compared sample by sample.

![cf-bioemu2 precision paths vs the reference](figures/tesk_cfcuda_speedup.png)

| arm | arithmetic | TESK2 WT | speedup | closed % | 95% CI | vs `--exact`, paired |
|---|---|---|---|---|---|---|
| vendor BioEmu2 | float32 | 1,100 s | 1.00x | 83.5 | 78.5 to 88.5 | not paired |
| `cf --exact` | float32 | 1,041 s | 1.06x | 97.0 | 94.5 to 99.0 | reference arm |
| `cf --no-fp8` | f16/bf16 | 253 s | **4.34x** | 97.0 | 94.5 to 99.0 | median 0.008 Å, **0/200** moved |
| `cf` default | f16/bf16 + FP8 | 248 s | 4.44x | 60.0 | 53.0 to 66.5 | median 1.48 Å, **76/200** moved |

**Use `--no-fp8`.** It is 4.34x against the reference and reproduces the float32 arm exactly: zero
of 200 samples cross the 4 Å cut, median paired difference 0.008 Å, mean plug RMSD 2.28 Å in both.
FP8 on top buys 2.2% more speed and moves 76 of the 200 samples across that cut, taking the mean
plug RMSD from 2.28 to 4.04 Å. On this workload FP8 is close to pure loss.

**The CUDA rewrite is not where the speed is either.** At float32 the port is 1.06x. The 4.3x comes
from f16/bf16 and the fused trunk kernels, and that part is numerically free here.

**Something separate, and smaller, remains unexplained.** Every `cf` arm sits at 97.0% against the
vendor's 83.5%, so a +13.5-point offset survives at float32 arithmetic. That is the port and the
int8 weights together. Separating them needs a float32 weight blob, which the CLI will not fetch,
so it is not resolved here.

**The rank order was never at risk.** With FP8 on, all six TESK2 variants still come out in the
same order as the vendor run, so the ordering result above holds under any of these arms.

Core RMSD to AlphaFold is 1.31 to 1.80 Å in every cf cell, the same range as vendor, so none of
this is a folding failure. The `--no-fp8` and `--exact` arms were run on TESK2 WT only. Timing is
sampling only and is not comparable to the $10.02 above, which is end to end across four
containers. One timed run per arm; the 2.2% FP8 speed gain is within that noise.

## Reproducing

Needs a [Modal](https://modal.com) account and an NVIDIA GPU. No local install.

```bash
modal run modal_tesk_bioemu2.py --stage smoke                    # 1 variant, 8 samples
modal run modal_tesk_bioemu2.py --stage all --run-name my-run    # 8 variants, n=200
uvx --python 3.12 --with matplotlib,numpy python plot_tesk_validation.py

modal run modal_cfcuda_bench.py::main --arm cf     # cf-bioemu2 int8, 8 variants
modal run modal_cfcuda_bench.py::main --arm ref    # vendor PyTorch, 2 variants
modal run modal_cfcuda_bench.py::main --arm exact
modal run modal_cfcuda_bench.py::main --arm nofp8
uvx --python 3.12 --with matplotlib,numpy python plot_cfcuda_speedup.py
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
| `plot_tesk_validation.py` | the first figure |
| `tesk-pilot_results.json` | per-variant results including all 200 per-sample plug RMSDs |
| `modal_cfcuda_bench.py` | cf-bioemu2 vs vendor, same GPU and alignment, sampling-only timing |
| `plot_cfcuda_speedup.py` | the acceleration figure |
| `cfcuda_bench_{cf,ref,exact,nofp8}.json` | timings and scores per arm |

## Gotchas worth knowing

- `plug_rmsd_all` in the results JSON is rounded to 2 dp, but `closed_pct` was computed from full
  precision with a strict `<`. Recomputing from the stored array gives 93.0 for A404V and 71.0 for
  R405A instead of 93.5 and 71.5: in each, one sample sits just under 4 Å and rounds to `4.00`.
  The table above is the full-precision value.
- AlphaFold DB serves only the current model version, so a hard-coded `_v4` URL 404s. Resolve
  `pdbUrl` from `https://alphafold.ebi.ac.uk/api/prediction/<accession>`.
- AFDB's Q96S53 entry is 571 aa against UniProt's 573. Identical through 571, so numbering is
  unaffected here, but check before trusting any residue index.
- In BioEmu2, `num_steps` belongs to `sampler_from_preset(...)`, not `EmuSession.sample()`.
- `MAX_SEQS = 4092` in cf-bioemu2 is BioEmu2's own MSA row cap, not something the port imposes,
  so a 9,560-row alignment is truncated identically in both arms.
- cf-bioemu2 draws its own noise and ignores the reference implementation's seed, so matched seeds
  do not give matched samples. Compare distributions, not trajectories.
- `cf-bioemu2 --exact` is float32 *arithmetic*, not float32 weights. The CLI downloads one int8
  blob and there is no flag to fetch anything else; `--weights=<dir>` wants a float32 blob you
  exported yourself. Do not read an `--exact` run as an unquantised reference.
- FP8 is on by default on compute capability 8.9 and up, so an L40S, L4, Ada or Hopper card takes
  a different numerical path from the A100 the port is benchmarked on. `--no-fp8` is the arm to
  use for anything where the number, not the ranking, is the output.

## Credit

The hypothesis, the MD campaign and all comparison numbers are
[Pratik Koppikar's](https://github.com/koppikarp/tesk-autoinhibition-plug). This is an independent
cross-check and is not endorsed by that author. Per-replicate MD values were read from that repo's
`results/06_biowulf_md_analysis.json`. That preprint is distributed as a PDF in its own repository
and is not on a preprint server, so there is no DOI to cite for it; cite the repository.

[BioEmu2](https://github.com/microsoft/bioemu2) is by Microsoft Research AI for Science.
[cf-bioemu2](https://github.com/sokrypton/colabfold-cuda) is Sergey Ovchinnikov's CUDA port.

## Citing this

`CITATION.cff` and `.zenodo.json` are in the repository. Archiving a release on Zenodo mints the
DOI; until that is done there is no DOI for this work either, and the repository URL is the
citation.

MIT, Siddhant Sharma, 2026.
