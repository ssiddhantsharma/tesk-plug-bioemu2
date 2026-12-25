# TESK plug, a BioEmu2 cross-check

Independent test of the C-terminal pseudosubstrate plug proposed for human TESK1/TESK2, using
BioEmu2 equilibrium ensembles instead of molecular dynamics.

The claim comes from [koppikarp/tesk-autoinhibition-plug](https://github.com/koppikarp/tesk-autoinhibition-plug):
a conserved 19-residue motif (TESK2 399-417, TESK1 378-396) folds back into the kinase's own
substrate cleft, and mutating its anchors releases it. Its evidence is a 4.5 µs AMBER campaign
(18 × 250 ns, six variants). This asks the same question for about $10 of L40S time.

![plug closed fraction per variant](figures/tesk_plug_bioemu2_validation.png)

> **Superseded numbers.** An earlier version of this table was run at BioEmu2's default
> precision, which is **not** float32. On an sm_89 card that cost TESK2 WT 13.5 points and
> **inverted the A404V/WT ordering**, which was the headline result. See
> [Precision](#precision-read-this-before-reusing-anything-here). Everything below is float32.

## Results

`closed` = fraction of samples with plug RMSD < 4 Å to the AlphaFold docked pose, after
superposing the kinase core. n = 200 samples per variant, seed 20261210,
`precision="32-true", matmul_precision="highest"`. Samples are independent draws from BioEmu2's
learned distribution, so the CI is sampling error on *that* distribution and does not bound its
distance from true equilibrium.

| variant | closed % | 95% CI | preprint MD % (replicate range) |
|---|---|---|---|
| TESK2 WT | 97.0 | 94.5 to 99.0 | 92.9 (83.1 to 98.4) |
| TESK2 A404V (benign gnomAD control, AC=10) | 86.0 | 81.0 to 90.5 | 99.6 (99.2 to 100.0) |
| TESK2 R405A | 76.0 | 70.0 to 82.0 | *not simulated* |
| TESK2 N400A | 70.5 | 64.0 to 77.0 | *not simulated* |
| TESK2 F402A | 7.5 | 4.0 to 11.5 | 68.8 (9.5 to 99.8) |
| TESK2 N400A/F402A/R405A | 0.0 | 0.0 to 0.0 | 11.5 (1.9 to 18.8) |
| TESK1 WT | 0.0 | 0.0 to 0.0 | 0.8 (0.0 to 1.7) |
| TESK1 R384W | 0.0 | 0.0 to 0.0 | 17.3 (10.8 to 25.8) |

## Findings

**F402 carries the plug almost alone.** Neither single-anchor mutant was simulated in the
preprint, so this is the one prediction here rather than a check. N400A (70.5%) and R405A (76.0%)
sit 21 to 27 points below WT with overlapping intervals; F402A collapses to 7.5%, nearly as
released as the triple mutant, with its core still folded to 1.41 Å.

**The ordering does not reproduce.** On the four TESK2 variants the preprint simulated, it gives
A404V > WT > F402A > triple-Ala; BioEmu2 gives **WT > A404V > F402A > triple-Ala**. The two agree
on the collapse of F402A and the triple mutant and disagree at the top: WT 97.0 [94.5, 99.0]
against A404V 86.0 [81.0, 90.5], disjoint intervals. Spearman against the MD is +0.80, not +1.00.
So BioEmu2 says the benign gnomAD control *destabilises* the closed state relative to WT, where
the MD says it stabilises it. Not an alignment artifact: A404V's MSA is 9,521 rows against WT's
9,546.

**Release is specific, not unfolding.** Every core folds to within 1.76 Å of its AlphaFold model,
1.44 Å across the TESK2 series. The plug comes off; the kinase does not.

**On F402A the two methods disagree, and the MD cannot adjudicate.** The preprint reads its F402A
replicates `[99.8, 9.5, 97.1]` as cooperative bistability. BioEmu2 puts F402A at 7.5%, below the
lowest of the three. Over 3 × 250 ns bistability and non-convergence are the same observation, so
the 68.8% mean has no precision to compare against.

**TESK1's isolated plug does not stay docked, which is the preprint's own result.** BioEmu2 gives
TESK1 WT 0.0%, its MD 0.8%, and the preprint attributes this to TESK1 relying on the downstream
14-3-3β clamp. It also states R384W alone does not release isolated TESK1 (p = 0.111), so 17.3%
beside 0.0% is no disagreement. The open point is editorial: the title says the plug autoinhibits
TESK1 *and* TESK2, while the body shows the isolated TESK1 plug unlatched.

## Precision: read this before reusing anything here

`bioemu2.load_model()` defaults to `precision="bf16-mixed"` and `matmul_precision="high"`. It is
not a float32 reference, and nothing at the call site says so. Measured on TESK2 WT, same pinned
image, batch, seed and alignment, precision the only difference:

| precision | card | closed % | 95% CI | mean plug RMSD |
|---|---|---|---|---|
| `load_model()` defaults (bf16-mixed + TF32) | L40S, sm_89 | 84.0 | 79.0 to 89.0 | 3.22 Å |
| `32-true` / `highest` | L40S, sm_89 | **97.0** | 94.5 to 99.0 | **2.33 Å** |
| `32-true` / `highest` | A100, sm_80 | 97.0 | 94.5 to 99.0 | 2.33 Å |
| `load_model()` defaults | A100, sm_80 | 95.5 | 92.5 to 98.0 | 2.50 Å |

A100 rows are sokrypton's, run on this construct and metric. **Float32 agrees across cards to
three figures; bf16 does not** — 84.0% on sm_89 against 95.5% on sm_80. The damage is not a
uniform bias: it is concentrated in the open tail (samples above 4 Å go 32 → 6; median moves only
0.455 Å), it moves different variants in *opposite* directions (WT +13.5, A404V −7.0), and it
inverted the rank order above. Paired n = 200, median |Δ plug RMSD| 0.390 Å, 26/200 cross the cut
— a larger perturbation than FP8 or int8 weights in the port benchmarks below.

Always pass `precision="32-true", matmul_precision="highest"` for anything where the number, or
an ordering, is the output. Float32 costs 1.56× the runtime here.

## Caveats

- **Not fully independent.** BioEmu2 is MSA-conditioned and the reference pose is an AlphaFold
  model, so agreement that the plug is docked may partly reflect shared bias. The load-bearing
  result is the mutational differential, which AlphaFold was never asked about.
- **The 0.0% cells are floor-saturated**, so the bottom three cannot be ranked against each other.
- **Each variant fetches its own alignment**, 9,094 to 11,510 rows. Depth is not held constant
  across the table, though it is close for the WT/A404V pair the main disagreement rests on.
- **MSA-locked.** A single-sequence arm was run and discarded: core RMSD 18.2 Å, i.e. it could not
  fold the kinase at all, and its clean-looking 0.0% rows were artifact. Hence
  `core_rmsd_to_afdb_mean` per cell, as a validity guard.
- Both sides compute the same quantity but differ in system (tethered chain vs free peptide),
  sampling, reference and core-fit selection, so they compare as a rank order, not value for
  value.
- Single seed, one construct, one model.

## Running it faster

[colabfold-cuda](https://github.com/sokrypton/colabfold-cuda) ships `cf-bioemu2`, a C++/CUDA
rewrite of the same model. Rerun on the same L40S, same cached 9,546-row alignment, 200 samples at
200 EDM steps, batch 16, timing sampling only. The three `cf` arms share one int8 weight blob and
the same per-chunk seeds, so they pair sample by sample.

![cf-bioemu2 precision paths vs the reference](figures/tesk_cfcuda_speedup.png)

| arm | arithmetic | TESK2 WT | speedup | closed % | 95% CI | vs `--exact`, paired |
|---|---|---|---|---|---|---|
| vendor, `load_model()` defaults | bf16-mixed + TF32 | 1,100 s | — | 83.5 | 78.5 to 88.5 | not paired |
| vendor, `32-true` | float32 | ~1,730 s | 1.00x | 97.0 | 94.5 to 99.0 | not paired |
| `cf --exact` | float32 | 1,041 s | 1.66x | 97.0 | 94.5 to 99.0 | reference arm |
| `cf --no-fp8` | f16/bf16 | 253 s | 6.8x | 97.0 | 94.5 to 99.0 | median 0.008 Å, **0/200** moved |
| `cf` default | f16/bf16 + FP8 | 248 s | 7.0x | 60.0 | 53.0 to 66.5 | median 1.48 Å, **76/200** moved |

**The port is faithful.** `cf --exact` and the vendor at float32 both give 97.0%. An earlier
version of this table reported a 13.5-point gap and attributed it to the port; that was wrong,
and the cause was the mislabelled vendor baseline above. Speedups are now quoted against the
float32 vendor arm, which makes the rewrite itself 1.66x rather than the 1.06x reported before.
The float32 vendor timing is from a separate run rather than the paired benchmark, so treat it as
approximate.

**Use `--no-fp8`.** It is 6.8x and reproduces float32 exactly: zero of 200 samples cross the 4 Å
cut, median paired difference 0.008 Å. FP8 on top buys 2.2% more speed and moves 76 of 200 across
that cut. Core RMSD is 1.31 to 1.80 Å in every cf cell, so none of it is a folding failure.
`--no-fp8` and `--exact` were run on TESK2 WT only, one timed run per arm, so the 2.2% FP8 gain is
within that noise.

Reported upstream as [sokrypton/colabfold-cuda#19](https://github.com/sokrypton/colabfold-cuda/issues/19),
where the FP8 default was changed and a `--weights-dir=` deletion bug was fixed as a result.

## Reproducing

Needs a [Modal](https://modal.com) account and an NVIDIA GPU. No local install.

```bash
PRECISION=32-true MATMUL_PRECISION=highest \
  modal run modal_tesk_bioemu2.py --stage all --run-name my-run   # 8 variants, n=200
uvx --python 3.12 --with matplotlib,numpy python plot_tesk_validation.py

modal run modal_cfcuda_bench.py::main --arm cf     # cf-bioemu2 default, 8 variants
modal run modal_cfcuda_bench.py::main --arm ref    # vendor PyTorch, 2 variants
uvx --python 3.12 --with matplotlib,numpy python plot_cfcuda_speedup.py
```

Long runs are better spawned against a deployed app than driven by a local client, since
`modal run --detach` keeps only the last triggered function alive and a dropped client otherwise
kills mid-flight sampling with nothing written:

```bash
modal deploy modal_tesk_bioemu2.py
python -c "import modal; f=modal.Function.from_name('tesk-bioemu2-validation','sample_variant'); \
  print(f.spawn('T2_WT','deep',200,16,200,'my-run','32-true','highest').object_id)"
```

`python constructs.py` asserts both plug motifs and every mutation site against the transcribed
UniProt records. No GPU, no network.

| file | what |
|---|---|
| `constructs.py` | constructs from UniProt Q15569 / Q96S53, variants, `verify()` |
| `modal_tesk_bioemu2.py` | Modal app: sampling plus closed-fraction and anchor-contact analysis |
| `plot_tesk_validation.py` | the first figure |
| `tesk-f32_results.json` | **the float32 table**, including all 200 per-sample plug RMSDs |
| `tesk-bf16_results.json` | the bf16 control arm, same batch and seed, backing the precision table |
| `tesk-pilot_results.json` | the superseded Dec-10 bf16 run, kept for provenance |
| `modal_cfcuda_bench.py` | cf-bioemu2 vs vendor, same GPU and alignment, sampling-only timing |
| `plot_cfcuda_speedup.py` | the acceleration figure |
| `cfcuda_bench_{cf,ref,exact,nofp8}.json` | timings and scores per arm. These predate the `precision` field, so they do not carry one; the vendor arm in them is `bf16-mixed` + TF32, as the table above records. Reruns write the field. |

## Gotchas

- **`load_model()` is not float32.** See [Precision](#precision-read-this-before-reusing-anything-here).
  Pass precision explicitly and record it in your output; this repo writes `precision` and
  `batch_size` into every manifest for that reason.
- **An env var set on a `modal run` line does not reach the container.** `os.environ.get()` inside
  a Modal function reads the container's environment, so a precision flag passed that way silently
  does nothing. Pass it as a function argument.
- `plug_rmsd_all` in the results JSON is rounded to 2 dp, but `closed_pct` was computed from full
  precision with a strict `<`, so recomputing from the stored array can differ by one sample where
  a value rounds to `4.00`. The tables above are the full-precision values.
- AlphaFold DB serves only the current model version, so a hard-coded `_v4` URL 404s. Resolve
  `pdbUrl` from `https://alphafold.ebi.ac.uk/api/prediction/<accession>`.
- AFDB's Q96S53 entry is 571 aa against UniProt's 573. Identical through 571, so numbering is
  unaffected here, but check before trusting any residue index.
- In BioEmu2, `num_steps` belongs to `sampler_from_preset(...)`, not `EmuSession.sample()`.
- `MAX_SEQS = 4092` in cf-bioemu2 is BioEmu2's own MSA row cap, not something the port imposes, so
  a 9,546-row alignment is truncated identically in both arms.
- cf-bioemu2 draws its own noise and does not consume the reference implementation's seed, so a cf
  arm and a vendor arm at the same seed are different trajectories and compare only as
  distributions. Two cf arms at the same seeds *are* the same trajectories, which is what makes
  the paired column valid.
- `cf-bioemu2 --exact` is float32 *arithmetic*, not float32 weights. The CLI downloads one int8
  blob; `--weights=<dir>` takes a float32 blob you supply. Do not read `--exact` as unquantised.
- FP8 is on by default on compute capability 8.9 and up. As of
  [0fa78b37](https://github.com/sokrypton/colabfold-cuda/commit/0fa78b37) it is off by default;
  `--fp8` opts back in.

## Credit

The hypothesis, the MD campaign and all comparison numbers are
[Pratik Koppikar's](https://github.com/koppikarp/tesk-autoinhibition-plug). This is an independent
cross-check and is not endorsed by that author. Per-replicate MD values were read from that repo's
`results/06_biowulf_md_analysis.json`. That preprint is distributed as a PDF in its own repository
and is not on a preprint server, so there is no DOI to cite for it; cite the repository.

[BioEmu2](https://github.com/microsoft/bioemu2) is by Microsoft Research AI for Science.
[cf-bioemu2](https://github.com/sokrypton/colabfold-cuda) is Sergey Ovchinnikov's CUDA port; the
precision diagnosis above is his.
