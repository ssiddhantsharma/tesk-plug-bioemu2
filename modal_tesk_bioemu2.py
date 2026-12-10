"""BioEmu2 validation of the TESK1/TESK2 autoinhibitory-plug claim.

Tests whether the plug's closed/open population responds to the anchor mutations,
using equilibrium ensembles of the TETHERED single chain rather than the paper's
two-chain untethered MD.

Why this is a different experiment, not a reproduction:
  The published MD (koppikarp/tesk-autoinhibition-plug) deletes the 331-396 linker
  and simulates the plug as a FREE PEPTIDE (chain A = core, chain B = plug). Its
  headline "% bound < 4 A" is `plug_rmsd_to_start < 4 A` over a 250 ns window, so
  with no re-binding on that timescale it measures escape dwell-time at an
  undefined effective concentration, not an equilibrium population. Here the plug
  stays covalently tethered through its real linker and BioEmu2 draws i.i.d. from
  the equilibrium distribution, so the closed fraction is a genuine population with
  a binomial CI. Expect the ORDERING to be comparable; the absolute percentages
  are not the same quantity.

Usage:
  modal run modal_tesk_bioemu2.py --stage smoke                 # 1 variant, 8 samples
  modal run modal_tesk_bioemu2.py --stage pilot                 # WT + triple-Ala, both MSA arms
  modal run modal_tesk_bioemu2.py --stage full --msa-mode deep  # all 6 variants
"""

import os
from pathlib import Path

import modal

GPU = os.environ.get("GPU", "L40S")
TIMEOUT_MINUTES = int(os.environ.get("TIMEOUT_MINUTES", "120"))
VOLUME_NAME = os.environ.get("VOLUME_NAME", "tesk-bioemu2")

app = modal.App("tesk-bioemu2-validation")
volume = modal.Volume.from_name(VOLUME_NAME, create_if_missing=True)
VOL = Path("/vol")

image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "curl")
    .pip_install("bioemu2[cuda]", "mdtraj", "numpy", "scipy", "requests")
    .env({"BIOEMU2_MSA_CACHE": "/vol/msa_cache", "HF_HOME": "/vol/hf"})
    .add_local_python_source("constructs")
)

SEED = 20261210
BOUND_RMSD_CUTOFF = 4.0      # A, matches the published plug_bound_lt4A_pct cutoff
ANCHOR_CONTACT_CUTOFF = 5.0  # A, min heavy-atom distance counted as an anchor contact


# ----------------------------------------------------------------- sampling


@app.function(
    image=image, gpu=GPU, volumes={str(VOL): volume},
    timeout=TIMEOUT_MINUTES * 60, cpu=8, memory=32768,
)
def sample_variant(variant: str, msa_mode: str, num_samples: int,
                   batch_size: int, num_steps: int, run_name: str) -> dict:
    """Draw an equilibrium ensemble for one variant. Returns a manifest, not frames."""
    import json

    from bioemu2 import EmuSession, System, get_msa, load_model, save_frames
    from bioemu2.sampling import sampler_from_preset

    from constructs import VARIANTS

    con = VARIANTS[variant]
    seq = con.sequence()
    out = VOL / run_name / f"{variant}__{msa_mode}"
    if (out / "samples.xtc").exists():
        print(f"[{variant}/{msa_mode}] already sampled, skipping")
        return {"variant": variant, "msa_mode": msa_mode, "path": str(out), "skipped": True}
    out.mkdir(parents=True, exist_ok=True)

    system = System.from_description(proteins=[seq])

    if msa_mode == "query_only":
        # Depth-1 alignment: the mutation cannot be washed out by homologs that
        # all carry the wild-type residue. Off BioEmu2's benchmarked path.
        a3m = out / "query_only.a3m"
        a3m.write_text(f">{variant}\n{seq}\n")
        msa = get_msa(system, source=a3m)
    elif msa_mode == "deep":
        msa = get_msa(system)
    else:
        raise ValueError(f"unknown msa_mode {msa_mode!r}")

    depth = len(msa)
    print(f"[{variant}/{msa_mode}] len={len(seq)} msa_depth={depth}", flush=True)

    model = load_model()
    session = EmuSession(system, model=model, mode="equilibrium", msa=msa)
    # Plain "edm": the steering presets (edm_gd/edm_fk/edm_fkc) would bias the
    # very observable being measured.
    sampler = sampler_from_preset("edm", mode="equilibrium", num_steps=num_steps)
    samples = session.sample(num_samples=num_samples, batch_size=batch_size,
                             sampler=sampler, seed=SEED)
    save_frames(samples, out)

    manifest = {
        "variant": variant, "msa_mode": msa_mode, "msa_depth": depth,
        "sequence": seq, "num_samples": num_samples, "num_steps": num_steps, "seed": SEED,
        "mutations": {str(k): v for k, v in con.mutations.items()},
        "path": str(out), "skipped": False,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    volume.commit()
    return manifest


# ----------------------------------------------------------------- analysis


@app.function(image=image, volumes={str(VOL): volume}, timeout=1800, cpu=4, memory=16384)
def analyze(variant: str, msa_mode: str, run_name: str) -> dict:
    """Closed-fraction and anchor contacts for one sampled ensemble."""
    import json

    import mdtraj as md
    import numpy as np
    import requests

    from constructs import PUBLISHED_BOUND_PCT, VARIANTS

    con = VARIANTS[variant]
    out = VOL / run_name / f"{variant}__{msa_mode}"
    traj = md.load(str(out / "samples.xtc"), top=str(out / "topology.cif"))

    ref_path = VOL / "reference" / f"{con.uniprot}_afdb.pdb"
    ref_path.parent.mkdir(parents=True, exist_ok=True)
    if not ref_path.exists():
        # Resolve the current model version: AFDB serves only the latest, so a
        # hard-coded _v4/_v6 path 404s as soon as the entry is rebuilt.
        ua = {"User-Agent": "Mozilla/5.0"}
        meta = requests.get(con.afdb_api, headers=ua, timeout=120)
        meta.raise_for_status()
        entry = meta.json()[0]
        print(f"[{variant}] AFDB {entry['modelEntityId']} v{entry['latestVersion']} "
              f"meanPLDDT={entry['globalMetricValue']}", flush=True)
        r = requests.get(entry["pdbUrl"], headers=ua, timeout=120)
        r.raise_for_status()
        ref_path.write_bytes(r.content)
        volume.commit()
    ref_full = md.load(str(ref_path))

    # AFDB model is full-length UniProt numbering; the construct starts at first_resid.
    def ref_ca(resids):
        sel = [ref_full.topology.select(f"resSeq {r} and name CA") for r in resids]
        missing = [r for r, s in zip(resids, sel, strict=True) if len(s) == 0]
        if missing:
            raise RuntimeError(f"{variant}: AFDB reference missing CA for {missing[:5]}")
        return np.array([s[0] for s in sel])

    def smp_ca(idxs):
        sel = [traj.topology.select(f"resid {i} and name CA") for i in idxs]
        missing = [i for i, s in zip(idxs, sel, strict=True) if len(s) == 0]
        if missing:
            raise RuntimeError(f"{variant}: sample missing CA for resid {missing[:5]}")
        return np.array([s[0] for s in sel])

    core_resids = [r for r in range(con.kinase_domain[0], con.kinase_domain[1] + 1)
                   if not con.activation_loop[0] <= r <= con.activation_loop[1]]
    plug_resids = list(range(con.plug[0], con.plug[1] + 1))

    core_ref, core_smp = ref_ca(core_resids), smp_ca([con.idx(r) for r in core_resids])
    plug_ref, plug_smp = ref_ca(plug_resids), smp_ca([con.idx(r) for r in plug_resids])

    # Superpose every sample on the rigid core, then measure the plug in that frame.
    traj.superpose(ref_full, atom_indices=core_smp, ref_atom_indices=core_ref)
    d = traj.xyz[:, plug_smp, :] - ref_full.xyz[0, plug_ref, :]
    plug_rmsd = np.sqrt((d ** 2).sum(-1).mean(-1)) * 10.0  # nm -> A

    core_d = traj.xyz[:, core_smp, :] - ref_full.xyz[0, core_ref, :]
    core_rmsd = np.sqrt((core_d ** 2).sum(-1).mean(-1)) * 10.0

    closed = plug_rmsd < BOUND_RMSD_CUTOFF
    n = len(closed)
    rng = np.random.default_rng(0)
    boot = rng.binomial(n, closed.mean(), size=5000) / n
    lo, hi = np.percentile(boot, [2.5, 97.5]) * 100

    # Anchor contacts: min heavy-atom distance, valid even when mutated to Ala.
    anchors = {}
    for plug_r, core_r in con.anchors:
        a = traj.topology.select(f"resid {con.idx(plug_r)} and not element H")
        b = traj.topology.select(f"resid {con.idx(core_r)} and not element H")
        if len(a) == 0 or len(b) == 0:
            continue
        pairs = np.array([(i, j) for i in a for j in b])
        dist = md.compute_distances(traj, pairs) * 10.0
        mind = dist.min(axis=1)
        anchors[f"{plug_r}-{core_r}"] = {
            "min_dist_mean": round(float(mind.mean()), 2),
            "min_dist_sd": round(float(mind.std()), 2),
            "contact_frac_pct": round(100.0 * float((mind < ANCHOR_CONTACT_CUTOFF).mean()), 1),
        }

    res = {
        "variant": variant, "msa_mode": msa_mode, "n_samples": int(n),
        "core_rmsd_to_afdb_mean": round(float(core_rmsd.mean()), 2),
        "plug_rmsd_mean": round(float(plug_rmsd.mean()), 2),
        "plug_rmsd_sd": round(float(plug_rmsd.std()), 2),
        "closed_pct": round(100.0 * float(closed.mean()), 1),
        "closed_pct_ci95": [round(float(lo), 1), round(float(hi), 1)],
        "published_md_bound_pct": PUBLISHED_BOUND_PCT[variant],
        "anchors": anchors,
        "plug_rmsd_all": [round(float(x), 2) for x in plug_rmsd],
    }
    (out / "analysis.json").write_text(json.dumps(res, indent=2))
    volume.commit()
    print(f"[{variant}/{msa_mode}] closed {res['closed_pct']}% "
          f"CI{res['closed_pct_ci95']} | plug RMSD {res['plug_rmsd_mean']} A "
          f"| core RMSD {res['core_rmsd_to_afdb_mean']} A "
          f"| published MD {res['published_md_bound_pct']}%", flush=True)
    return res


# ----------------------------------------------------------------- entrypoint

STAGES = {
    "smoke": (["T2_WT"], ["deep"], 8),
    # Single anchors the preprint never ran: tests whether the response is graded.
    "singles": (["T2_N400A", "T2_R405A"], ["deep"], 200),
    "all": (["T2_A404V", "T2_WT", "T2_R405A", "T2_N400A", "T2_F402A", "T2_NFR_AAA",
             "T1_WT", "T1_R384W"], ["deep"], 200),
    "pilot": (["T2_WT", "T2_NFR_AAA"], ["deep", "query_only"], 200),
    # deep only: the pilot showed query_only cannot fold the kinase core at all
    # (core RMSD 18.2 A vs 1.4 A with an MSA), so that arm yields no valid plug
    # measurement. Mutation washout turned out not to be a problem in `deep`.
    "full":  (["T2_WT", "T2_A404V", "T2_F402A", "T2_NFR_AAA", "T1_WT", "T1_R384W"],
              ["deep"], 200),
}


@app.local_entrypoint()
def main(stage: str = "smoke", run_name: str = "", msa_mode: str = "deep",
         num_samples: int = 0, batch_size: int = 16, num_steps: int = 200):
    import json

    from constructs import verify

    verify()

    variants, arms, default_n = STAGES[stage]
    arms = arms or [msa_mode]
    n = num_samples or default_n
    run_name = run_name or f"tesk-{stage}"

    jobs = [(v, m, n, batch_size, num_steps, run_name) for v in variants for m in arms]
    print(f"run_name={run_name}  stage={stage}  GPU={GPU}  "
          f"{len(jobs)} jobs x {n} samples x {num_steps} steps")
    for v, m, *_ in jobs:
        print(f"  - {v} / {m}")

    list(sample_variant.starmap(jobs))

    results = list(analyze.starmap([(v, m, run_name) for v, m, *_ in jobs]))
    results.sort(key=lambda r: (r["msa_mode"], -r["closed_pct"]))

    print(f"\n{'variant':12s} {'msa':11s} {'n':>4s} {'closed%':>8s} {'CI95':>14s} "
          f"{'plugRMSD':>9s} {'publishedMD%':>13s}")
    for r in results:
        ci = f"[{r['closed_pct_ci95'][0]}, {r['closed_pct_ci95'][1]}]"
        pub = r["published_md_bound_pct"]
        pub_s = "n/a (new)" if pub is None else f"{pub:.1f}"
        print(f"{r['variant']:12s} {r['msa_mode']:11s} {r['n_samples']:4d} "
              f"{r['closed_pct']:8.1f} {ci:>14s} {r['plug_rmsd_mean']:9.2f} "
              f"{pub_s:>13s}")

    dest = Path(f"{run_name}_results.json")
    merged = {}
    if dest.exists():
        merged = {(r["variant"], r["msa_mode"]): r for r in json.loads(dest.read_text())}
    merged.update({(r["variant"], r["msa_mode"]): r for r in results})
    dest.write_text(json.dumps(list(merged.values()), indent=2))
    print(f"\nwrote {run_name}_results.json")
