"""cf-bioemu2 (colabfold-cuda) vs vendor BioEmu2, same constructs, same MSA, same GPU.

Four arms: cf default, cf --exact, cf --no-fp8, and vendor PyTorch. All time SAMPLING
ONLY (MSA cached, weights and model pre-warmed) so the speed-up is same-basis. The cf
arms share weights and per-chunk seeds, so they pair sample by sample; the port draws its
own noise, so cf against vendor compares as populations only.

TRUNK PRECISION IS PART OF THE BASIS. The vendor arm defaults to bf16-mixed + TF32,
because that is what a bare load_model() does -- it is NOT float32. Timing a float32
vendor arm against a cf arm inflates the speed-up (float32 is ~1.56x slower on L40S).
Set REF_PRECISION=32-true REF_MATMUL=highest to time the float32 basis instead; the
value used is recorded in each timing.json.

  modal run modal_cfcuda_bench.py::main --arm cf|exact|nofp8|ref
"""

import os
import shlex
import subprocess
import time
from pathlib import Path
from typing import Final

import modal

CFCUDA_REPO: Final[str] = "https://github.com/sokrypton/colabfold-cuda"
CFCUDA_COMMIT: Final[str] = "90e9d96421f9a1f404b6d632426c96536f898285"
CFCPP_COMMIT: Final[str] = "0356327bb18325f7c4403c9d7d4f65bb9b63bbb0"

SRC: Final[str] = "/cfcuda"
CUDA_ARCHS: Final[str] = os.environ.get("CFCUDA_ARCHS", "89")  # 89 = L40S
GPU: Final[str] = os.environ.get("GPU", "L40S")
TIMEOUT: Final[int] = int(float(os.environ.get("TIMEOUT_HOURS", "4")) * 3600)
RATE: Final[float] = 1.95  # $/hr L40S, ESTIMATE

VOL = Path("/vol")
BENCH = VOL / "cfcuda_bench"
SEED: Final[int] = 20261210
STEPS: Final[int] = 200
CF_BATCH: Final[int] = int(os.environ.get("CF_BATCH", "16"))
REF_BATCH: Final[int] = 16
# Vendor-arm trunk precision. Default reproduces the measured basis (bare load_model()
# is bf16-mixed + TF32). Threaded as a function ARG, never read inside the container:
# os.environ there is the container's, not the launching shell's.
REF_PRECISION: Final[str] = os.environ.get("REF_PRECISION", "bf16-mixed")
REF_MATMUL: Final[str] = os.environ.get("REF_MATMUL", "high")

ALL8 = ["T2_A404V", "T2_WT", "T2_R405A", "T2_N400A", "T2_F402A",
        "T2_NFR_AAA", "T1_WT", "T1_R384W"]
REF2 = ["T2_WT", "T1_WT"]  # one 372 aa, one 346 aa

app = modal.App("tesk-cfcuda-bench")
volume = modal.Volume.from_name("tesk-bioemu2", create_if_missing=True)
weights = modal.Volume.from_name("tesk-cfcuda-weights", create_if_missing=True)

cf_image = (
    modal.Image.from_registry("nvidia/cuda:12.6.3-devel-ubuntu24.04", add_python="3.11")
    .apt_install("git", "curl", "gzip", "libzstd1", "libzstd-dev", "ca-certificates",
                 "build-essential")
    .uv_pip_install("mdtraj", "numpy", "requests")
    .run_commands(
        f"git clone {shlex.quote(CFCUDA_REPO)} {SRC}",
        f"cd {SRC} && git checkout {CFCUDA_COMMIT}",
        f"cd {SRC} && git submodule update --init",
        f"cd {SRC} && git -C cpp rev-parse HEAD | grep -qx {CFCPP_COMMIT}"
        f" || (echo 'cpp submodule moved' >&2; exit 3)",
        f"cd {SRC} && s=$(date +%s)"
        f" && bash build.sh bioemu2 --archs={shlex.quote(CUDA_ARCHS)}"
        f" ; rc=$?; e=$(date +%s); echo \"CFCUDA_BUILD_SECONDS=$((e-s)) rc=$rc\";"
        f" tail -40 /tmp/localfold-cuda-build.log 2>/dev/null; exit $rc",
        f"test -x {SRC}/cf-bioemu2 || (echo 'cf-bioemu2 did not build' >&2; exit 3)",
    )
    .add_local_file(Path(__file__).parent / "constructs.py", "/root/constructs.py")
)

ref_image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git")
    .pip_install("bioemu2[cuda]", "mdtraj", "numpy", "scipy", "requests")
    .add_local_file(Path(__file__).parent / "constructs.py", "/root/constructs.py")
)


def _sh(cmd: str, cwd: str = SRC) -> "tuple[int, float]":
    t0 = time.perf_counter()
    p = subprocess.Popen(["bash", "-lc", cmd], cwd=cwd, text=True, bufsize=1,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env={**os.environ, "HOME": "/root"})
    assert p.stdout is not None
    for line in p.stdout:
        print(line, end="", flush=True)
    return p.wait(), time.perf_counter() - t0


def _a3m_for(seq: str) -> str:
    """The deep ColabFold a3m the original run used, matched by query sequence."""
    import json
    for f in sorted((VOL / "msa_cache").glob("*.json")):
        d = json.loads(f.read_text())
        if d.get("request", {}).get("sequences", [None])[0] == seq:
            return d["a3ms"][0]
    raise RuntimeError(f"no cached MSA for the {len(seq)} aa query; run the deep arm first")


@app.function(image=cf_image, gpu=GPU, volumes={str(VOL): volume, "/root/.cache/localfold": weights},
              timeout=TIMEOUT, cpu=8, memory=32768)
def cf_sample(variant: str, n: int, run: str, mode: str = "fast") -> dict:
    """Times the sampling calls only; the first call warms weights and is excluded.

    mode picks the precision path. All three read the same int8 weight blob: --exact changes
    the arithmetic, not the weights, and --no-fp8 drops FP8 while keeping f16/bf16.
    """
    import json
    import sys

    sys.path.insert(0, "/root")
    from constructs import VARIANTS

    con = VARIANTS[variant]
    seq = con.sequence()
    tag = {"fast": "cf", "exact": "cfexact", "nofp8": "cfnofp8"}[mode]
    flag = {"fast": "", "exact": " --exact", "nofp8": " --no-fp8"}[mode]
    out = BENCH / run / f"{tag}__{variant}"
    out.mkdir(parents=True, exist_ok=True)
    a3m = out / "msa.a3m"
    a3m.write_text(_a3m_for(seq))

    base = (f"{SRC}/cf-bioemu2 --sequence={seq} --a3m={a3m}"
            f" --mode=equilibrium --sampler=edm --steps={STEPS}"
            f"{flag}")

    warm_dir = out / "warm"
    warm_dir.mkdir(exist_ok=True)
    rc, _ = _sh(f"{base} --samples=1 --seed=1 --out={warm_dir}/w.pdb")
    if rc != 0:
        raise RuntimeError(f"{variant}: cf-bioemu2 warm-up failed rc={rc}")

    sampled, secs, chunk = 0, 0.0, 0
    while sampled < n:
        k = min(CF_BATCH, n - sampled)
        d = out / f"chunk{chunk}"
        d.mkdir(exist_ok=True)
        rc, w = _sh(f"{base} --samples={k} --seed={SEED + chunk} --out={d}/s.pdb")
        if rc != 0:
            raise RuntimeError(f"{variant}: cf-bioemu2 chunk {chunk} rc={rc}")
        secs += w
        sampled += k
        chunk += 1
        volume.commit()

    res = {"arm": tag, "variant": variant, "n": sampled, "steps": STEPS,
           "gpu": GPU, "batch": CF_BATCH, "sample_seconds": round(secs, 2),
           "seconds_per_sample": round(secs / sampled, 3), "path": str(out)}
    (out / "timing.json").write_text(json.dumps(res, indent=2))
    volume.commit()
    print(f"[{tag}/{variant}] {sampled} samples in {secs:.1f}s "
          f"= {secs / sampled:.2f} s/sample", flush=True)
    return res


@app.function(image=ref_image, gpu=GPU, volumes={str(VOL): volume},
              timeout=TIMEOUT, cpu=8, memory=32768)
def ref_sample(variant: str, n: int, run: str,
               precision: str, matmul_precision: str) -> dict:
    """Arm B. MSA and model load happen before the timer starts."""
    import json
    import sys

    sys.path.insert(0, "/root")
    from bioemu2 import EmuSession, System, get_msa, load_model, save_frames
    from bioemu2.sampling import sampler_from_preset

    from constructs import VARIANTS

    con = VARIANTS[variant]
    seq = con.sequence()
    out = BENCH / run / f"ref__{variant}"
    out.mkdir(parents=True, exist_ok=True)

    a3m = out / "msa.a3m"
    a3m.write_text(_a3m_for(seq))
    system = System.from_description(proteins=[seq])
    msa = get_msa(system, source=a3m)
    print(f"[ref/{variant}] precision={precision} matmul={matmul_precision}", flush=True)
    model = load_model(precision=precision, matmul_precision=matmul_precision)
    session = EmuSession(system, model=model, mode="equilibrium", msa=msa)
    sampler = sampler_from_preset("edm", mode="equilibrium", num_steps=STEPS)

    session.sample(num_samples=1, batch_size=1, sampler=sampler, seed=1)  # warm

    t0 = time.perf_counter()
    samples = session.sample(num_samples=n, batch_size=REF_BATCH, sampler=sampler, seed=SEED)
    secs = time.perf_counter() - t0
    save_frames(samples, out)

    res = {"arm": "ref", "variant": variant, "n": n, "steps": STEPS, "gpu": GPU,
           "batch": REF_BATCH, "precision": precision,
           "matmul_precision": matmul_precision, "sample_seconds": round(secs, 2),
           "seconds_per_sample": round(secs / n, 3), "path": str(out)}
    (out / "timing.json").write_text(json.dumps(res, indent=2))
    volume.commit()
    print(f"[ref/{variant}] {n} samples in {secs:.1f}s = {secs / n:.2f} s/sample", flush=True)
    return res


@app.function(image=cf_image, volumes={str(VOL): volume}, timeout=3600, cpu=4, memory=16384)
def score_cf(variant: str, run: str, tag: str = "cf") -> dict:
    """Same metric as the original run, on cf's per-sample PDBs."""
    import json
    import sys

    import mdtraj as md
    import numpy as np

    sys.path.insert(0, "/root")
    from constructs import VARIANTS

    con = VARIANTS[variant]
    out = BENCH / run / f"{tag}__{variant}"
    pdbs = sorted(p for d in sorted(out.glob("chunk*")) for p in sorted(d.glob("*.pdb")))
    if not pdbs:
        raise RuntimeError(f"{variant}: no cf PDBs under {out}")
    traj = md.load([str(p) for p in pdbs])

    ref_full = md.load(str(VOL / "reference" / f"{con.uniprot}_afdb.pdb"))

    def ref_ca(resids):
        return np.array([ref_full.topology.select(f"resSeq {r} and name CA")[0] for r in resids])

    def smp_ca(idxs):
        return np.array([traj.topology.select(f"resid {i} and name CA")[0] for i in idxs])

    core_resids = [r for r in range(con.kinase_domain[0], con.kinase_domain[1] + 1)
                   if not con.activation_loop[0] <= r <= con.activation_loop[1]]
    plug_resids = list(range(con.plug[0], con.plug[1] + 1))
    core_ref, core_smp = ref_ca(core_resids), smp_ca([con.idx(r) for r in core_resids])
    plug_ref, plug_smp = ref_ca(plug_resids), smp_ca([con.idx(r) for r in plug_resids])

    traj.superpose(ref_full, atom_indices=core_smp, ref_atom_indices=core_ref)
    d = traj.xyz[:, plug_smp, :] - ref_full.xyz[0, plug_ref, :]
    plug_rmsd = np.sqrt((d ** 2).sum(-1).mean(-1)) * 10.0
    core_d = traj.xyz[:, core_smp, :] - ref_full.xyz[0, core_ref, :]
    core_rmsd = np.sqrt((core_d ** 2).sum(-1).mean(-1)) * 10.0

    closed = plug_rmsd < 4.0
    n = len(closed)
    rng = np.random.default_rng(0)
    boot = rng.binomial(n, closed.mean(), size=5000) / n
    lo, hi = np.percentile(boot, [2.5, 97.5]) * 100

    res = {"arm": tag, "variant": variant, "n_samples": int(n),
           "core_rmsd_to_afdb_mean": round(float(core_rmsd.mean()), 2),
           "plug_rmsd_mean": round(float(plug_rmsd.mean()), 2),
           "closed_pct": round(100.0 * float(closed.mean()), 1),
           "closed_pct_ci95": [round(float(lo), 1), round(float(hi), 1)],
           "plug_rmsd_all": [round(float(x), 3) for x in plug_rmsd]}
    (out / "analysis.json").write_text(json.dumps(res, indent=2))
    volume.commit()
    print(f"[{tag}/{variant}] closed {res['closed_pct']}% CI{res['closed_pct_ci95']} "
          f"core {res['core_rmsd_to_afdb_mean']} A", flush=True)
    return res


@app.local_entrypoint()
def smoke(run: str = "smoke"):
    r = cf_sample.remote("T2_WT", 2, run)
    print(r)


@app.local_entrypoint()
def main(arm: str = "cf", n: int = 200, run: str = "bench1"):
    import json

    if arm in ("cf", "exact", "nofp8"):
        mode = {"cf": "fast", "exact": "exact", "nofp8": "nofp8"}[arm]
        tag = {"cf": "cf", "exact": "cfexact", "nofp8": "cfnofp8"}[arm]
        vs = ALL8 if arm == "cf" else (REF2 if arm == "exact" else ["T2_WT"])
        timing = list(cf_sample.starmap([(v, n, run, mode) for v in vs]))
        scores = list(score_cf.starmap([(v, run, tag) for v in vs]))
        out = {"timing": timing, "scores": scores}
    elif arm == "ref":
        out = {"timing": list(ref_sample.starmap(
            [(v, n, run, REF_PRECISION, REF_MATMUL) for v in REF2]))}
    else:
        raise ValueError(arm)

    dest = Path(f"cfcuda_bench_{arm}.json")
    dest.write_text(json.dumps(out, indent=2))
    tot = sum(t["sample_seconds"] for t in out["timing"])
    print(f"\n{arm}: {tot / 3600:.3f} GPU-h sampling, ~${tot / 3600 * RATE:.2f}")
    for t in out["timing"]:
        print(f"  {t['variant']:12s} {t['seconds_per_sample']:7.2f} s/sample")
    print(f"wrote {dest}")
