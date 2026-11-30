# Compute placement, GPU acceleration and distributed execution — API reservation

Status: **reserved** (names and contracts fixed; implementation lands with the Pipeline
feature and later). Date: 2026-11-30.

## 1. Where the time goes (measured)

| Stage | Measured | Bound by | Device |
|---|---|---|---|
| Ingestion: CZI (JPEG-XR) -> OME-Zarr (tanoa) | ~950 CPU-s per 1.3 Gpx crop ⇒ ~4 CPU-h per 20 Gpx slide | JPEG-XR decode (no GPU decoder exists) | **CPU** (scale out) |
| Zarr read + zstd/blosc decompress | I/O over SMB dominates | network/disk | CPU (nvCOMP optional later) |
| Tissue mask (coarse level) | seconds | — | CPU |
| Stain estimation / calibration | 3x3 covariance + eigen on sampled px; QuPath-exact float32/sequential sums | correctness | **CPU only** (exactness contract) |
| Colour deconvolution + threshold + per-tile counts | ~17 Mpx/s on 8 CPU workers (~6.5 min/slide) | memory bandwidth, elementwise | **GPU** (fused kernel, ~1+ Gpx/s) |
| Morphology on masks (closing, fill holes) | moderate | elementwise/stencil | GPU (cuCIM) optional |
| Connected components / fragment stats | moderate | memory | GPU (cuCIM label) optional |
| Vectorisation (contour tracing, polygon merge, simplify) | 2.2 M fragments/slide | branchy, GEOS | **CPU** (scale out per tile) |
| QC rendering, exports (GeoJSON, ROI zip, QuPath project) | small | — | CPU |
| Future learned models (tissue/collagen DL segmentation) | — | compute | **GPU** |

Conclusion: the only GPU-meaningful stage today is a **fused decon → threshold → tile-count
kernel** (plus optional cuCIM morphology/labelling and future DL models). Everything
upstream (decode, decompress) and downstream (vectorise, export) is CPU work that scales
with node count. Hence: **many CPU producers, few GPU consumers.**

Hardware today: cpu-host (16 cores, 125 GB, Quadro RTX 4000 8 GB) = local host / CPU
producer; gpu-node (32 cores, 251 GB, 2x RTX A4500 20 GB) = GPU runner; later Slurm
(CPU partition for producers, GPU partition for consumers).

## 2. Two-level producer/consumer design

**Between nodes / jobs — the filesystem is the queue.** Each Pipeline step writes its
artefacts + a checkpoint manifest under `workdir/<step>/<slide>/`. A downstream step on
another node starts when its inputs' manifests exist. Robust, resumable, Slurm-native
(job arrays per slide, dependencies between stages), no long-lived network services.
`workdir` must be on storage both node types see (HPC scratch; locally an NFS export of
the CPU host RAID or the GPU node NVMe — not RFS/Ceph SMB, which are archive targets only).

**Inside a node — bounded in-memory queues to overlap I/O and compute.**
```
reader pool (CPU procs) --TileBatch--> [bounded queue] --> device worker (GPU/CPU) --Result--> [bounded queue] --> writer pool (CPU)
   read+decompress shards                                   fused decon/threshold/count            compress shards, per-tile CSV, vectorise
```
Unit of work = one shard-aligned tile (default 4096² = 16 inner 1024² chunks), so reads
and writes are whole-shard (no read-modify-write). Queue depth bounds RAM. Per-tile
results are pure functions of (tile, params) => order-independent, deterministic.

## 3. Reserved API

```python
import pyHisto as histo

# Resources a step needs; the executor maps them to processes / nodes / Slurm partitions.
histo.Resources(device="cpu" | "gpu", cpus=4, gpus=0, mem_gb=8, walltime="02:00:00")

# Step granularity (declared on each step class):
histo.Granularity.DATASET   # once across all slides (ProposeRegions, CalibrateStains)
histo.Granularity.SLIDE     # once per slide (TissueMask, QC, Export)
histo.Granularity.TILE      # streamed per tile through the producer/consumer engine
                            # (Deconvolve, Threshold, Quantify, Vectorize)

# Every step: class attributes `granularity`, `resources`; params are a dataclass
# (YAML round-trip); `run(ctx)` for DATASET/SLIDE, `process(tile, ctx)` for TILE.

# Executors (where/how steps run):
histo.exec.Local(jobs=8, devices="auto")                    # this machine
histo.exec.Remote(host="gpu-node", workdir=..., env="pixi") # ssh; for the GPU runner
histo.exec.Slurm(partitions={"cpu": "short", "gpu": "gpu_short"}, account=...,
                 container="collagen-quant.sif")            # sbatch job arrays + deps
pipe.run(slides, executor=histo.exec.Slurm(...))
pipe.plan(slides, executor=...)  # dry run: jobs, resources, dependencies, est. cost

# Streaming engine used by TILE steps (also usable directly):
histo.stream.run_tiles(slide, fn, *, tile_px=4096, readers=4, writers=4,
                       queue_depth=8, device="cpu"|"cuda:0")

# Array backend for device-portable kernels (Array API standard; NumPy or CuPy):
histo.backend.get_namespace(device)        # -> numpy | cupy
histo.stain.deconvolve(rgb, stains, *, device="cpu" | "cuda:0")  # same results within
                                                                  # documented tolerance
```

Contracts reserved now:
- **CPU is the reference.** GPU kernels must match the CPU path within a tested tolerance
  (elementwise decon: max |Δ| <= 1 grey level on uint8 output; tile counts identical).
  Stain estimation/calibration has **no** GPU path (QuPath-exactness).
- **Device is a parameter, not a code fork:** kernels are written once against the array
  namespace; CuPy is an optional extra (`pyHisto[gpu]`); absence of a GPU falls back to CPU
  with a warning, never an error, unless `device="cuda"` is explicitly required.
- **Checkpoint manifests are the inter-node interface:** step name, params hash, input
  manifest hashes, versions, outputs list; a step is skipped iff its manifest matches.
- **Provenance records placement:** run.json lists per step the executor, host, device
  (GPU model) — results must not depend on it, but it must be traceable.

## 4. Rollout
1. Pipeline feature: implement Resources/Granularity/manifests + `exec.Local`;
   `exec.Remote/Slurm` and GPU raise NotImplementedError with a pointer here.
2. `histo.stream.run_tiles` CPU engine (reader/worker/writer pools, bounded queues) —
   replaces decon_seg_zarr's ad-hoc pool.
3. CuPy fused decon/threshold/count kernel + CPU-vs-GPU equivalence tests (run on gpu-node).
4. `exec.Remote(gpu-node)` then `exec.Slurm` (BMRC), with a shared workdir.
5. cuCIM morphology/labelling; DL segmentation steps (GPU-only Resources).
