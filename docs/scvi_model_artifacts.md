# scVI OOD Model Artifacts

The scVI OOD detector is implemented in `python/03c_scvi_ood.py`, but the
trained model artifact is not stored in git. The artifact can be large and may
be trained from controlled reference data, so it should be distributed
separately from the source repository, for example through an object store,
GitHub Release asset, institutional file share, or Zenodo record.

## Current Reference Artifact

The local reference artifact inspected for this release is:

- Version tag: `v1_20260529`
- Local source path on the maintainer machine: not distributed in git; package from `/path/to/scRNA-results/.scvi_ood_ref/v1_20260529`
- Approximate size: 1.4 GB
- scvi-tools version recorded in model manifests: `1.4.2`
- Platforms present: `droplet`, `microwell`, `xingeyuan_v3`

Per-platform manifest summary:

| Platform | Reference cells | HVGs | Latent dimensions | kNN | Epochs | Seed | Donors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| droplet | 119,905 | 2,000 | 30 | 15 | 200 | 0 | 21 |
| microwell | 168,127 | 2,000 | 30 | 15 | 200 | 0 | 10 |
| xingeyuan_v3 | 133,126 | 2,000 | 30 | 15 | 200 | 0 | 8 |

## Expected Directory Layout

Install the artifact so that `malignancy_detectors.scvi_ood.reference_dir`
points to the `latest` directory, or directly to a version directory with the
same internal layout:

```text
.scvi_ood_ref/
  latest -> v1_20260529
  v1_20260529/
    droplet/
      manifest.yaml
      model/
      ref_latent.npy
      ref_celltype.npy
    microwell/
      manifest.yaml
      model/
      ref_latent.npy
      ref_celltype.npy
    xingeyuan_v3/
      manifest.yaml
      model/
      ref_latent.npy
      ref_celltype.npy
```

The scoring code requires at minimum, for each enabled platform:

- `model/`: saved `scvi.model.SCVI` model directory.
- `ref_latent.npy`: reference latent embedding.
- `manifest.yaml`: model version and training parameters.
- `ref_celltype.npy`: reference cell-type labels used when balanced kNN is
  enabled.

## Configuration

Set the detector block in `configs/run_config.yaml` after placing the artifact:

```yaml
malignancy_detectors:
  scvi_ood:
    kind: scvi_ood
    enabled: true
    phase: shadow
    weight: 0.0
    reference_dir: /path/to/scRNA-results/.scvi_ood_ref/latest
    score_column: ScVI_OOD_Score
```

The detector is intentionally configured as a shadow detector with weight `0.0`.
It writes sidecar scores to `<sample_out_dir>/scvi_ood/scores.csv`; downstream
reporting can show the evidence without letting this model alone drive a
malignancy call.

## Artifact Packaging

Recommended packaging command:

```bash
cd /path/to/scRNA-results
tar -czf scvi_ood_ref_v1_20260529.tar.gz .scvi_ood_ref/v1_20260529
sha256sum scvi_ood_ref_v1_20260529.tar.gz > scvi_ood_ref_v1_20260529.sha256
```

Recommended publication metadata:

- Artifact name: `scvi_ood_ref_v1_20260529.tar.gz`
- SHA256: publish the value from the `.sha256` file.
- Training manifest: publish the per-platform `manifest.yaml` files.
- Compatibility: `scvi-tools 1.4.2`, Python 3.11 environment matching
  `envs/scvi-spikein.yml`.
- Data policy: state whether the training donors and cell labels can be shared.
  If the training data cannot be shared, publish only the model artifact and
  manifest-level summary.

## Validation After Installation

After extracting the artifact, verify the files and run a score pass on a small
sample:

```bash
test -d /path/to/scRNA-results/.scvi_ood_ref/latest/droplet/model
test -s /path/to/scRNA-results/.scvi_ood_ref/latest/droplet/ref_latent.npy

"$HOME/miniconda3/envs/scvi-spikein/bin/python" python/03c_scvi_ood.py \
  --mode score \
  --config configs/run_config.yaml
```

If the artifact is unavailable, keep `enabled: false`. The rest of the pipeline
will continue without scVI OOD scores, and report pages should display this as
missing shadow evidence rather than silently treating the detector as negative.
