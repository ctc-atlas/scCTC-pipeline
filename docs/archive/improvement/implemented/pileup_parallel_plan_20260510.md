# Pipeline Pileup Parallelization Plan

**Author:** drafted 2026-05-10 during 0509 batch run.
**Trigger to start:** after `pipeline_0509` (PID 966076) completes — verify with
`bash scripts/ops/check_pipeline_0509.sh`. **Do not start while it is running**;
modifying `run_samples.sh` while a resume-mode run is mid-flight risks
checkpoint inconsistencies.
**Use case:** the 8 new samples expected on 2026-05-11 (and all future batches).

## Motivation

The 0509 batch (6 samples) showed that **pileup is the real bottleneck**, not
CellBender. Measured per-sample timings on the running pipeline:

| Step | Per sample | Notes |
|------|-----------|-------|
| `python_phase0` (h5 cached from preprocess) | ~3 min | Just loads h5 |
| `python_phase0` (CB rerun, no cached h5) | ~12 min | Real CellBender on RTX 4090 |
| `pileup` (cellsnp-lite + Eagle2 phasing) | **~67 min** | BAM 25–40 G, 8 threads |

`run_samples.sh` runs both Python steps strictly serial across samples. For 8
samples that is `8 × ~3 + 8 × ~67 ≈ 9.3 hours` of Python phase before R even
starts. Estimated total wall time end-to-end with current code: ~10–11 h.

The machine has plenty of headroom that is not being used:

| Resource | Have | Pileup uses (per sample) |
|----------|------|--------------------------|
| CPU | 64 cores (AMD EPYC 9355 ×2) | ~7.5 cores (cellsnp `--nproc 8`) |
| RAM | 1.0 TiB | ~1 GB |
| GPU | 1 × RTX 4090 24G | 0% (pileup is CPU-only) |
| Disk | NVMe SSD | sequential BAM read |

cellsnp-lite is multi-threaded, but `run_samples.sh` runs at most one pileup
at a time. With 64 cores we can safely run **8 pileups concurrently** (single
wave for an 8-sample batch).

The skill `dld-pipeline-runner/SKILL.md:32` currently says "single-CPU
constraint" for pileup — this is misleading and will be updated as part of
this plan.

## Decision: scope of change

**In scope:**
- Add `--max-pileup-parallel N` to `run_samples.sh` (default `1`, backward
  compatible).
- Split the Python phase into two loops:
  serial `phase0` (GPU constraint, real) → parallel `pileup` (up to N).
- Write 0510 batch ops scripts that use the new flag.
- Update `dld-pipeline-runner/SKILL.md` accordingly.

**Out of scope (deliberately not doing):**
- `phase0` + `pileup` pipelining (overlap sample N+1's `phase0` with sample N's
  `pileup`). The win is small once preprocess produces h5 (`phase0` then is
  only ~3 min/sample), and the implementation complicates failure handling.
  Skip.
- Parallelizing `phase0`. Single GPU, `--max-cb-parallel 2` already exists in
  preprocess (which is the path that actually runs CellBender). The pipeline's
  `phase0` reads cached h5 and only takes seconds — no benefit.

## Estimated savings

Assuming preprocess ran cleanly (so `phase0` is cached load):

| Configuration | Python phase wall time (8 samples) |
|---------------|-----------------------------------|
| current (serial pileup) | `8×3 + 8×67` ≈ **560 min (9.3 h)** |
| `--max-pileup-parallel 4` (2 waves) | `8×3 + 2×67` ≈ **160 min (2.7 h)** |
| `--max-pileup-parallel 8` (1 wave) | `8×3 + 1×67` ≈ **90 min (1.5 h)** |

End-to-end estimate for 8 samples with `--max-pileup-parallel 8`:
preprocess ~3 h + pipeline ~2 h (Python 1.5 h + R 6-way 0.5–1 h) =
**~5 hours total**.

## Implementation

### Step 1 — modify `run_samples.sh`

Two edits.

**a) Add the flag (near line 75).**

Current:
```bash
MAX_PARALLEL=6
```

Add a new variable:
```bash
MAX_PARALLEL=6
MAX_PILEUP_PARALLEL=1
```

And in the argument parser (around line 84):
```bash
--max-parallel)        MAX_PARALLEL="${2:?--max-parallel requires a value}"; shift ;;
--max-pileup-parallel) MAX_PILEUP_PARALLEL="${2:?--max-pileup-parallel requires a value}"; shift ;;
```

Update the startup banner near line 216:
```bash
log "  Pileup    : $RUN_PILEUP  |  Max-parallel R: $MAX_PARALLEL  |  Max-pileup-parallel: $MAX_PILEUP_PARALLEL"
```

**b) Replace the Python phase loop (lines ~404–419).**

Current:
```bash
if [[ "$SKIP_PYTHON" == false ]]; then
    log "========== Python 阶段 (串行) =========="
    for SID in "${SAMPLE_IDS[@]}"; do
        if ! _run_python_step python_phase0 "$SID"; then
            PY_FAILED+=("$SID"); continue
        fi
        if [[ "$RUN_PILEUP" == "true" ]]; then
            if ! _run_python_step pileup "$SID"; then
                log "[WARN] $SID: pileup 失败 → R 阶段将跳过（防 expression-only Numbat 退化）"
                PY_FAILED+=("$SID")
            fi
        fi
    done
    ...
fi
```

Replacement:
```bash
if [[ "$SKIP_PYTHON" == false ]]; then
    log "========== Python 阶段 =========="
    log "  phase0 串行 (GPU 限制) | pileup 最多 ${MAX_PILEUP_PARALLEL} 路并行 (CPU)"

    # ── Serial phase0 ────────────────────────────────────────────────────
    PHASE0_OK_SIDS=()
    for SID in "${SAMPLE_IDS[@]}"; do
        if _run_python_step python_phase0 "$SID"; then
            PHASE0_OK_SIDS+=("$SID")
        else
            PY_FAILED+=("$SID")
        fi
    done

    # ── Parallel pileup over phase0-passing samples ─────────────────────
    if [[ "$RUN_PILEUP" == "true" && ${#PHASE0_OK_SIDS[@]} -gt 0 ]]; then
        PILEUP_PIDS=()
        PILEUP_SID_FOR_PID=()
        PILEUP_ACTIVE=0

        _wait_pileup_slot() {
            while [[ $PILEUP_ACTIVE -ge $MAX_PILEUP_PARALLEL ]]; do
                for i in "${!PILEUP_PIDS[@]}"; do
                    if ! kill -0 "${PILEUP_PIDS[$i]}" 2>/dev/null; then
                        local rc=0
                        wait "${PILEUP_PIDS[$i]}" 2>/dev/null || rc=$?
                        local sid="${PILEUP_SID_FOR_PID[$i]}"
                        if [[ $rc -eq 0 ]]; then
                            log "[PILEUP:DONE] $sid"
                        else
                            log "[WARN] $sid: pileup 失败 → R 阶段将跳过（防 expression-only Numbat 退化）"
                            PY_FAILED+=("$sid")
                        fi
                        unset 'PILEUP_PIDS[$i]' 'PILEUP_SID_FOR_PID[$i]'
                        PILEUP_ACTIVE=$((PILEUP_ACTIVE - 1))
                    fi
                done
                PILEUP_PIDS=("${PILEUP_PIDS[@]}")
                PILEUP_SID_FOR_PID=("${PILEUP_SID_FOR_PID[@]}")
                sleep 2
            done
        }

        for SID in "${PHASE0_OK_SIDS[@]}"; do
            _wait_pileup_slot
            log "[PILEUP:LAUNCH] $SID  (slot $((PILEUP_ACTIVE + 1))/$MAX_PILEUP_PARALLEL)"
            (_run_python_step pileup "$SID") &
            PILEUP_PIDS+=($!)
            PILEUP_SID_FOR_PID+=("$SID")
            PILEUP_ACTIVE=$((PILEUP_ACTIVE + 1))
        done

        # Drain remaining
        for i in "${!PILEUP_PIDS[@]}"; do
            local rc=0
            wait "${PILEUP_PIDS[$i]}" 2>/dev/null || rc=$?
            local sid="${PILEUP_SID_FOR_PID[$i]}"
            if [[ $rc -eq 0 ]]; then
                log "[PILEUP:DONE] $sid"
            else
                log "[WARN] $sid: pileup 失败 → R 阶段将跳过（防 expression-only Numbat 退化）"
                PY_FAILED+=("$sid")
            fi
        done
    fi

    if [[ ${#PY_FAILED[@]} -gt 0 ]]; then
        log "[WARN] Python 失败样本（已从 R 阶段排除）: ${PY_FAILED[*]}"
    fi
else
    ...
fi
```

Notes:
- `_run_python_step` is reused as-is — it already handles per-sample logging,
  checkpoint, and exit codes. Background-launching it preserves all that.
- Failures append to the existing `PY_FAILED` array; the downstream R-phase
  exclusion logic does not change.
- The slot-waiter mirrors the proven pattern from `run_preprocess.sh`'s
  `wait_for_slot`.

### Step 2 — write 0510 batch ops scripts

Mirror the 0509 pattern. Two pairs after ingest is done:

- `scripts/ops/run_preprocess_0510.sh`
- `scripts/ops/check_preprocess_0510.sh`
- `scripts/ops/run_pipeline_0510.sh` — calls `run_samples.sh --max-pileup-parallel 8`
- `scripts/ops/check_pipeline_0510.sh`

Use lock names `preprocess_0510` and `pipeline_0510`.

For `run_pipeline_0510.sh` the `ops_launch` body becomes:
```bash
ops_launch pipeline_0510 \
    "cd '$REPO' && SCRNA_CONFIG_PATH='$CONFIG' bash run_samples.sh --max-pileup-parallel 8"
```

### Step 3 — smoke test before unleashing on the 8 samples

After `pipeline_0509` finishes (so the 6 samples have `pileup.done`):
1. Pick 2 samples (say `RM260417-2,RM260417-3`).
2. `rm` their `.checkpoints/pileup.done` markers and the `pileup/` output dirs.
3. Run a mini test:
   ```bash
   SCRNA_CONFIG_PATH=configs/batch/run_config_0509_new.yaml \
       bash run_samples.sh --samples RM260417-2,RM260417-3 \
           --only pileup --max-pileup-parallel 2 --detach
   ```
4. Confirm two cellsnp-lite processes run concurrently and both finish OK.
5. Verify `pileup/phased/df_allele.tsv.gz` is produced for both.
6. If it works, proceed to 0510 batch. If not, revert `run_samples.sh` and
   debug.

### Step 4 — update the skill

`.agents/skills/dld-pipeline-runner/SKILL.md`:

- Line 32: change "and `pileup` run **serially**" → "`pileup` defaults to
  serial but can run in parallel via `--max-pileup-parallel N`".
- All-flags table (~line 37): add `--max-pileup-parallel N | 1 | Max
  concurrent pileup jobs (each cellsnp-lite uses ~8 threads)`.
- Add a short note in Pattern A example showing `--max-pileup-parallel 8`
  for a typical 8-sample batch.

## Workflow for tomorrow's 8 samples (end-to-end)

1. **Receive new CSV snapshot** (e.g. `docs/snapshots/scRNA-seq-list-20260511.csv`)
2. **Ingest** — symlinks + manifest TSV update:
   ```bash
   bash scripts/ingest.sh docs/snapshots/scRNA-seq-list-20260511.csv \
       --disk /data/from_Dxu_Disk20260420
   ```
   Then patch `platform` / `matrix_raw` / `bam_source` / `disease` /
   `sample_class` columns in `sample_data_map.tsv` for the 8 new rows
   (ingest leaves these as `unknown` / empty). See the 0509 inline Python
   patch for the recipe.
3. **Register batch yaml** — `configs/batch/run_config_0511_new.yaml`,
   following `dld-sample-registration` skill. Per-sample stanzas with
   correct `platform` (droplet vs microwell), `matrix_dir`, `matrix_raw`,
   `bam_path`, `disease`, `target_tumor_type`, `patient_id`, `sample_class`.
4. **Phase A — preprocess** (run_preprocess.sh has both fixes from commit
   `d29f2e1`: ulimit + `matrix_raw` existence check; new samples will route
   correctly to FASTQ_ONLY → CB-Solo and produce real h5):
   ```bash
   bash scripts/ops/run_preprocess_0511.sh
   bash scripts/ops/check_preprocess_0511.sh   # wait until 6/6 ✓ (or 8/8)
   ```
   Estimated ~3 hours for 8 samples.
5. **Phase B — pipeline** (uses new `--max-pileup-parallel 8`):
   ```bash
   bash scripts/ops/run_pipeline_0511.sh
   bash scripts/ops/check_pipeline_0511.sh
   ```
   Estimated ~2 hours.
6. **Optional — regenerate all-samples snapshot** per
   `dld-sample-registration` skill, adding `run_config_0511_new.yaml` to the
   merge sources.

## Risk / rollback

- The `run_samples.sh` change is additive: default `MAX_PILEUP_PARALLEL=1`
  preserves current behavior exactly. Existing scripts and resume runs are
  unaffected.
- If parallel pileup misbehaves, revert by passing `--max-pileup-parallel 1`
  (or just not passing the flag).
- Smoke test in step 3 is the safety net. Don't skip it.

## Verification checklist before declaring done

- [ ] `run_samples.sh --help` (if it has one) or banner shows the new flag
- [ ] `--max-pileup-parallel 1` smoke test still passes (backward compat)
- [ ] `--max-pileup-parallel 2` smoke test on 2 samples shows 2 concurrent
      cellsnp-lite processes via `pgrep -af cellsnp`
- [ ] Per-sample `pileup/phased/df_allele.tsv.gz` produced for both
- [ ] `--max-pileup-parallel 8` end-to-end on 0511 batch produces 8 reports
- [ ] `dld-pipeline-runner/SKILL.md` updated
- [ ] Commit message references commits `d29f2e1` (matrix_raw fix) and
      `ba26111` (done_pattern fix) so the hardening trail is contiguous
