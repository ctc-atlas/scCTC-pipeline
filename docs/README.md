# docs Index

This directory mixes long-form strategy contracts, benchmark contracts,
operational playbooks, data inventories, and historical archives.

For AI agents and new maintainers, the default reading order is:

1. `AGENTS.md`
2. `.agents/skills/dld-scrna-analysis/SKILL.md`
3. the smallest companion skill relevant to the task
4. only then the specific `docs/` file needed for that task

Common operational routing:

- sample-file lookup or raw-versus-filtered matrix choice
  - `.agents/skills/dld-data-resolution/SKILL.md`
- reruns, `--resume`, `--from`, or checkpoint cleanup
  - `.agents/skills/dld-rerun-checkpoint-discipline/SKILL.md`
- concurrent agent tasks, producer/reviewer worktrees, or PR workspace setup
  - `.agents/skills/dld-agent-workspaces/SKILL.md`
  - `docs/agent_task_workspaces.md`

## Contract Docs

These are the current long-form strategy contracts and should be treated as
authoritative when the task touches their domain:

- `current_strategy_concise.md`
  A concise reading guide for the current rare-cell V15 and pan-leuko V5
  strategy split. It explains the main line, but does not replace the
  authoritative long-form contracts below.

- `rare_cell_strategy_v15.md`
  Standalone current rare-cell / malignancy classification contract. It includes
  the current CNV evidence model, cell-level malignancy audit layer, detector
  registry status, rare-cell categories, artifact rules, shadow detector policy,
  and open TODOs without requiring older V12-V14 documents.
- `pan_leuko_strategy_v5.md`
  Standalone current pan-leukocyte classification and immune macroenvironment
  contract. It includes the current UCell lineage strategy, neutrophil-first
  rule, strict/expanded CBC view, immune overlays, risk flags, and Phase 4 TODOs
  without requiring the older V4 document.
- `benchmark_panel.md`
  Benchmark regression and release contract for strategy changes.
- `numbat_integration_design.md`
  CNV orthogonal verification design. Use it for Numbat/pileup details, while
  the current classification contract remains `rare_cell_strategy_v15.md`.

## Companion Reference Docs

These are commonly paired with the contracts above, but are not the default
entry point:

- `full_cohort_expectations.md`
  Full-cohort expectation sheet; use when comparing broad cohort runs rather
  than the six-sample release panel.
- `archive/strategy/`
  Historical rare-cell V12-V14 and pan-leuko V4 strategy contracts. Read only
  for audit, migration, or provenance.

## Ops And Playbooks

Read these only when the task is operational, infrastructural, or environment
specific:

- `gen_bam.md`
  FASTQ-to-BAM / STARsolo operational guide.
- `numbat101.md`
  Numbat environment setup, execution, and troubleshooting guide.
- `sample_directory_guide.md`
  Sample symlink tree and sample-data-map operational guide.
- `agent_task_workspaces.md`
  Task-scoped producer/reviewer worktree guide for concurrent agent work.

## Lessons Learned

- `lessons_learned.md`
  Cross-cutting methodology lessons from past SUNSETs and judgement-flip
  incidents. Read **before** any new detector design, large feasibility
  evaluation, or before declaring a research path infeasible. §0 lists the
  binding rules; §5 archives the case studies that produced them.

## Active Improvement Notes

`docs/improvement/` is reserved for unresolved or not-yet-implemented
improvement notes. The directory is physically organized into active TODOs and
archive buckets:

- `improvement/README.md`
  Active improvement index. It points to the current TODO set under
  `improvement/todo/` and to the archive buckets below.
- `improvement/todo/todo_20260525.md`
  Current TODO ledger after the 2026-05-25 cleanup pass. It separates
  unfinished strategy work, release-validation gaps, and optional research
  follow-ups.
- `archive/improvement/implemented/`
  Implemented, absorbed, or completed investigation notes.
- `archive/improvement/sunset/`
  Tested directions that should not enter current production strategy.
- `archive/improvement/implemented_20260525.md` and
  `archive/improvement/sunset_20260525.md`
  Human-readable ledgers for the implemented and SUNSET archive buckets.

## Inventory And Manifests

These are data catalogs, not default skill content:

- `matrix_inventory.md`
  Matrix inventory and clinical metadata anchoring.
- `raw_data_inventory.md`
  Raw data, FASTQ, matrix, and BAM coverage inventory.
- `snapshots/scRNA-seq-list-20260425.csv`
  Snapshot-style source sheet.

## Archive

- `archive/`
  Superseded strategy docs, implemented improvement proposals, historical
  analysis notes, and V14 planning artifacts. Do not cite as current unless a
  current strategy document explicitly points there as historical rationale.
