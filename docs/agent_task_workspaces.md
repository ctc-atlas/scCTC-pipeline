# Agent Task Workspaces

This document defines the default directory layout for running multiple agents
on independent tasks in the `scRNA-ana` repository.

The goal is simple: one task gets one isolated producer worktree and one
isolated reviewer worktree. Agents may change roles from task to task, so the
stable directory names are `producer/` and `reviewer/`, not `codex/`,
`claude/`, or `gemini/`.

## Standard Layout

Use `scripts/pr/agent-task-workspace.sh` from any existing `scRNA-ana` worktree:

```bash
scripts/pr/agent-task-workspace.sh init <task-slug>
```

By default this creates:

```text
~/agent-work/scRNA-ana/<task-slug>-YYYYMMDD/
  WORKSPACE.md
  workspace.env
  producer/
  reviewer/
```

The producer worktree is created on a new branch:

```text
pr/<task-slug>-YYYYMMDD
```

The reviewer worktree starts detached at the base ref, usually `origin/master`.
It is moved to the pushed PR branch only after the producer requests review.

**Multiple concurrent tasks**: `init <task-slug>` is idempotent at the **task
scope**, not at the workspace-root scope. Three concurrent agent tasks
naturally have three sibling task directories under the same workspace root:

```text
~/agent-work/scRNA-ana/
  audit-foo-20260526/
    producer/ reviewer/ WORKSPACE.md workspace.env
  feature-bar-20260527/
    producer/ reviewer/ WORKSPACE.md workspace.env
  docs-baz-20260527/
    producer/ reviewer/ WORKSPACE.md workspace.env
```

Each task has its own isolated worktrees and branch; no agent should cross
task directories.

## Worktree Retention

`producer/` and `reviewer/` are not deleted by merge. Post-merge cleanup may
remove `reviewer/`, but `producer/` is retained in place by default because it
may have long-running Python/R/scRNA jobs that still depend on the checked-out
repository tree.

If a long-running command is launched from a task worktree, write
`ACTIVE_RUNS.md` first at the task root or worktree root. Include PID, command,
cwd, output root, start time, expected finish, and cleanup owner. A simple
`NO_AUTO_CLEANUP` marker is also a hard stop.

## Main Draft Migration

A common workflow is to start editing directly in `.` and
only later decide to turn part of that work into a PR. Treat this as a supported
migration flow:

1. Create a normal task workspace with `producer/` and `reviewer/`.
2. Copy only the selected PR paths from `.` into
   `producer/`.
3. Record a task-local `main-draft-manifest.tsv` with each migrated path, the
   operation (`copied` or `deleted`), and the source content fingerprint from
   the main worktree at migration time. For regular files, use
   `git hash-object <path>` as the fingerprint.
4. Inspect the producer diff and split out any unrelated changes before commit.
5. After the producer diff is confirmed, restore only the manifest-listed paths
   in `.` back to `master`, but only if their current
   content still matches the recorded fingerprint.

Do not clean the main worktree with `git reset --hard` or a whole-repository
restore. The main worktree may contain unrelated drafts, local probe configs,
active-run inputs, or scratch files. Main cleanup is limited to manifest-listed
paths that are proven unchanged since migration.

If a manifest-listed path changed again in the main worktree after migration,
leave it alone and resolve manually. That newer edit may belong to a later PR.

**Manifest safety**: `workspace.env` is sourced as bash by `reviewer-ready`
and `status` (`source workspace.env`). Do not hand-edit it with
shell-special characters in values (e.g., a task slug containing `$()`,
backticks, or `;`) — regenerate via `init` instead. The default values
written by `init` are single-quoted and safe.

## Why This Layout

Do not let multiple agents write the same physical worktree. A shared worktree
makes it too easy for one agent to stage, rewrite, or delete another agent's
uncommitted files.

A task-scoped workspace gives these guarantees:

- producer and reviewer never share a working directory
- branch-local `.pr/` files stay attached to the task branch
- reviewer setup is repeatable from the task manifest
- the maintainer can inspect all task state from one parent directory
- agent identity is flexible: any agent can be producer or reviewer on a task

## Producer Flow

Create the task workspace:

```bash
scripts/pr/agent-task-workspace.sh init protocol-cleanup
```

Then work only in `producer/`:

```bash
cd ~/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD/producer
```

Before requesting review, the producer should:

1. follow `.agents/PR_PROTOCOL.md`
2. write `.pr/DESCRIPTION.md`
3. write `.pr/REVIEW_REQUEST.md`
4. run verification commands
5. push the branch:

```bash
git push -u origin pr/protocol-cleanup-YYYYMMDD
```

The producer worktree path is reference-only for reviewers. Reviewers must not
modify it. Producers should not copy or mirror files into `reviewer/` to keep it
"in sync"; reviewer state should come only from `reviewer-ready`, `git fetch`,
or an explicit checkout of the pushed PR branch.

## Reviewer Flow

After the producer pushes the PR branch and writes `.pr/REVIEW_REQUEST.md`, move
the reviewer worktree to that branch:

```bash
scripts/pr/agent-task-workspace.sh reviewer-ready ~/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD
```

Then review only in `reviewer/`:

```bash
cd ~/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD/reviewer
sed -n '1,240p' .pr/REVIEW_REQUEST.md
```

The reviewer writes a new file under `.pr/reviews/` and follows the writeback
mode declared in `.pr/REVIEW_REQUEST.md`. Except for explicit `read-only` mode,
review is not complete until the review file is committed and either pushed to
the PR branch or clearly reported as a local commit needing ingest.

## Chat Handoff Blocks

At every role transition, print a short block the maintainer can paste to the
next agent. The block must include repo path, task directory, PR branch, PR
request path, producer/reviewer worktree, state, files to read, and next action.

Example producer handoff:

```text
PRODUCER_REVIEW_HANDOFF
Repo: .
Task dir: ${HOME}/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD
PR branch: origin/pr/protocol-cleanup-YYYYMMDD
PR request: ${HOME}/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD/producer/.pr/REVIEW_REQUEST.md
Producer worktree: ${HOME}/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD/producer
Reviewer worktree: ${HOME}/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD/reviewer
State: READY_FOR_REVIEW
Files to read: .pr/REVIEW_REQUEST.md, .pr/DESCRIPTION.md
Next action: run scripts/pr/agent-task-workspace.sh reviewer-ready <task-dir>, then review and commit .pr/reviews/NNN-<agent>.md
Notes: writeback mode is in .pr/REVIEW_REQUEST.md; do not modify producer
```

## Status Check

At any point:

```bash
scripts/pr/agent-task-workspace.sh status ~/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD
```

This prints branch and short status for both worktrees.

## Custom Roots And Branches

Use a custom workspace root:

```bash
scripts/pr/agent-task-workspace.sh init protocol-cleanup --root /tmp/agent-work/scRNA-ana
```

Use a custom base or branch:

```bash
scripts/pr/agent-task-workspace.sh init protocol-cleanup --base origin/master --branch pr/protocol-cleanup-20260526
```

Use `--no-reviewer` only for quick producer-only setup. Standard PR work should
create both directories up front.

## Recovery From Partial Init Failure

`init` is not transactional. If it fails partway (e.g., disk full after the
producer worktree was added but before the reviewer worktree), retrying
errors with `task directory already exists`. Recovery is **manual and
destructive** — confirm at every step.

```bash
TASK_DIR=~/agent-work/scRNA-ana/<task-slug>-YYYYMMDD
BRANCH=pr/<task-slug>-YYYYMMDD

# STEP 1 — Confirm $TASK_DIR is actually the failed task workspace.
# Read WORKSPACE.md if it exists, and double-check the path matches the
# task you intended to create:
ls -la "$TASK_DIR"
cat "$TASK_DIR/WORKSPACE.md" 2>/dev/null

# STEP 2 — Inspect both worktrees for unexpected uncommitted work BEFORE
# any destructive command. If either worktree has scratch you want to
# keep, stop here and save it elsewhere first:
git -C "$TASK_DIR/producer" status --short 2>/dev/null
git -C "$TASK_DIR/reviewer" status --short 2>/dev/null

# STEP 3 — Remove the worktrees. Use --force ONLY after confirming no
# wanted work is at risk per STEP 2. Without --force, git refuses to
# remove a worktree with uncommitted changes:
git worktree remove "$TASK_DIR/producer" 2>/dev/null
git worktree remove "$TASK_DIR/reviewer" 2>/dev/null

# STEP 4 — Drop the producer branch if init had created it:
git branch -D "$BRANCH" 2>/dev/null

# STEP 5 — Final guard: confirm $TASK_DIR really is the failed task
# directory before `rm -rf`. A typo here removes whatever path you typed.
echo "About to remove: $TASK_DIR"
read -r -p "Confirm (yes/N)? " ack
[ "$ack" = "yes" ] && rm -rf "$TASK_DIR"

# Now safe to re-run init:
scripts/pr/agent-task-workspace.sh init <task-slug>
```

`init` deliberately stays non-transactional to keep the script simple and
to make recovery state visible to the operator (per the project's
"deliberately does not implement auto-cleanup" stance). Trade-off: every
recovery is operator-driven; the snippet above is the safe minimum
sequence — do not skip the inspect-before-destroy steps.

## Cleanup

Merge does not imply workspace deletion. After merge or rejection, `producer/`
is retained in place with its original files. The guarded cleanup helper removes
only `reviewer/` as a separate explicit action:

```bash
scripts/pr/cleanup-task-workspace.sh ~/agent-work/scRNA-ana/protocol-cleanup-YYYYMMDD
```

The helper refuses cleanup when it detects any of these conditions:

- dirty reviewer worktree state
- a process whose cwd is inside the reviewer worktree
- a process whose command line references the reviewer worktree path
- `ACTIVE_RUNS.md` or `NO_AUTO_CLEANUP` at the task root or reviewer worktree root

Do not delete task directories blindly. Read `WORKSPACE.md`, run
`scripts/pr/agent-task-workspace.sh status <task-dir>`, and use the guarded
cleanup helper only after the maintainer explicitly asks for reviewer cleanup.
Producer deletion or archival is a later separate decision. If local PR branch
deletion is blocked because `producer/` still has that branch checked out, defer
branch deletion rather than detaching, renaming, or deleting producer.
