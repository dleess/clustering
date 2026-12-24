# HANDOFF: `clustering` skill — residue-cluster counting for global fits (built & validated)

**Written:** 2026-08-07 · **Updated:** 2026-09-20 (jev cross-check step) · **Working dir:** repo root (clone of github.com/dleess/clustering; renamed from `.../globalfit` on 2026-08-07) · git repo root moved from `$HOME` into this folder on 2026-08-08; the skill now lives here as a plugin (`skills/clustering/SKILL.md`)

## Goal
A Claude Code skill that, given a program fitting multi-residue data with shared
global parameters (user-specifiable; example kex, pB), decides how many clusters
K of residues share global parameters. Acceptance test (set via `/goal`): generate
1/2/3/4-cluster synthetic data with the sherekhan program and the skill must find
the right K each time. **This was met 4/4 — goal complete, no work is pending.**

## Status
100% done. Skill deployed and validated. This handoff exists only so a fresh
agent can pick up follow-on work (new scenarios, skill refinements).

2026-08-08 addendum — per-runtime model contracts (PR #6, merged):
- SKILL.md Execution section now pins models per runtime: **Codex** orchestration
  on `gpt-5.6-sol`, parallel computation agents on `gpt-5.6-luna` (both
  `fork_turns: "none"`); **Claude** orchestration on `fable`, computation agents
  on `haiku`. Other runtimes fall back to whatever agent mechanism exists.
- Both contracts verified with REAL end-to-end clustering runs on regenerated
  sherekhan demo scenarios (`demo/multi/make_multi.py`, seed 2025):
  - Claude (this session): g3 → K=3 exact, memberships {R1,R2|R3,R4|R5,R6},
    kex 410.8/1022.0/2529.0 vs truth 400/1000/2500. Orchestrator = active fable
    agent (no extra orchestrator spawned, per contract), 4 computation agents
    spawned with `model: "haiku"` in one message.
  - Codex (`codex exec`): g2 → K=2 exact, R1–R3|R4–R6, kex 600.7/1825.0 vs
    truth 600/1800. Session rollouts (`~/.codex/sessions/2026/08/08/`) show the
    orchestration agent on `gpt-5.6-sol` and 4 computation agents on
    `gpt-5.6-luna`, spawns with `fork_turns: "none"`.
- Plugin installed locally on both runtimes from this repo directory:
  Claude `claude plugin install clustering@clustering` (marketplace source =
  this dir), Codex `codex plugin marketplace add <this dir>` +
  `codex plugin add clustering@clustering`.

2026-09-20 addendum — jev cross-check (SKILL.md Execution step 6):
- jev (TypeSafe "System One" judgment model, MCP server `jev` configured in
  both `~/.claude.json` and `~/.codex/config.toml`) is used as a gate on the
  orchestrator's K before reporting. `scripts/jev_state.py fit-full.log
  [--groups fit-gA.log ...]` parses the `##### model_comparison` /
  `##### jackknife` blocks into a compact state (red χ², jackknife rel SE,
  chi2_glob-descending ranking, K-global total AICc with **total n**);
  `references/jev-questions.json` holds the 4 questions and the `_rules` text
  that must be prepended to each.
- Validated on the autoimprove harness fixtures (`~/.claude/autoimprove-clustering/`,
  answers in `answers/*.json`): t1 K=1 (none 1.00 / K1 0.92), h5 K=1 with red χ²
  1.06 (none 0.93 / K1 0.96), h1 K=3 trap where K=4 AICc is 0.11 lower
  (K3 0.85, "split C justified" 0.21), t3 K=2 with real parsed logs
  (strong 0.87 / K2 0.93, all `act`).
- Lessons: jev only sees the `question` text, so every rule goes there; score
  levels must describe one axis each (mixing "AICc gain small" with "group
  red χ² ≤ 1" in one level split the distribution); hand-built states without
  the chi2_glob ranking and the hypotheses AICc table left t3 at `review`.
- No HTTP client was written — both runtimes already have the MCP server.

2026-10-22 addendum - jev_state hardening (v0.2.0):
- `scripts/jev_state.py` now emits `null` for every undefined number (no traceback on null z_kex/aicc/delta_aicc/kex or n-k-1<=0).
- `jackknife.influential` is computed from `delta_kex` and `se` (abs(delta_kex) > 2*se, se > 0), matching sk_run.py's `*` flag; it was always [] before because sk_run.py never emits that key.
- Logs sharing a basename are keyed by path; an exact duplicate input is rejected.
- `--groups` must partition the full fit (disjoint residues, union == full residues, sum of group n == full n); otherwise exit 2.
- Errors print one `jev_state: <reason>` line to stderr and exit 2; `--help` exits 0.
- SKILL.md step 6 resolves `scripts/jev_state.py` and `references/jev-questions.json` from `<skill-dir>`; root `AGENTS.md` added; both manifests at 0.2.0.
- kbsi bundles a byte-identical copy of the pre-0.2.0 script at `packages/omo-senpi/skills/nmr/scripts/clustering/jev_state.py`; it should be re-synced to this version.

## What worked
- Skill file (historical path; current file is `skills/clustering/SKILL.md`): `~/.claude/skills/clustering/SKILL.md` (frontmatter `name: clustering`; dir was `counting-residue-clusters` before rename on 2026-08-07). **[still applied]**
- Decision procedure encoded (from user's manual §6–8, sherekhan `MANUAL.en.md` covers the same ground):
  1. reduced chi² gate: `chi2_global/(n−k) ≤ 1` → K=1, stop, no more runs;
  2. whole-dataset AICc verdict + jackknife rel SE small → K=1;
  3. `chi2_glob` descending ranking to pinpoint individual outliers (survives contamination; jackknife `*` flag self-masks), exclude → refit → check restoration;
  4. K-group hypotheses from gaps in individual-fit primary-param values → per-group fits → total-AICc structure selection with **n = total data points in every hypothesis**.
- Orchestration section (added at user request): orchestrator runs initial full fit sequentially, dispatches one computation agent per config **in a single message** (parallel waves), agents return compact JSON only, orchestrator alone synthesizes. **[still applied]**
- Validation vs sherekhan: generator `scratchpad/make_goal_scenarios.py` (see paths below) built scenarios c1–c4 (seed 4242, 6–8 residues, 2 fields, Matrix model, pB=0.1, 1% noise). Four independent test agents each got only the skill + scenario dir; results: c1 K=1 ✓ (Step-1 gate, red χ²=0.883), c2 K=2 ✓ (kex 607/1807, truth 600/1800), c3 K=3 ✓ (387/972/2513, truth 400/1000/2500), c4 K=4 ✓ (382/888/1587/2837, truth 400/900/1600/2800). Memberships all exact.
- c3 subtlety: K=4 came within ΔAICc=1.28 of K=3; the test agent correctly broke the tie by applying the red-χ² gate at group level ({R5,R6} group red χ²=0.99 ≤ 1 → don't split). This tiebreak is NOT written in the skill — it emerged from the gate principle. Worked untested-as-text; consider codifying only if a future run fails here.

## What didn't work
- `python`/`python3` at `/opt/homebrew/bin/python3` (3.14.6) has no numpy → sherekhan scripts fail with `ModuleNotFoundError: No module named 'numpy'`. Fixed by venv (below), don't retry bare python3. **[venv still exists]**
- During an earlier mock test, the orchestrating test agent ended its turn while its background computation agents were still running; had to be resumed via SendMessage. Mitigation used in all later tests: instruct test agents to dispatch computation agents with `run_in_background: false`, all calls in one message. This instruction lives in the test prompts, not in the skill.
- `codex exec "<prompt>"` run as a detached background command hangs forever at "Reading additional input from stdin..." — it waits for stdin EOF. Fix: append `< /dev/null`. **[gotcha, will recur]**
- venv needs `matplotlib` too, not just numpy/scipy — `cpmg/model_2state.py` imports it at module level.
- A skill loaded via the Skill tool mid-session can serve a stale cached version (session-start snapshot), even after the file on disk changed. Content on disk was correct; restart the session (or read the file directly) when verifying skill edits.

## Key files & commands
- `skills/clustering/SKILL.md` — the skill (installed via the plugin; the old `~/.claude/skills/clustering` copy is historical). Registered as `/clustering`.
- a clone of github.com/deepnmr/sherekhan (`<sherekhan>`) — fit program repo. `sk_run.py` is the fitter; `demo/multi/make_multi.py` is the generator template mine was adapted from; `MANUAL.en.md` documents the statistics.
- Scratchpad from the 2026-08-07 session is GONE (its `make_goal_scenarios.py` and `goalcheck/c{1..4}` with it). Equivalent scenarios come straight from the repo generator: `<venv>/bin/python <sherekhan>/demo/multi/make_multi.py` writes m1–m4/g2/g3 (data + conf + truth.json) into `demo/multi/<name>/`; move `truth.json` aside before handing a dir to a test agent.
- Run a fit: `cd <scenario dir> && <venv>/bin/python3 <sherekhan>/sk_run.py run.conf` — prints human tables plus strict-JSON blocks `##### model_comparison` and `##### jackknife`; residue toggling via `"residues": [{"name":"R1","flag":"on"|"off"}]` in the JSON conf. c1 run takes <1 s.

## Next steps
1. Nothing required — goal met. If the user wants more hardening, the untested spots are: Step 3 positive case (single-outlier contamination, cf. sherekhan `demo/multi` m1–m4 scenarios) and unequal group sizes / K-group + outlier combined.
2. If scratchpad is gone, recreate: `python3 -m venv venv && venv/bin/pip install numpy scipy matplotlib`, then rerun `make_goal_scenarios.py` (it hardcodes REPO=`<sherekhan>` (historical; set it to your sherekhan clone) and writes relative to its own location).

## Open questions / risks
- The skill's Execution section assumes the runner supports parallel subagents (Claude Code Agent tool); on runtimes without it the skill still works but runs serially — unverified.
- Whether `~/.claude/skills/counting-residue-clusters` → `clustering` rename left any stale references elsewhere: none known, but only the skills dir itself was checked.
- Test-agent success used prompts that named the fit command and config format explicitly; skill relies on its "Setup" section to elicit these in real use — real-data ergonomics unverified.

## 2026-10-22 addendum 2 - refactor + debugging (v0.2.1)

- `jev_state.py` was split into single-purpose functions (`read_block`, `finite_or_none`, `load_fit`, `resolve_keys`, `check_partition`, `hypothesis_entry`, `build_state`, `parse_argv`, `main(argv)`) with named constants `DELTA_KEX_SIGMA` and `OUTPUT_INDENT`. The refactor was verified byte-identical against the baselines from e0a4a7d.
- BUG-A: `global.kex` falls back to `model_comparison` `per_residue[0].kex_global` when the jackknife block is absent (it was null before).
- BUG-B: K-global hypothesis objects gain `shared_groups` and `individuals`. Hypotheses that contain single-residue groups are keyed `K{shared}_plus_individuals_global`; pure K-group hypotheses keep `K{n}_global`. A jev A/B run (structure question, 3 repeats) showed why: with the old `K2_global` key plus the new fields, m1 (one main cluster + R6) was classified K2 (wrong); with the new key it was K1_plus_individuals at confidence 0.77-0.82 (old key without fields: 0.39-0.48). m2 rose from 0.26-0.36 to 0.53-0.56; g3 is unchanged (K3, 0.81-0.85).
- SKILL.md also spells out the `jev_ask` call (inline state, all 4 questions with `_rules` substituted); a fresh g3 run had called it with an empty question list.
- BUG-E: a block on the last line without a trailing newline now parses.
- BUG-C/D: SKILL.md makes the jev cross-check required whenever `jev_ask` is available and gives recipes for K-group, one-main-plus-individuals, and multi-hypothesis state objects. README wording matches.
- Motivation: two fresh end-to-end runs skipped the jev gate that the plugin advertises, so the step is now stated as required.

## 2026-10-22 addendum 3 - derived facts, measured jev wording, execution fixes (v0.2.2)

- W0 baseline (original jev wording on the pre-0.2.2 state, 10 states x 5 reps): mean P(correct structure) 0.664; m3 0.33; m4 0.37; K4 trap 0.50; more_fits_needed 0.555.
- Wording-only change (W1) measured worse: mean 0.652, not all argmax correct. Re-wording alone does not fix the arithmetic gap.
- `jev_state.py` now emits a computed `derived` block (gate, hypothesis validity, delta AICc, selected hypothesis, needs_more_fits). With derived facts the measured mean P(correct structure) rises to about 0.97 (final candidate W-final: 0.976, argmax correct 10/10 on every state).
- Agent probe finding: Claude Agent calls launch asynchronously in the background. In one probe the orchestrator ended its turn with 'I don't have either reply yet', so SKILL.md now requires waiting for every computation agent before synthesis.
- Codex model names are corrected to the documented `gpt-6.1-sol` (orchestration) and `gpt-6-luna` (computation). The 2026-08-08 `gpt-5.6-*` names were unverified and are historical.
- Final numbers (shipped `jev-questions.json` on states built by the shipped `jev_state.py`, 10 states x 10 reps, direct `jev_ask` calls): every structure argmax correct (80/80 answerable rows), mean P(correct structure) 0.973 (k1 1.00, m1 0.98, m2 0.95, m3 0.94, m4 0.93, g2 0.99, g3 1.00, K3-vs-K4 trap 0.99), split_further 0.877, more_fits_needed 0.969 (full-fit-only states: split 0.95, more 0.97). The old wording on the same new states scores 0.811, so both the derived facts and the re-wording contribute.
- Fresh `claude -p --plugin-dir . --model sonnet` runs on m1, m2 and g3 each return the correct K, memberships and individuals. In every run the orchestrator ran only the full fit itself and dispatched every refit as parallel haiku Agent calls in one message, collected all results before synthesis, and called `jev_ask` once with all 4 questions. jev's structure matched the answer at confidence 0.92, 0.94 and 1.0, all with action `act`.
- Measurement harness: a python stdio client for jev-mcp that calls `jev_ask` with the states and the rendered questions and scores P(correct class). Re-run it before any wording change.

## 2026-12-24 addendum 4 - K1 selection and input checks (v0.2.3)

- `derived.selected` ignored `K1_global` once the full-fit gate failed, so a valid split was selected even when its total AICc was higher than K1. `K1_global` now competes whenever a valid split was tested; with no valid split, `selected` stays null and `needs_more_fits` true.
- Measured with direct `jev_ask` calls and unchanged questions, on two constructed states whose K2 split is worse than K1 (delta AICc +4.9 and +25.9), 10 reps each: structure K1 went from 0/20 to 20/20, mean P(K1) from 0.16 to 1.00.
- Output is byte-identical to v0.2.2 on 18 states from real sherekhan fits (m1-m4, g2, g3; full fit alone, a half split, and last residue excluded).
- New `jev_state:` errors with exit 2: more than one fit in a log (the first one was used silently), missing or mistyped fields and non-text logs (tracebacks before), a one-log `--groups` set, and a log named like a reserved state key. A non-positive jackknife kex no longer passes the small-SE gate.
