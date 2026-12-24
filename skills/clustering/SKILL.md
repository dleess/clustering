---
name: clustering
description: Use when the user mentions cluster/clustering, 클러스터, 크러스트, group/grouping, 그룹핑, 그룹 of fitted residues or datasets, or when multi-residue fitting output must be judged for how many clusters share global parameters — e.g. global-vs-individual model comparison tables (chi2, AICc, dAICc, z), jackknife validation, relaxation-dispersion sk-run logs — to decide between 1-global, K-global, and individual models.
---

# Counting Residue Clusters in Global Fits

## Overview

Given a program that fits N residues with shared **global parameters** (example:
kex, pB — but always ask/confirm which parameters are global for this model) plus
per-residue locals, decide how many clusters K of residues each share one set of
global parameters. Output: K, cluster membership, per-cluster global values.

**Core principle:** least-squares global fitting is NOT robust — one divergent
residue drags the shared parameters, so ALL residues flip to `better=individual`.
Binary flags hide the cause; magnitudes (reduced chi², chi2_glob ranking) survive.

## Setup — establish before running anything

When this skill is invoked, FIRST establish the three items below. If the prompt or
config already names the fit command and the global parameters, or the session is
non-interactive (e.g. `claude -p`, `codex exec`), use those values and do not ask.
Otherwise ask the user one question round, skipping any item already stated:

1. **Which fit program?** Exact command (e.g. `sk-run run.conf`), config/data
   location, and how to toggle residues on/off in the config.
2. **Which parameters are global?** Names of the shared parameter(s); the
   **primary** one (first listed, e.g. kex) is used for z-scores and clustering.
3. **Is the `jev` MCP server available?** Check your tool list for `jev_ask`.
   If absent, tell the user once that the final cross-check (Execution step 6)
   will be skipped and how to enable it: `claude mcp add jev -s user -e
   TYPESAFE_API_KEY=<key> -- npx -y jev-mcp` (Claude Code) or an
   `[mcp_servers.jev]` block in `~/.codex/config.toml` (Codex; see README).
   Do not block on it. If `jev_ask` IS available, Execution step 6 is required before you report K.

Then locate in the program's output: global chi², parameter count k, total data points n, per-residue
   `chi2_glob`/`chi2_indiv`/`dAICc`/`z`, jackknife block, per-residue individual
   fit values of the global parameters.

## Decision procedure — stop at the first step that resolves

**Step 1 — reduced chi² gate (do this FIRST, before reading any verdict).**
Compute `red_chi2 = chi2_global / (n − k)` for the full global fit.
If `red_chi2 ≤ 1`: **K = 1, done.** The global model already fits within noise;
any split is overfitting. Do NOT run more fits, do NOT weigh per-residue
`better=individual` flags, dAICc, or z against this — they are noise-chasing here.

**Step 2 — whole-dataset verdict.** If `Preferred model: global` AND jackknife
relative SE is small (≲ a few %) with no `*` influential flags: **K = 1, done.**

**Step 3 — outlier diagnosis (single or few individuals).**
If verdict is individual or jackknife rel SE is large (≳ 15–20%):
- Rank residues by `chi2_glob` **descending**. True individuals cluster at the
  top with a visible gap; this ranking survives even heavy contamination, while
  the `better` column and the jackknife `*` flag do not (one strong outlier
  inflates jackknife SE and masks its own flag). `z` is a secondary signal.
- Turn the top residue(s) `off`, refit. Restored = verdict returns to global,
  all remaining `better=global`, jackknife rel SE drops to ≲ 3%.
- If restored: **answer = 1 main cluster + the excluded residues as
  individuals.** Report both.

**Step 4 — K-group structure (exclusion does not restore).**
If the individual-fit values of the primary global parameter form value groups
(sort them; split at gaps ≫ within-group spread):
- Build one config per hypothesized group (only that group `on`), fit each.
- Each group must internally pass: all `better=global`, small jackknife rel SE.
- **Structure selection:** compare total AICc of 1-global vs K-global vs
  individual, `AICc = chi2 + 2k + 2k(k+1)/(n−k−1)`, where for K-global
  chi2 = Σ group chi², k = Σ group k, and **n = TOTAL data points in every
  hypothesis** (same data, same n — never per-group n). Lowest AICc wins → that
  is K. Try K = 2, 3… only while AICc keeps dropping.

## Execution — orchestrator + parallel computation agents

The procedure needs several fit runs (Step 3 exclusion refits, Step 4 group
fits). Fits run in computation agents, dispatched in parallel.

**Claude contract:** orchestration runs in the current session; do not spawn an
orchestrator. Dispatch one Agent tool call per config with `model: "haiku"`, all
in a single message, each with its full assigned-config contract in the prompt.
Agents may start in the background: after dispatch, wait until every agent has returned its result before any synthesis, and never end the turn while an agent
is still outstanding. While the Agent tool is available, do not run the fits
yourself (no shell loops, no backgrounded fits). If the Agent tool is
unavailable, run the fits yourself as parallel shell jobs and say so in the report.

**Codex contract:** orchestration runs on `gpt-6.1-sol`. If the active agent is
not already that model, create exactly one orchestration agent with
`model: "gpt-6.1-sol"` and `fork_turns: "none"`, passing the complete task and
skill context; that agent owns the workflow below and must not create another
orchestrator. Every parallel computation agent must be created with
`model: "gpt-6-luna"` and `fork_turns: "none"`, with its full assigned-config
contract in the prompt.

On other runtimes, use the available agent mechanism.

The orchestrator then:

1. Run the initial full global fit yourself as `fit-full.log` (this one is
   sequential — everything depends on it; it is the only fit the orchestrator
   runs directly) and form your hypotheses from its output.
2. List every config the current step needs (all exclusion variants, all group
   configs, extra K hypotheses). Dispatch **one computation agent per config,
   all in a single message** so they run in parallel.
3. Each computation agent's contract: it is given the fit command, the absolute
   base config path, and the residue flags to set. It copies the base config to
   `<stem>.conf`, toggles the assigned residue flags, runs the fit command, and
   writes the output to `fit-<stem>.log` in the scenario dir. Both files are kept
   (jev_state reads the logs). Stems: `full`, `ex<excluded residues>`,
   `o<residue>` for single-residue fits, `g<letter>` for groups. It parses the output (prefer labelled JSON
   blocks like `##### model_comparison` / `##### jackknife` over the human
   table), and return ONLY compact JSON:
   `{config, log, residues_on, global: {chi2, k, n}, individual: {chi2, k},
   verdict, per_residue: [{resId, chi2_glob, chi2_indiv, dAICc, z, better}],
   jackknife: {value, rel_se_pct, influential}, global_params: {...}}`
   where `log` is the `fit-<stem>.log` path it wrote.
4. Synthesis (orchestrator only): collect the JSON results, verify each group
   passes internally, compute total AICc per hypothesis with **total n**,
   decide K, and report. Computation agents never draw conclusions about K.
5. Results that spawn new hypotheses (a group fails internally, a new gap
   appears) start another parallel wave. Waves are sequential; runs within a
   wave are parallel.
6. **jev cross-check (required when `jev_ask` is available; skip only when it is absent).**
   Build the state from the logs and ask jev the fixed question set:
   `python3 <skill-dir>/scripts/jev_state.py fit-full.log [--groups fit-gA.log fit-gB.log ...]` where `<skill-dir>` is the directory containing this SKILL.md (use its absolute path; the fits run in the scenario dir)
   → `jev_ask(state=<that JSON>, questions=<skill-dir>/references/jev-questions.json "questions">)`.
   Prepend the file's `_rules` text to every question (replace `<_rules>`).
   Read it as a gate, not an oracle: if `structure` differs from your K or any
   answer is `review`/`abstain`, re-examine the numbers against the decision
   procedure (usually a missing group refit, per-group n in the AICc, or a
   group with red χ² ≤ 1 being split) and only then report. Never let a jev
   `act` override a failed red χ² gate or a failed group refit. The script exits 2 with a `jev_state:` message when `--groups` logs do not partition the full fit (disjoint, all residues, same total n, at least two logs), a log is unreadable, or a log holds more than one fit (write each run with `>`, never `>>`) - fix the inputs, never hand-build the state; undefined numbers appear as null.
   - K-group hypothesis: `--groups` one group-fit log per group.
   - One main cluster + individuals (Step 3): `--groups` the exclusion-refit log plus one single-residue fit log per excluded residue (run those single-residue fits in the same wave as the exclusion refit); the hypothesis key then reads `K<shared>_plus_individuals_global` and lists `shared_groups` and `individuals`.
   - Several K hypotheses: repeat `--groups` in one call, one set per hypothesis, e.g. `fit-full.log --groups fit-gA.log fit-gB.log --groups fit-gA.log fit-gB.log fit-gC.log`; each set is one hypothesis in the same state.
   - The script adds a `derived` object (red chi2 and small-SE gate flags, per-hypothesis validity and delta AICc, `selected`, `needs_more_fits`). Pass jev the state unchanged, including `derived`; do not recompute these numbers yourself.
   - The `jev_ask` call itself: `state` is the script's JSON object pasted inline (never a file path or `@file`), and `questions` is the full 4-item `questions` array from the file with `<_rules>` replaced by `_rules` in each `question` (never empty, never a subset).
   Never skip this step because the numbers already look decisive; the final report must quote jev's `structure` answer.
7. **Stop rule.** Report K when `derived.needs_more_fits` is false and jev answers no to both `split_further` and `more_fits_needed`. Otherwise run the next wave the `derived` values and jev answers imply (step 5).

## Quick reference

| Signal | Reading |
|---|---|
| `red_chi2(global) ≤ 1` | K=1, stop — everything else is overfitting noise |
| `delta AICc (indiv − glob) > 0` | global preferred |
| per-residue `dAICc < 0` | that residue prefers individual (unreliable when fit is contaminated) |
| `\|z(primary)\| > 2` | outlier candidate vs leave-one-out consensus |
| jackknife rel SE large | unstable global — heterogeneity, go to Step 3 |
| `chi2_glob` ranking gap | contamination-proof pinpoint of individuals |

## Common mistakes

- Skipping Step 1 and arguing AICc/Bonferroni instead — wasted runs; red_chi2 ≤ 1 already decides.
- Counting `better=individual` residues as the cluster count.
- Using per-group n in the K-global AICc — n is the total, identical across hypotheses.
- Trusting the jackknife `*` flag with a single strong outlier present (it masks itself; breakdown point = 1).
- Reporting K without per-cluster refit evidence (Step 4 group fits must each pass internally).
- Skipping the jev cross-check when `jev_ask` is available.
- Synthesizing before every computation agent has returned.
