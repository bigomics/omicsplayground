# omicsplayground — agent orientation

> The OmicsPlayground Shiny app (front-end). Agent work targets the **`devel`**
> branch.

## PR review gate

Before opening or updating a PR, review the diff yourself against every angle
below. Treat Bugs and Security findings as blockers, fix the valid ones, then
repeat the review once more on the final commit. Cleanups are optional unless
they identify a missing required test, a stale doc, drift, or a clear
architecture violation. The full BigOmics review skill, with its report format,
is in `.agents/skills/bigomics-code-review/SKILL.md`; harnesses that discover
that directory should run it. The angles are repeated here because not every
agent reads that directory.

Review `git diff origin/devel...HEAD` (merge or rebase onto `origin/devel`
first, because CI tests the merge result).

- **Correctness**: logic errors, edge cases, bad defaults, races, broken
  control flow, bad paths, or data loss.
- **Security**: auth, secrets, injection, path traversal, SSRF, unsafe
  deserialization, secret exposure in logs, privilege widening.
- **Output compatibility**: when the diff replaces a library, engine, or
  default that produces user-visible numbers, columns, or plots, list what must
  stay identical (column names, result slots, sign, ordering, meaning of a
  score) and check each against the diff. Flag changed default output, silently
  dropped rows or series, and any new `NA` a consumer renders.
- **Tests and verification**: flag missing tests when changed behavior needs
  coverage, and a changed file whose hand-kept partner did not change.
- **Reuse, efficiency, layering**: prefer existing helpers over rewrites; flag
  avoidable copies, repeated work, or logic in the wrong area.
- **AGENTS.md freshness**: if the diff changes a documented command, exported
  function, dependency, generated artifact, or convention, update this file.

Write the outcome in the PR description: what changed, the checks actually run,
and what must stay identical.

## Review loop termination & recommendation

The automated review loop is capped at 3 rounds so it cannot spin without human
input. The cap applies only to **automatic follow-up** rounds; a round that
follows a human comment is human-requested and always runs. The loop ends when
the cap is hit without human interjection, or the findings converge (no new
actionable findings).

At that point Yoda posts a single final **recommendation** comment on the PR —
Yoda's closing judgment on the work, not an approval. It uses a 3-level scale:

- ✅ Recommend merge — no blocking findings; safe to merge.
- ⚠️ Recommend with caveats — mergeable, but the open items below need attention.
- ❌ Not ready — blocking findings remain; do not merge.

For ⚠️ and ❌, list the open items under the scale line: icon + `file:line` +
one-sentence reason. No new findings after it.

The recommendation is not a formal approval. Final approval and merge stay
human-gated: a person reads the recommendation and decides.

Yoda also manages the `bot-reviewed` label via `gh` as a visual signal, not an
approval: applied when the recommendation is ✅, removed otherwise. The
recommendation comment stays the authoritative record.

## Conventions

- **Agent docs.** `AGENTS.md` is the canonical agent context file. Where a
  folder also needs `CLAUDE.md`, make it a relative symlink to `AGENTS.md`.
  Personal docs use the `*.local.md` suffix and are gitignored.
- **Commit messages.** Conventional style: `type: imperative title` under 72
  characters (types: `fix`, `feat`, `refactor`, `test`, `docs`, `chore`,
  `perf`, `infra`); body at most 3 bullets, and only when the "why" is not
  obvious from the title. Never stage local tooling config
  (`.agents/settings.local.json`) or plaintext `*.env` files.
- **Branch and worktree hygiene.** A branch exists to land one PR. When that
  PR is merged, closed, or abandoned, delete the branch and remove its
  worktree with `git worktree remove <path>` — never raw `rm`, which leaves
  Git metadata behind. Run `git worktree prune` periodically to drop stale
  registrations; never delete an active or dirty worktree just to reclaim
  space.

## OmicsBoardUI layout

When placing a `bslib::layout_columns` directly inside `OmicsBoardUI` (as the board's content row), the inner `layout_columns` **must** have an explicit `height = "100%"`. Without it, the fill chain breaks and the board collapses to content height instead of filling the browser window.

This applies to all boards, including Across Datasets, Qsee/Bsee, etc.