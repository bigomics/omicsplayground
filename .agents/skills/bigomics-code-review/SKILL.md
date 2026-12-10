---
name: bigomics-code-review
description: "BigOmics code review for pull requests, branches, or local diffs. Use before opening or updating a PR, when asked to review a PR/diff, or after substantial code/config changes. Reviews changed lines for correctness, security, BigOmics architecture conventions, generated-file drift risks, stale AGENTS.md docs, missing tests, and maintainability issues. Report-only: do not edit files, commit, or post to GitHub."
---

# BigOmics Code Review

Provide a focused code review for the given pull request, branch, or local diff.
Prioritize findings that could block a PR: correctness bugs, security risks,
data loss, broken runtime behavior, stale contracts, and missing tests needed to
cover changed behavior. Keep optional cleanups separate.

## Resolve The Diff

Pick the source from the user request:

- **GitHub PR**: use `gh pr view <n> --json number,title,files,baseRefName` and
  `gh pr diff <n>` read-only.
- **Local working tree**: default when no PR is named. Review the union of:
  `git diff`, `git diff --cached`, and
  `git ls-files --others --exclude-standard`.
- **Branch**: if the local tree is clean or the user asks for the branch,
  review `git diff origin/devel...HEAD`. Agent work targets `devel`, and CI
  tests the merge result: if the branch is behind, merge or rebase onto
  `origin/devel` first. If `devel` is stale or unavailable, say what source was
  used.

Read enough surrounding code and the nearest relevant `AGENTS.md` files to
judge each changed line in context. Anchor every finding to a changed line.

## Review Angles

Run these angles every time. Use parallel subagents if the harness provides
them; otherwise do one thorough sequential pass.

- **Correctness**: logic errors, edge cases, bad defaults, races, broken
  control flow, bad paths, or data loss.
- **Security**: always review auth, secrets, injection, path traversal, SSRF,
  unsafe deserialization, secret exposure in logs, and privilege widening.
- **BigOmics architecture**: check the repo-specific conventions and
  invariants documented in the governing `AGENTS.md`.
- **Output compatibility**: when the diff replaces a library, engine, or
  default that produces user-visible numbers, columns, or plots, list what was
  supposed to stay identical (column names, result slots, sign, ordering,
  meaning of a score) and check each against the diff. Flag any changed default
  output, any silently dropped rows or series, and any new `NA` a consumer
  renders.
- **Tests and verification**: flag missing tests when changed behavior needs
  coverage. Flag a changed file whose hand-kept partner did not change in the
  same diff.
- **Reuse and simplification**: point to existing helpers, patterns, scripts,
  or package conventions instead of suggesting generic rewrites.
- **Efficiency**: avoidable copies of large objects, repeated expensive
  computation, or needless re-fitting.
- **Layering**: logic in the wrong area — data manipulation in a plotting
  function, app-facing formatting in a low-level helper.
- **AGENTS.md freshness**: if the diff changes a documented command, exported
  function, dependency, generated artifact, or convention, check whether the
  governing `AGENTS.md` should be updated.

## Filtering

Drop pure style nits, formatting that tooling handles, pre-existing issues
outside changed lines, and speculative rewrites. Keep plausible high-impact
issues even if they need verification; label them `(low confidence)` and say
what to check.

Do not run builds, or the full test suite, as part of this review. Those are
covered by the project's test commands and CI. You may inspect existing test
files to decide whether coverage is missing.

## Report Format

Write the report in chat only:

```markdown
### Code review - <source> (<N> files)

<one-line summary of what changed>

Bugs (<count>):
1. <description> - `path/to/file.ext:123`
   <why it is wrong and a concrete fix>

Security (<count>):
1. <description> - `path/to/file.ext:123`
   <risk and concrete fix or verification>

Cleanups (<count>):
1. [reuse|simplification|efficiency|altitude|docs|tests] <description> - `path/to/file.ext:123`
   <concrete suggestion>
```

If a bucket is empty, say `Bugs: none` or `Security: none`. If there are no
findings, say:

```markdown
### Code review - <source> (<N> files)

No bugs, security issues, or cleanups worth flagging. Reviewed <files>.
```

## Guardrails

- Report only. Do not edit files, run auto-fixes, stage, commit, push, or post
  review comments to GitHub.
- Findings must be about changed lines or directly required follow-up from
  changed lines.
- Treat Bugs and Security findings as PR blockers. Treat Cleanups as optional
  unless they cover missing required tests, stale docs, generated-file drift,
  or a clear architecture violation.