# Working with Claude on TCAF — session guide

How the project memory works, how to start and end a working session, and what to do when
something looks wrong. Read this when you come back after a gap and don't remember how the pieces
fit together.

---

## The idea in one paragraph

Claude remembers nothing between sessions. Everything it needs to pick up where you left off is
kept in **files that load automatically at the start of every session**: a short-term state file,
a long-term roadmap, a decision log and a conventions file. Two commands keep those files current:
`/catchup` when you start and `/handoff` when you stop. The `tcaf-tutor` agent is the tutor
persona that uses them — but the files load with or without it, so nothing depends on the agent.

---

## Quick start

```bash
cd ~/arnab_workspace/TCAF
claude --agent tcaf-tutor        # or plain `claude` — the context loads either way
```

Then, inside the session:

| When | Type | What happens |
|---|---|---|
| First thing | `/catchup` | Reads `STATE.md`, compares it with git, and tells you in ≤ 12 lines where you are, what changed since last time, which threads are open, and the next step. Then asks what you want to do. |
| While working | normal conversation | "check" triggers a full review: build, link and run on both compilers, plus a numerical probe |
| Before you stop | `/handoff` | Rewrites `STATE.md`, updates roadmap status and the decision log, shows you what changed, and reminds you about uncommitted work |

That's the entire routine. **The memory is only as current as the last `/handoff`.**

---

## What lives where

| File | Holds | Loaded | Updated by |
|---|---|---|---|
| `CLAUDE.md` | Working agreement: role, hard rules, phase table, debugging protocol | Every session | You, rarely |
| `.claude/context/STATE.md` | **Short-term:** current item, what's done and how it was verified, open threads, next steps | Every session | `/handoff` · hand edits are fine |
| `.claude/context/ROADMAP.md` | **Long-term:** destination, phase and subphase gates with status, checkpoints, branching model, reading map | Every session | `/handoff` (status columns) |
| `.claude/context/DECISIONS.md` | Every settled decision and why — **append-only** | Every session | `/handoff` appends |
| `.claude/context/CONVENTIONS.md` | Code style, what a review does, teaching style, session protocol | Every session | Rarely |
| `.claude/context/PLAN.md` | The full original plan, reconstructed 2026-09-24 | On demand only | Never — it's an archive |
| `.claude/agents/tcaf-tutor.md` | The tutor persona | `--agent tcaf-tutor` | Rarely |
| `.claude/skills/catchup/SKILL.md` | The `/catchup` procedure | When invoked | Rarely |
| `.claude/skills/handoff/SKILL.md` | The `/handoff` procedure | When invoked | Rarely |
| `~/.claude/projects/-Users-arnabdeb-arnab-workspace-TCAF/memory/` | Claude's notes about you and your preferences; points at the context files | Every session (index only) | Claude |
| `Simulation/README.md` | Build instructions and the Phase 0 algorithm diagrams | In git | You / Claude |

The four context files reach every session because the end of `CLAUDE.md` imports them:

```
@.claude/context/STATE.md
@.claude/context/ROADMAP.md
@.claude/context/DECISIONS.md
@.claude/context/CONVENTIONS.md
```

**One fact, one place.** If `STATE.md` and the code disagree, the code wins — then fix `STATE.md`.

---

## The agent

`claude --agent tcaf-tutor` starts the session *as* the tutor. Compared with a plain session it:

- runs `/catchup` on its own when you open with a greeting or "where were we";
- offers `/handoff` when you say you're stopping or a checkpoint passes;
- restates the non-negotiables (never write solver physics, phase discipline, verify by running)
  inside its own prompt, so they hold even if the imports fail to load.

**To make it the default** for every session in this repo, add one key to
`.claude/settings.local.json`:

```json
{
  "outputStyle": "Learning",
  "agent": "tcaf-tutor"
}
```

`claude --agent <name>` on the command line still overrides it for one session.

---

## Continue an old conversation, or start fresh?

| Situation | Do |
|---|---|
| Same day, picking straight back up | `claude -c` continues the most recent conversation; `/resume` picks an older one |
| After a gap of days or more | Start a **new** session and run `/catchup`. An old conversation carries stale assumptions; the files carry the current ones. |

Both are safe — the context files load either way.

---

## Habits that keep it working

1. **`/handoff` every time you stop**, even after twenty minutes. Skipping it is the one way to
   lose work.
2. **Say it out loud when you park something** — "hold this", "we'll discuss later". Those go into
   `STATE.md`'s open threads the same session. (The `ncells_` → `nentries_` question was parked
   like this, and survived a month only because it was written down.)
3. **Commit at every verified step.** `/handoff` reminds you but never commits on its own.
4. **Never keep anything important in `~/.claude/plans/`.** That folder is shared across all
   your projects and gets overwritten — the approved plan for this project was lost there.
5. **Changing your mind is fine** — say so, and `/handoff` appends a new, dated decision that
   supersedes the old one. The old reasoning stays visible, crossed out, so you can see why it
   changed.
6. **Edit any context file by hand** whenever you like. They're plain Markdown.

---

## Troubleshooting

| Symptom | Check | Fix |
|---|---|---|
| Claude doesn't know where we are | Run `/memory` — are the four context files listed under `CLAUDE.md`? | If not, the import block at the end of `CLAUDE.md` is missing — restore it (shown above) |
| `/catchup` or `/handoff` not recognised | `ls .claude/skills/*/SKILL.md` | Skills load at startup — restart the session |
| `--agent tcaf-tutor` not found | `ls .claude/agents/` | The agent name is the `name:` field in the file's frontmatter |
| `STATE.md` is out of date | `/catchup` reports "drift" | Tell Claude what's actually true, then `/handoff` |
| Claude re-explains something already covered | Is it marked "already given" in `STATE.md`? | Tell it so; `/handoff` will record it |
| `.claude/context/` is missing (fresh clone, other machine) | These files are gitignored | Copy `.claude/` and `CLAUDE.md` over from the original machine, or version them (next section) |

### Check that a fresh session really receives the context

```bash
claude -p "Do NOT use tools. From context only: which subphase and item are we on?"
```

It should answer straight from `STATE.md` without reading any files. This check was run when the
setup was built (2026-09-24), both with and without `--agent tcaf-tutor`.

---

## Backing it up

`CLAUDE.md` and everything under `.claude/context/`, `.claude/agents/` and `.claude/skills/` are
**local only** — gitignored, so a disk failure or a second machine loses them.

To version them, delete these lines from `.gitignore`:

```
CLAUDE.md
.claude/context/
.claude/agents/
.claude/skills/
```

The trade-off: they contain tutoring notes about how you work. If the GitHub repo is public,
those become public too.

---

## Cheat sheet

**Build and run**

```bash
cd Simulation
cmake --preset clang && cmake --build --preset clang     # also: gcc, clang-release, gcc-release
ctest --preset clang
./build/clang/apps/sod_shock
```

**Branching** — one branch per phase and one per subphase, cut from its phase branch
(`phase-0`, `phase-0.1`, …). A subphase merges into its phase with `--no-ff` **only when its gate
has been shown numerically**; the phase merges to `main` at the phase gate. Full detail in
`ROADMAP.md`.

**Where the plan and phases are** — `ROADMAP.md` for the current picture, `PLAN.md` for the full
original reasoning. The plan numbers phases differently from `CLAUDE.md`'s table; `ROADMAP.md`
maps one onto the other.
