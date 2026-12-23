---
name: geos-git-workflow
description: >-
  Git workflow for GEOS: branch names, conventional-commit PR titles, the fork (behzaadh/GEOS) and upstream
  (GEOS-DEV/GEOS), syncing develop, submodules and their CI sync check, PR labels and CODEOWNERS.
  Use when you branch, sync the fork with upstream, update or change a submodule, commit, or prepare a PR.
---

# Git workflow

Depth: `src/docs/sphinx/developerGuide/Contributing/GitWorkflow.rst`.

## Rules for agents
- Run git write commands (commit, branch, merge, rebase, push, submodule update, fetch into remotes) only when the
  user asks. Read-only commands (`status`, `log`, `diff`, `submodule status`) are fine.
- Never push to `GEOS-DEV/GEOS`; the developer opens upstream PRs. Pushing goes to `origin` (the fork) only on request.
- Never stage, stash, reset or commit the developer's staged/uncommitted work (`AGENTS.md`).

## Branches
| Kind | Name | Base / target |
|---|---|---|
| feature | `feature/<developer>/<description>` (or `feature/<description>` if shared) | `develop` |
| bugfix | `bugfix/<developer>/<description>` | `develop` |
| hotfix | `hotfix/<description>` | `release` |
| release candidate | `release_<major>.<minor>.x` | `develop` -> `release` |

Upstream merges are mostly squash merges, so `develop` is linear and a branch off a squashed branch needs
`git rebase --onto <new-base> <old-fork-point>`.

## Commit and PR titles
PR titles must follow conventional commits; the squash commit becomes `<type>: <summary> (#<PR>)`
(`git log` on `develop`: ~295 of the last 300 end in `(#NNNN)`). Types: `feat`, `fix`, `docs`, `style`, `refactor`,
`perf`, `test`, `build` (e.g. `build(deps): ...`), `ci`, `chore`, `revert`. Use them for local commits too:
```text
fix: compute flow statistics on surface element regions
```
Link issues with `resolves #<issue>` in the PR description or a commit message.

## Fork and upstream
No `upstream` remote is configured. To add and sync (only on request):
```bash
git remote add upstream https://github.com/GEOS-DEV/GEOS.git
git fetch upstream
git switch develop && git merge --ff-only upstream/develop   # fails if local develop has own commits (true here): ask
git submodule update --init --recursive
git push origin develop                                      # the fork; only when asked
```
Submodule URLs in `.gitmodules` are relative (`../../GEOS-DEV/LvArray.git`) and resolve to GEOS-DEV/LLNL on GitHub
from the fork as well.

## Submodules
| Path | Repo | Main branch |
|---|---|---|
| `src/cmake/blt` | LLNL/blt | develop (excluded from the sync check) |
| `src/coreComponents/LvArray` | GEOS-DEV/LvArray | develop (pinned commit must be in its history) |
| `src/coreComponents/fileIO/coupling/hdf5_interface` | GEOS-DEV/hdf5_interface | master |
| `src/coreComponents/constitutive/HPCReact` | GEOS-DEV/HPCReact | main |

```bash
git submodule status                          # read-only: pinned commits ("+" = checkout differs from the pin)
git submodule update --recursive              # after switching branches or pulling (on request)
```
- CI job `are_submodules_in_sync` runs `scripts/test_submodule_updated.sh`: the pinned hash must equal the
  submodule's main branch head. Do not run that script locally without asking: it runs `git submodule update --init`
  and `git lfs uninstall` / `git lfs install`, which rewrite the user's git-lfs configuration.
- Changing a submodule: branch inside it from its main branch, PR in the submodule repo first, then bump the pin in
  GEOS once that is merged (`GitWorkflow.rst`, "Resolving Submodule Changes").

## Pull requests (GEOS-DEV/GEOS)
- Open as draft; CI does not run on drafts and needs an assignee (skill `geos-ci`).
- Labels: `new`, plus type/priority/effort; `flag: ready for review` when ready; `ci: run device builds` for GPU jobs.
- No PR template in `.github/` (only `ISSUE_TEMPLATE/`). Reviewers come from `.github/CODEOWNERS`
  (per-folder owners for `src/coreComponents/*`, `inputFiles/*`, `src/docs`, `.github/`).
- Rebaselining: change `.integrated_tests.yaml` together with a `BASELINE_NOTES.md` entry (skill `geos-integrated-tests`).
- Before pushing: skill `geos-style`, then `geos-verify`.

## This machine
- Checkout `/home/bhos/LearningCode/GEOS`, branch `develop`, `origin` = `https://github.com/behzaadh/GEOS.git`.
- Staged developer changes: `host-configs/DTU.cmake`, `host-configs/DTU_d.cmake`,
  `src/cmake/thirdparty/SetupGeosxThirdParty.cmake`. Leave them alone; exclude them from any commit you are asked to make.
- Local `develop` = `origin/develop` has 2 fork-only commits (Thermal K-value, thermal poromechanics) and is behind
  upstream (GitHub compare API, 2026-12-17: diverged, 2 ahead / 4 behind): the `--ff-only` sync fails; ask how to sync.
- `gh` is not authenticated here.
- Verified here: `git remote -v`, `git log`, `git submodule status`, `.gitmodules`, `.github/` listing. Not run here:
  any git write command, `test_submodule_updated.sh`.
