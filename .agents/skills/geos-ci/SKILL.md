---
name: geos-ci
description: >-
  GEOS GitHub Actions CI: the jobs in .github/workflows/ci_tests.yml and build_and_test.yml, what each checks,
  scripts/ci_build_and_test_in_container.sh, reproducing a job locally in the TPL docker image, and reading runs with gh.
  Use when a CI job failed, you need to know what CI will check before pushing, or you reproduce a CI build locally.
---

# Continuous integration

Workflow `GEOS CI` (`.github/workflows/ci_tests.yml`) runs on PRs (opened/synchronize/reopened), pushes to `develop`
and manual dispatch. Each build job calls the reusable `.github/workflows/build_and_test.yml`, which `docker run`s
`scripts/ci_build_and_test_in_container.sh` in image `<DOCKER_REPOSITORY>:<GEOS_TPL_TAG>` (skill `geos-tpl`).
Depth: `buildGuide/ContinuousIntegration.rst`, `developerGuide/Contributing/UsingDocker.rst`, `WorkInteractivelyOnCI.rst`.

## Jobs
| Job | Checks | Fix locally with |
|---|---|---|
| `is_not_draft_pull_request` | fails on a draft PR (cancels everything else); reads `GEOS_TPL_TAG` | mark PR ready |
| `if_not_unassigned_pull_request` | PR has at least one assignee | assign someone |
| `are_submodules_in_sync` | `scripts/test_submodule_updated.sh`: submodule hashes equal their main branch (LvArray: contained in it); failure tolerated by the final gate | skill `geos-git-workflow` |
| `Check code style` | `--test-code-style` = `ctest -R testUncrustifyCheck` (`coreComponents_` + `main_uncrustify_check`) | skill `geos-style` |
| `Check documentation` | `--test-documentation` = `ctest -R testDoxygenCheck` (undocumented symbols) | skill `geos-docs` |
| `check_code_rules` | `scripts/check_code_rules.sh` (no `std::vector/map/unordered_map`) | skill `geos-style` |
| `cpu_builds` (matrix) | build + unit tests: Ubuntu 24.04 gcc13 (Debug and Release), clang20 (no bounds check), Rocky 8 gcc12/gcc13/clang19, Rocky 9 clang22; `-DENABLE_WARNINGS_AS_ERRORS=ON` everywhere; Ninja (default `BUILD_GENERATOR` of `build_and_test.yml`) | skill `geos-build`, `geos-unit-test` |
| `run_integrated_tests` | `--build-exe-only --run-integrated-tests`, image `ubuntu24.04-gcc12`, compares with baselines from `.integrated_tests.yaml`; runs on every PR (`REQUIRED_LABEL: ""`; `GitWorkflow.rst` still says a label is needed) | skill `geos-integrated-tests` |
| `baseline_log` | `scripts/check_baseline_log.sh`: if `.integrated_tests.yaml` changed vs `origin/develop`, `BASELINE_NOTES.md` must change | add a note |
| `cuda_builds`, `rocm_builds` | GPU builds (`CMAKE_CUDA_ARCHITECTURES=86`); on a PR without label `ci: run device builds` the label step fails the job (and so the gate): add the label when the PR is ready | skill `geos-kernels-portability` |
| `macos_builds` | macOS 26 Apple Clang (`scripts/macos_build.sh`) | - |
| `check_that_all_jobs_succeeded` | final gate: assigned, style/docs, cpu, cuda, rocm, integrated, macOS succeeded (submodule failure allowed; `check_code_rules` and `baseline_log` are not in its condition) | - |

Reusable-workflow jobs show as `<matrix name> / build_test_deploy` (e.g. `Check code style / build_test_deploy`).

Self-hosted runners (`streak2*`) and GCP uploads need GEOS-DEV secrets: on a fork most build jobs cannot run.

## Reproduce a job locally (not run here)
Mirror the job's matrix entry (image, build type, `ENABLE_*`, CLI args) from `ci_tests.yml`. The script's own
defaults override the `-e` variables, so pass the options as arguments too, as `build_and_test.yml` does:
```bash
TAG=$(jq -r '.build.args.GEOS_TPL_TAG' .devcontainer/devcontainer.json)
docker run --rm -it --cap-add=SYS_PTRACE --user "$(id -u):$(id -g)" -v "$PWD":/tmp/geos \
  -e ENABLE_HYPRE=ON -e ENABLE_HYPREDRV=OFF -e ENABLE_HYPRE_DEVICE=CPU -e ENABLE_TRILINOS=OFF -e GEOS_BUILD_SHARED_LIBS=ON \
  geosx/ubuntu24.04-gcc13:$TAG \
  /tmp/geos/scripts/ci_build_and_test_in_container.sh --repository /tmp/geos --host-config /spack-generated.cmake \
  --cmake-build-type Release --nproc 16 --ninja --enable-hypre ON --enable-trilinos OFF --geos-enable-bounds-check ON \
  --test-code-style     # or --no-run-unit-tests, --build-exe-only, ...
```
- `ci_build_and_test_in_container.sh --help` lists options (it prints `free -g` first and exits 1). It configures with
  `config-build.py -bp /tmp/geos-build` inside the container, so the host `build*/` dirs are untouched.
- A full CI build takes as long as a local one: ask before starting. Pull the image first (~1 GB): `docker pull`.
- Interactive: add `--entrypoint /bin/bash` and run the script by hand. On the CI runner itself:
  `WorkInteractivelyOnCI.rst` (upterm action).

## Read results with gh
```bash
gh pr checks <PR> -R GEOS-DEV/GEOS
gh run list -R GEOS-DEV/GEOS --workflow ci_tests.yml --branch <branch> -L 5
gh run view <run-id> -R GEOS-DEV/GEOS --log-failed | tail -200
```
Always pass `-R`: the local `origin` is the fork `behzaadh/GEOS`, where CI has no runs. Unauthenticated, the REST API
gives runs and per-job results (not logs: HTTP 403):
```bash
curl -s "https://api.github.com/repos/GEOS-DEV/GEOS/actions/runs?branch=<b>&per_page=5" | jq -r '.workflow_runs[] | "\(.id) \(.name) \(.conclusion)"'
curl -s "https://api.github.com/repos/GEOS-DEV/GEOS/actions/runs/<run-id>/jobs?per_page=100" | jq -r '.jobs[] | "\(.name) | \(.conclusion)"'
```

## This machine
- Docker 28 works without sudo; no `geosx/*` image pulled yet. Tag in use: `370-1138`.
- `gh` is not authenticated (`gh auth login` is the user's job); `jq` and `curl` are available.
- Local `DTU.cmake` builds use `-Wno-error=...` and `GEOS_ENABLE_TESTS OFF`: a green local build does not prove
  `cpu_builds` passes.
- Verified here: workflow files read, `ci_build_and_test_in_container.sh --help`, Docker Hub tag exists, public API
  lists workflows `GEOS CI` and `Build and Test Configuration`, runs/jobs `curl` commands above, fork has 0 runs.
  Not run here: `gh` commands, docker run.
