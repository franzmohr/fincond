#!/usr/bin/env bash
#
# Run the GitHub Actions test suite locally in a Docker container.
#
# Nothing is pushed to GitHub before this has passed: the runners are Linux,
# the development machine is not, and compiled code, system dependencies and
# vignette building are exactly the things that pass locally and fail there.
#
# Usage:
#   bash tools/check-docker.sh [options]
#
#   --r-version <tag>  rocker/r-ver tag to check against (default: latest,
#                      i.e. the current R release, as the 'release' leg of
#                      the matrix uses; 'devel' and e.g. '4.4.3' also work)
#   --coverage         additionally run the test-coverage workflow's covr pass
#   --refresh          reinstall the R dependencies instead of reusing the
#                      cached image layer (picks up a new bvartools commit)
#   --no-pull          do not refresh the rocker/r-ver base image first
#
set -euo pipefail

r_version="latest"
coverage=false
refresh=false
pull=true

while [ $# -gt 0 ]; do
    case "$1" in
        --r-version) r_version="$2"; shift 2 ;;
        --coverage)  coverage=true; shift ;;
        --refresh)   refresh=true; shift ;;
        --no-pull)   pull=false; shift ;;
        -h|--help)   sed -n '2,20p' "$0"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

repo="$(cd "$(dirname "$0")/.." && pwd)"
image="fincond-check:${r_version}"
outdir="${repo}/check-docker"

# Docker Desktop on Windows needs Windows-style paths in -v arguments, and
# MSYS would otherwise rewrite the container-side paths as well.
host_path() { case "$(uname -s)" in MINGW*|MSYS*) cygpath -w "$1" ;; *) printf '%s' "$1" ;; esac; }
export MSYS_NO_PATHCONV=1

echo "==> building ${image}"
context="$(mktemp -d)"
trap 'rm -rf "${context}"' EXIT
cp "${repo}/tools/docker/Dockerfile" "${repo}/DESCRIPTION" "${context}/"

build_args=(--build-arg "R_VERSION=${r_version}" -t "${image}")
[ "${pull}" = true ] && build_args+=(--pull)
[ "${refresh}" = true ] && build_args+=(--no-cache)
docker build "${build_args[@]}" "$(host_path "${context}")"

rm -rf "${outdir}"
mkdir -p "${outdir}"

# Mirrors r-lib/actions/check-r-package: the same build and check arguments,
# and a warning is a failure there as well.
check_script='
set -euo pipefail
mkdir -p /work/pkg
tar -cf - -C /src \
    --exclude=./.git \
    --exclude=./.Rproj.user \
    --exclude=./check-docker \
    --exclude=./src/*.o \
    --exclude=./src/*.so \
    --exclude=./src/*.dll \
    . | tar -xf - -C /work/pkg
cd /work
export _R_CHECK_CRAN_INCOMING_=false
Rscript -e '"'"'
  rcmdcheck::rcmdcheck(
    "pkg",
    args       = c("--no-manual", "--as-cran"),
    build_args = c("--no-manual", "--compact-vignettes=gs+qpdf"),
    error_on   = "warning",
    check_dir  = "/out"
  )
'"'"'
'

coverage_script='
set -euo pipefail
cd /work
Rscript -e '"'"'
  cov <- covr::package_coverage("pkg", quiet = FALSE, clean = FALSE)
  print(cov)
  covr::to_cobertura(cov, filename = "/out/cobertura.xml")
'"'"'
'

script="${check_script}"
[ "${coverage}" = true ] && script="${script}${coverage_script}"

echo "==> R CMD check (R ${r_version})"
docker run --rm \
    -v "$(host_path "${repo}"):/src:ro" \
    -v "$(host_path "${outdir}"):/out" \
    "${image}" \
    bash -euo pipefail -c "${script}"

echo "==> passed; check output is in ${outdir}"
