#!/usr/bin/env bash
# ======================================================================
# SIMMSUS - builds one executable per ablation stage
#
#   B0  original code + seed control + diagnostics (no physics change)
#   B1  + periodic boundary fix
#   B2  + repulsion/contact fix
#   B3  + minimum image in the direct dipolar force/torque
#   B4  + random number generator seeded once
#   B5  + standard lambda prefactors and corrected reciprocal Ewald sums
#   B6  + portable random number generator (other sequences, same physics)
#   B7  + reciprocal sum of the hydrodynamic interactions, cos(k.r)
#   B8  + Rotne-Prager mobility of overlapping pairs (HI)
#   B9  + dipolar force and torque saturated at contact for overlapping pairs
#   B10  + shear: rotation and inertial velocity relax to the local flow
#   B11  + Lees-Edwards: accumulated strain, tilted lattices, jump at the z faces
#   B12  + Ewald dipolar forces computed before the sum of forces
#   B13  + exact rotation of the dipoles
#   B14  + no rotational relaxation without particle inertia
#   B15  + constant of the Hertz contact from the forces
#   B16  + random initial arrangement without overlaps
#   B17  + Brownian noise consistent with the hydrodynamic interactions
#
# Each git tag ablation-B* is checked out in a temporary worktree and
# compiled with the requested makefile profile.
#
# Usage:  ./build_binaries.sh [openacc|gfortran|openmp|ifx]   (default openacc)
# ======================================================================

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(git -C "$HERE" rev-parse --show-toplevel)"
PROFILE="${1:-openacc}"
STAGES=(B0 B1 B2 B3 B4 B5 B6 B7 B8 B9 B10 B11 B12 B13 B14 B15 B16 B17)

mkdir -p "${HERE}/bin"

for B in "${STAGES[@]}"; do
  TAG="ablation-${B}"
  git -C "$REPO" rev-parse -q --verify "refs/tags/${TAG}" > /dev/null \
    || { echo "ERROR: tag ${TAG} not found"; exit 1; }

  WT="$(mktemp -d)/simmsus_${B}"
  echo ">> ${B} (${TAG}) - make ${PROFILE}"
  git -C "$REPO" worktree add -q --detach "$WT" "$TAG"
  if ( cd "${WT}/src" && make "$PROFILE" > "${HERE}/bin/${B}.build.log" 2>&1 ); then
    cp -f "${WT}/src/simmsus.ex" "${HERE}/bin/${B}.ex"
    echo "   ok -> bin/${B}.ex"
  else
    echo "   ERROR: build failed, see bin/${B}.build.log"
  fi
  git -C "$REPO" worktree remove --force "$WT"
done
