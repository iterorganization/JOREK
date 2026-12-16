#!/bin/bash

# This script downloads the reference data of a jorek test case from the
# JOREK_data repository on GitHub (archives stored with Git LFS).
#
# Environment variables:
#   JOREK_DATA_REPO  GitHub repository           (default: N-Schwarz/JOREK_data)
#   JOREK_DATA_REF   branch, tag or commit hash  (default: main)
#   GITHUB_TOKEN     token for a private repository (HTTPS download only)
#
# The archive is fetched over HTTPS first. If that fails, it falls back to a
# minimal git clone over SSH that only downloads this one archive (needs git-lfs).

TESTNAME=`echo "$1" | sed -e 's|/$||'`
JOREK_DATA_REPO="${JOREK_DATA_REPO:-N-Schwarz/JOREK_data}"
JOREK_DATA_REF="${JOREK_DATA_REF:-main}"

if [ -z "${TESTNAME}" ] || [ ! -f ${TESTNAME}/settings.sh ]; then
  printf "This test name does not exist\n"
  exit 1
fi

cd  ${TESTNAME}

VERSION=""
if [ -f .version ]; then
  VERSION="`cat .version`"
fi

TGZFILE="${TESTNAME}${VERSION}.tgz"
REPOPATH="${TESTNAME}/${TGZFILE}"     # location of the archive inside JOREK_data

if [ -f ${TGZFILE} ]; then
  rm -f ${TGZFILE}.bck
  mv ${TGZFILE} ${TGZFILE}.bck
fi

# A valid download is a gzip'ed tar archive, not an error page or an LFS pointer.
valid_archive() {
  [ -s "$1" ] && tar tzf "$1" > /dev/null 2>&1
}

download_https() {
  local url="https://media.githubusercontent.com/media/${JOREK_DATA_REPO}/${JOREK_DATA_REF}/${REPOPATH}"
  if command -v curl > /dev/null; then
    if [ -n "${GITHUB_TOKEN}" ]; then
      curl -fsSL -H "Authorization: token ${GITHUB_TOKEN}" -o "${TGZFILE}" "$url"
    else
      curl -fsSL -o "${TGZFILE}" "$url"
    fi
  else
    if [ -n "${GITHUB_TOKEN}" ]; then
      wget -q --header="Authorization: token ${GITHUB_TOKEN}" -O "${TGZFILE}" "$url"
    else
      wget -q -O "${TGZFILE}" "$url"
    fi
  fi
}

download_git() {
  command -v git-lfs > /dev/null || return 1
  local tmp
  tmp=`mktemp -d` || return 1
  GIT_LFS_SKIP_SMUDGE=1 git clone -q --depth 1 --filter=blob:none --no-checkout \
      --branch "${JOREK_DATA_REF}" "git@github.com:${JOREK_DATA_REPO}.git" "$tmp" \
    && git -C "$tmp" sparse-checkout set --no-cone "/${REPOPATH}" \
    && git -C "$tmp" checkout -q \
    && git -C "$tmp" lfs pull --include="${REPOPATH}" \
    && cp "$tmp/${REPOPATH}" "${TGZFILE}"
  local rc=$?
  rm -rf "$tmp"
  return $rc
}

echo "Downloading ${TGZFILE} from ${JOREK_DATA_REPO}@${JOREK_DATA_REF}"
if ! { download_https && valid_archive "${TGZFILE}"; }; then
  rm -f "${TGZFILE}"
  echo "HTTPS download failed, trying git over SSH"
  if ! { download_git && valid_archive "${TGZFILE}"; }; then
    rm -f "${TGZFILE}"
    cat <<EOF
####################################################################
  Failed to automatically download ${REPOPATH}
  from https://github.com/${JOREK_DATA_REPO} (ref ${JOREK_DATA_REF}).
  Please download reference data ${TGZFILE} yourself and
  copy it into testcases/${TESTNAME} directory.
  Launch this script again to decompress the archive.
####################################################################
EOF
    exit 1
  fi
fi

echo "Uncompress ${TGZFILE}"
tar xvzf ${TGZFILE}
