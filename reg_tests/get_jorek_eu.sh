#!/bin/bash

# Download files from the JOREK_data repository on GitHub (stored with Git LFS)
# into the current directory.
#
# Usage: get_jorek_eu.sh PATH [PATH ...]
#   PATH is the location of the file inside JOREK_data, e.g. SPI_500/SPI_500.tgz.
#   Each file is saved in the current directory under its own name.
#
# Environment variables:
#   JOREK_DATA_REPO  GitHub repository           (default: N-Schwarz/JOREK_data)
#   JOREK_DATA_REF   branch, tag or commit hash  (default: main)
#   GITHUB_TOKEN     token for a private repository (HTTPS download only)
#
# Each file is fetched over HTTPS first. If that fails, it falls back to a
# minimal git clone over SSH that only downloads this one file (needs git-lfs).

JOREK_DATA_REPO="${JOREK_DATA_REPO:-N-Schwarz/JOREK_data}"
JOREK_DATA_REF="${JOREK_DATA_REF:-main}"

# A valid download is non-empty and not a Git LFS pointer file.
valid_file() {
  [ -s "$1" ] && ! head -c 64 "$1" | grep -q '^version https://git-lfs'
}

download_https() {   # $1 = path in repo, $2 = output file
  local url="https://media.githubusercontent.com/media/${JOREK_DATA_REPO}/${JOREK_DATA_REF}/$1"
  if command -v curl > /dev/null; then
    if [ -n "${GITHUB_TOKEN}" ]; then
      curl -fsSL -H "Authorization: token ${GITHUB_TOKEN}" -o "$2" "$url"
    else
      curl -fsSL -o "$2" "$url"
    fi
  else
    if [ -n "${GITHUB_TOKEN}" ]; then
      wget -q --header="Authorization: token ${GITHUB_TOKEN}" -O "$2" "$url"
    else
      wget -q -O "$2" "$url"
    fi
  fi
}

download_git() {     # $1 = path in repo, $2 = output file
  command -v git-lfs > /dev/null || return 1
  local tmp
  tmp=`mktemp -d` || return 1
  GIT_LFS_SKIP_SMUDGE=1 git clone -q --depth 1 --filter=blob:none --no-checkout \
      --branch "${JOREK_DATA_REF}" "git@github.com:${JOREK_DATA_REPO}.git" "$tmp" \
    && git -C "$tmp" sparse-checkout set --no-cone "/$1" \
    && git -C "$tmp" checkout -q \
    && git -C "$tmp" lfs pull --include="$1" \
    && cp "$tmp/$1" "$2"
  local rc=$?
  rm -rf "$tmp"
  return $rc
}

while [ $# -gt 0 ]; do
  REPOPATH=`echo "$1" | sed -e 's|^/*||'`
  OUTFILE=`basename "${REPOPATH}"`
  if { download_https "${REPOPATH}" "${OUTFILE}" && valid_file "${OUTFILE}"; } \
     || { rm -f "${OUTFILE}"; download_git "${REPOPATH}" "${OUTFILE}" && valid_file "${OUTFILE}"; }; then
    echo "successfully downloaded '$1'"
    shift
  else
    rm -f "${OUTFILE}"
    echo "error downloading '$1' from ${JOREK_DATA_REPO}@${JOREK_DATA_REF}"
    exit 1
  fi
done
