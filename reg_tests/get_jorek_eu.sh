#!/bin/bash

# Download files from the JOREK_data repository on GitHub into the current
# directory. Works for plain files and for files stored with Git LFS.
#
# Usage: get_jorek_eu.sh FILE [FILE ...]
#   FILE is the path of the file inside JOREK_data, e.g. SPI_500_<hash>.tgz.
#   Each file is saved in the current directory under its own name.
#
# Environment variables:
#   JOREK_DATA_REPO  GitHub repository           (default: N-Schwarz/JOREK_data)
#   JOREK_DATA_REF   branch or tag               (default: master)
#   GITHUB_TOKEN     token, only needed if the repository is private
#
# Each file is fetched over HTTPS (curl or wget). If that fails, it falls back
# to a shallow git clone over HTTPS (LFS files then need git-lfs installed).

JOREK_DATA_REPO="${JOREK_DATA_REPO:-N-Schwarz/JOREK_data}"
JOREK_DATA_REF="${JOREK_DATA_REF:-master}"

is_lfs_pointer() {
  head -c 64 "$1" 2> /dev/null | grep -q '^version https://git-lfs'
}

fetch_url() {        # $1 = url, $2 = output file
  if command -v curl > /dev/null; then
    if [ -n "${GITHUB_TOKEN}" ]; then
      curl -fsL -H "Authorization: token ${GITHUB_TOKEN}" -o "$2" "$1"
    else
      curl -fsL -o "$2" "$1"
    fi
  else
    if [ -n "${GITHUB_TOKEN}" ]; then
      wget -q --header="Authorization: token ${GITHUB_TOKEN}" -O "$2" "$1"
    else
      wget -q -O "$2" "$1"
    fi
  fi
}

# raw.githubusercontent.com serves plain files, but only the pointer of an LFS
# file; media.githubusercontent.com serves LFS files, but 404s on plain files.
download_https() {   # $1 = path in repo, $2 = output file
  fetch_url "https://raw.githubusercontent.com/${JOREK_DATA_REPO}/${JOREK_DATA_REF}/$1" "$2" \
    || return 1
  if is_lfs_pointer "$2"; then
    fetch_url "https://media.githubusercontent.com/media/${JOREK_DATA_REPO}/${JOREK_DATA_REF}/$1" "$2" \
      || return 1
  fi
}

# Fallback for when the HTTPS endpoints are not reachable. Only uses git
# features available in old git versions (no sparse-checkout, no --filter).
download_git() {     # $1 = path in repo, $2 = output file
  local tmp out rc
  out="`pwd`/$2"
  tmp=`mktemp -d` || return 1
  (
    cd "$tmp" || exit 1
    GIT_LFS_SKIP_SMUDGE=1 GIT_TERMINAL_PROMPT=0 git clone -q --depth 1 --no-checkout \
        --branch "${JOREK_DATA_REF}" "https://github.com/${JOREK_DATA_REPO}.git" repo || exit 1
    cd repo || exit 1
    git show "HEAD:$1" > ../blob || exit 1
    if is_lfs_pointer ../blob; then
      command -v git-lfs > /dev/null || { echo "git-lfs is not installed" >&2; exit 1; }
      git lfs smudge "$1" < ../blob > "$out"
    else
      cp ../blob "$out"
    fi
  )
  rc=$?
  rm -rf "$tmp"
  return $rc
}

while [ $# -gt 0 ]; do
  REPOPATH=`echo "$1" | sed -e 's|^/*||'`
  OUTFILE=`basename "${REPOPATH}"`
  if { download_https "${REPOPATH}" "${OUTFILE}" && [ -s "${OUTFILE}" ] && ! is_lfs_pointer "${OUTFILE}"; } \
     || { rm -f "${OUTFILE}"; download_git "${REPOPATH}" "${OUTFILE}" && [ -s "${OUTFILE}" ] && ! is_lfs_pointer "${OUTFILE}"; }; then
    echo "successfully downloaded '$1'"
    shift
  else
    rm -f "${OUTFILE}"
    echo "error downloading '$1' from https://github.com/${JOREK_DATA_REPO} (branch ${JOREK_DATA_REF})"
    exit 1
  fi
done
