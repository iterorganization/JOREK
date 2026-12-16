#!/bin/bash

# This script downloads the reference data of a jorek test case from the
# JOREK_data repository on GitHub, using ../get_jorek_eu.sh
# (see that script for the JOREK_DATA_REPO / JOREK_DATA_REF / GITHUB_TOKEN settings).

GET_DATA="`cd "$(dirname "$0")/.." && pwd`/get_jorek_eu.sh"
TESTNAME=`echo "$1" | sed -e 's|/$||'`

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

if [ -f ${TGZFILE} ]; then
  rm -f ${TGZFILE}.bck
  mv ${TGZFILE} ${TGZFILE}.bck
fi

echo "Downloading ${TGZFILE}"
if ! bash "${GET_DATA}" "${TGZFILE}" > /dev/null || ! tar tzf "${TGZFILE}" > /dev/null 2>&1; then
  rm -f "${TGZFILE}"
  cat <<EOF
####################################################################
  Failed to automatically download ${TGZFILE}
  from https://github.com/${JOREK_DATA_REPO:-N-Schwarz/JOREK_data}.
  Please download reference data ${TGZFILE} yourself and
  copy it into testcases/${TESTNAME} directory.
  Launch this script again to decompress the archive.
####################################################################
EOF
  exit 1
fi

echo "Uncompress ${TGZFILE}"
tar xvzf ${TGZFILE}
