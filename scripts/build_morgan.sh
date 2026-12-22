#!/usr/bin/env bash
# Build lm_markers of MORGAN 2.9 from the University of Washington download and copy it
# into DEST:
#
#   bash scripts/build_morgan.sh ~/.local/morgan
#
# `linkdatagen run --prog morgan` writes the input files of lm_markers, as r997 did.
# MORGAN 3 replaced lm_markers with lm_linkage, which reads other statements, so the
# check of scripts/annotation/morgan_check.sbatch needs version 2.9. The tarball is
# checked against its SHA-256 before it is built. Only the MORGAN libraries and
# lm_markers are built, with gcc or the compiler named in CC. The source is C89 and
# needs no other package.
set -euo pipefail

if [ $# -ne 1 ]; then
    echo "usage: $0 DEST" >&2
    exit 2
fi

URL=https://faculty.washington.edu/eathomp/Anonftp/PANGAEA/MORGAN/morgan_29.tar.gz
SHA256=b3c53a74ece5dfb8b98eb479eefef586aef365613a0dcec1a6183a5d4d5b5a0d

mkdir -p "$1"
dest=$(cd "$1" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

curl -fsSL -o "$work/morgan_29.tar.gz" "$URL"
if command -v sha256sum >/dev/null; then
    check=(sha256sum -c -)
else
    check=(shasum -a 256 -c -)
fi
echo "$SHA256  $work/morgan_29.tar.gz" | "${check[@]}"
tar --no-same-owner -xzf "$work/morgan_29.tar.gz" -C "$work"

src=$work/MORGAN_V29_Release2
cc=${CC:-gcc}
# The flags of the MORGAN make files (MFLAGS), with optimisation added. The headers
# define global variables in every file that includes them, which GCC 10 and later
# reject at link time unless -fcommon is given.
flags="-O2 -fcommon -pedantic -Wall -std=c89 -I../Headers -I./"
{
    make -C "$src" libs CC="$cc" CFLAGS="$flags"
    make -C "$src/Lodscore" install.progs PROGS=lm_markers CC="$cc" CFLAGS="$flags"
} >"$work/build.log" 2>&1 || true
# The MORGAN make files go on after a compiler error, so the test is the program itself.
if [ ! -x "$src/Lodscore/lm_markers" ]; then
    grep -n -B2 -A8 -m5 'error' "$work/build.log" >&2 || tail -50 "$work/build.log" >&2
    exit 1
fi
cp "$src/Lodscore/lm_markers" "$dest"/
echo "Installed lm_markers (MORGAN 2.9) in $dest"
