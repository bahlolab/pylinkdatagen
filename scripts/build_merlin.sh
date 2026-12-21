#!/usr/bin/env bash
# Build MERLIN 1.1.2, MINX and pedwipe from the University of Michigan download and
# copy them into DEST, for tests/test_merlin_scripts.py:
#
#   bash scripts/build_merlin.sh ~/.local/merlin
#   PATH=~/.local/merlin:$PATH uv run pytest tests/test_merlin_scripts.py
#
# MERLIN may not be redistributed in source or compiled form, so neither the tarball
# nor the binaries are committed or published; CI keeps them only in its Actions cache.
# The tarball is checked against its SHA-256 before it is built. Where char is signed
# (x86-64, and Apple clang on any machine), pedstats' PDF writer narrows a constant
# initialiser, which C++11 compilers reject; -Wno-narrowing lets GCC and clang build it.
set -euo pipefail

if [ $# -ne 1 ]; then
    echo "usage: $0 DEST" >&2
    exit 2
fi

URL=https://csg.sph.umich.edu/abecasis/merlin/download/merlin-1.1.2.tar.gz
SHA256=aa3c087b1c717209389705bf2ace4c24884575014a561dff250c0be93fe1e411

mkdir -p "$1"
dest=$(cd "$1" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

curl -fsSL -o "$work/merlin-1.1.2.tar.gz" "$URL"
if command -v sha256sum >/dev/null; then
    check=(sha256sum -c -)
else
    check=(shasum -a 256 -c -)
fi
echo "$SHA256  $work/merlin-1.1.2.tar.gz" | "${check[@]}"
tar --no-same-owner -xzf "$work/merlin-1.1.2.tar.gz" -C "$work"

cxx="${CXX:-c++} -Wno-narrowing"
jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)
# The MERLIN Makefile unpacks the pedstats tarball itself. As root in a rootless
# container, GNU tar would try to keep the tarball's owner, which the user namespace
# cannot map, so it reads this option from the environment too.
TAR_OPTIONS="--no-same-owner${TAR_OPTIONS:+ $TAR_OPTIONS}" \
make -C "$work/merlin-1.1.2" -j"$jobs" CXX="$cxx" all >"$work/build.log" 2>&1 || {
    tail -50 "$work/build.log" >&2
    exit 1
}
cp "$work"/merlin-1.1.2/executables/{merlin,minx,pedwipe} "$dest"/
echo "Installed merlin, minx and pedwipe (MERLIN 1.1.2) in $dest"
