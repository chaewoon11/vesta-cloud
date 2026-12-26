#!/usr/bin/env bash
# Install what headless VESTA needs on Ubuntu/Debian: Xvfb, software OpenGL (Mesa), libGLU, GTK3, and VESTA itself.
# VESTA's licence forbids redistribution, so it is downloaded from the official site; never commit it to a repository.
# usage: bash setup.sh        VESTA goes to $VESTA_DIR (default ~/.local/opt/VESTA-gtk3). Safe to run again.
set -euo pipefail
VER=3.5.8
URL=https://jp-minerals.org/vesta/archives/$VER/VESTA-gtk3.tar.bz2
SHA=78bef025c2b31f1d64c9c7e06ad2b139d252b3a686893ee79ac74b3021868df8
DIR=${VESTA_DIR:-$HOME/.local/opt/VESTA-gtk3}

[ "$(uname -m)" = x86_64 ] || { echo "this VESTA build is x86_64 only (found $(uname -m))" >&2; exit 1; }

if ! command -v Xvfb >/dev/null || ! ldconfig -p | grep -q 'libGLU\.so\.1' || ! ldconfig -p | grep -q 'libgtk-3\.so\.0' \
   || ! ls /usr/lib/*/dri/swrast_dri.so >/dev/null 2>&1; then
    SUDO=; [ "$(id -u)" = 0 ] || SUDO=sudo
    $SUDO apt-get update -qq || echo "apt-get update had errors, trying the install anyway" >&2
    GTK=libgtk-3-0; apt-cache show libgtk-3-0t64 >/dev/null 2>&1 && GTK=libgtk-3-0t64
    $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq xvfb libglu1-mesa libgl1-mesa-dri libglx-mesa0 $GTK bzip2 curl >/dev/null
fi

if [ ! -x "$DIR/VESTA" ]; then
    tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
    curl -fsSL --retry 3 -o "$tmp/v.tbz" "$URL"
    echo "$SHA  $tmp/v.tbz" | sha256sum -c --quiet || { echo "checksum differs: the file on the VESTA site changed, check it by hand" >&2; exit 1; }
    tar xjf "$tmp/v.tbz" -C "$tmp"
    mkdir -p "$(dirname "$DIR")"; mv "$tmp/VESTA-gtk3" "$DIR"
fi

miss=$(LD_LIBRARY_PATH=$DIR ldd "$DIR/VESTA-gui" "$DIR/VESTA-core" 2>/dev/null | grep 'not found' || true)
[ -z "$miss" ] || { echo "missing libraries:" >&2; echo "$miss" >&2; exit 1; }
echo "VESTA $VER ready: $DIR"
