#!/bin/sh
# Fetches the public distance data the fits use, at the exact versions used on 2026-12-23.
set -e
cd "$(dirname "$0")"
mkdir -p data
get() {  # name, commit
  [ -d "data/$1/.git" ] || git clone -q --filter=blob:none --no-checkout "https://github.com/CobayaSampler/$1" "data/$1"
  git -C "data/$1" checkout -q "$2"
  echo "$1 at $(git -C "data/$1" rev-parse --short HEAD)"
}
get bao_data bb0c1c9009dc76d1391300e169e8df38fd1096db   # DESI DR2 galaxy distances
get sn_data  61d96434cafc2770928322c38e5a750e686368ae   # Pantheon+, Union3, DES (original and recalibrated)
