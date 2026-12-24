#!/bin/sh
# usage: unpack.sh n   -> w/<circuit>.f32 for every circuit of n qubits that has computed amplitudes
set -e
n=$1; t=$(mktemp -d); mkdir -p w
tar -xzf data/n${n}_m14.tar.gz -C "$t" --wildcards '*amplitudes_*'
for a in $(find "$t" -name 'amplitudes_*.txt' | sort); do
  c=$(basename "$a" .txt); l=$(./answers "$a" "w/${c#amplitudes_}.f32"); echo "${c#amplitudes_} $l"
done
rm -rf "$t"
