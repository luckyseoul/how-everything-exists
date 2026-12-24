#!/bin/sh
# Downloads the runs (2.2 GB from Zenodo), checks them, and repeats the test. Needs gcc, curl and numpy.
set -e
cd "$(dirname "$0")"
mkdir -p data w
gcc -O3 -o answers answers.c -lm
gcc -O3 -o order order.c -lm
for n in 12 14 16 18 20 22 24 26 28 30; do
  f=n${n}_m14.tar.gz
  [ -s "data/$f" ] || { curl -sSf --retry 3 -o "data/$f.part" "https://zenodo.org/records/4458289/files/$f" && mv "data/$f.part" "data/$f"; }
done
(cd data && md5sum --quiet -c ../md5s.txt)
for n in 12 14 16 18 20 22 24 26 28 30; do ./unpack.sh $n > /dev/null; done
python3 first.py | tee first.txt
