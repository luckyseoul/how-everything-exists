#!/bin/sh
# Planck 2018 baseline likelihoods from ESA, product 151902.
set -eu
cd "$(dirname "$0")/../fits"
mkdir -p data/sky
cd data/sky
if [ ! -f baseline.tgz ]; then
    curl -fsSL --retry 3 'https://pla.esac.esa.int/pla-sl/data-action?COSMOLOGY.COSMOLOGY_OID=151902' -o baseline.tgz.part
    mv baseline.tgz.part baseline.tgz
fi
echo '0b73171e3acc671c28184466a45485a2d1c1d93676b832abdfe688c7b04024e6  baseline.tgz' | sha256sum -c -
tar -xzf baseline.tgz
