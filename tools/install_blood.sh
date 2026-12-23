#!/bin/sh
# Install the Blood that gyrase is written for on a GitHub runner. usage: install_blood.sh PLATFORM FOLDER
set -eu
version=0.0.19
from=https://github.com/anomalyco/blood/releases/download/v$version
mkdir -p "$2/blood" && cd "$2"
curl -fsSLO "$from/blood-$version-$1.tar.gz"
curl -fsSL "$from/SHA256SUMS.txt" | grep " blood-$version-$1.tar.gz$" | shasum -a 256 -c
tar -xzf "blood-$version-$1.tar.gz" -C blood
echo "$2/blood" >> "$GITHUB_PATH"
