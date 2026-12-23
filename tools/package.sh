#!/bin/sh
# Pack a built program for a release. usage: package.sh PROGRAM PLATFORM
set -eu
name=gyrase-$2
rm -rf dist/gyrase && mkdir -p dist/gyrase
cp "$1" dist/gyrase/gyrase
cp -R LICENSE README.md examples dist/gyrase/
cp docs/antibody-data.md dist/gyrase/ANTIBODY-DATA.md   # the licences have to travel with the program
dist/gyrase/gyrase search --view -n 1 examples/hba_human.fa examples/globins.fa | grep -q '61 of 145'
dist/gyrase/gyrase antibody examples/hba_human.fa > /dev/null
COPYFILE_DISABLE=1 tar -czf "dist/$name.tar.gz" -C dist gyrase
cd dist && shasum -a 256 "$name.tar.gz" > "$name.tar.gz.sha256" && cat "$name.tar.gz.sha256"
