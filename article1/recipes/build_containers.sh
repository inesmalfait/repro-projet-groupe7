#!/usr/bin/env bash
set -e

mkdir -p containers

for recipe in Singularity.*; do
    name="${recipe#Singularity.}"
    apptainer build -F "containers/${name}.img" "$recipe"
done