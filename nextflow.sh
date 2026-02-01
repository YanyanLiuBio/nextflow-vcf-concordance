#!/bin/bash

samplesheet="samplesheet.csv"
cov="cov_0.5"

nextflow run \
main.nf \
--samplesheet $samplesheet \
--cov $cov \
-resume -bg