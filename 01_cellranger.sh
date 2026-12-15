#!/bin/bash

cellranger-arc-2.0.2/cellranger-arc count --id=01_OPTUASPool_Multiome_mm --libraries=01_OPTUASPool_Multiome_mm_library.csv --reference=10x/refdata-cellranger-arc-mm10-2020-A-2.0.0 --localmem 512 --localcores 512
