#!/bin/bash
# T7.4 (was T6.1.5): L=8 bootstrap bands, eigen_boot8.jl, one job per epsilon (set b8). 616 jobs, 14 batches.
# Run the test first: bash ~/local/BAF/mbl_dtc/BAF.sh T7/jobs_T7.4_test.txt
bash ~/local/BAF/mbl_dtc/BAF.sh T7/jobs_T7.4.txt "$@"
