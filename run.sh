#!/bin/sh
set -eu
for name in constants lower geometric word controls direct multitest independent
do
    echo "$name.py"
    OPENBLAS_NUM_THREADS=1 python3 -B "$name.py"
done
