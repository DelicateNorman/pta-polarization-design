#!/bin/sh
set -eu
cd "$(dirname "$0")"
for f in dual controls rings second direct
do
    python3 -B "$f.py"
done
