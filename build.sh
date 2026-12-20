#!/bin/sh
set -eu
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1797638400 FORCE_SOURCE_DATE=1
mkdir -p build
for pass in 1 2 3; do
    xelatex -halt-on-error -interaction=nonstopmode -output-directory=build article.tex >build/run.log || { tail -c 1350 build/run.log; exit 1; }
done
grep -E 'Overfull|Underfull|Warning|Output written|Missing character' build/run.log || true
