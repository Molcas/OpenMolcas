#!/bin/bash
# Copy benchmark inputs with 'SXSOlver = <SX|SGEK>' after every &RASSCF line.
# usage: add_sxsolver.sh <SX|SGEK> <input dir> <output dir>
s=$1; in=$2; out=$3; mkdir -p "$out"
for f in "$in"/*.input; do
  awk -v s="$s" '{print} /^[ \t]*&[Rr][Aa][Ss][Ss][Cc][Ff]/{print "  SXSOlver = " s}' "$f" > "$out/$(basename "$f" .input).$s.input"
done
