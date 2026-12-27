#!/bin/sh
set -eu
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
./b1555 "$tmp/model" > "$tmp/log"
awk -F, '
NR>1 {
    if($13>1.5) {print "Position regression",$1,$13;exit 1}
    if(($11-$7)/$7>0.03 || ($11-$7)/$7< -0.03) {print "Magnification regression",$1;exit 1}
    d=$12-$8;if(d<0)d=-d;if(d>.003) {print "Delay regression",$1;exit 1}
    if(($11>0)!=($7>0))exit 1
    n++
}
END {if(n!=4)exit 1}' "$tmp/model_images.csv"
awk -F, '
NR==2 {if($13<2.60||$13>2.65)exit 1;old=$13}
NR==3 {if($13>=old||$13<2.20||$13>2.23)exit 1;found=1}
END {if(!found)exit 1}' "$tmp/model_parameters.csv"
[ "$(wc -l < "$tmp/model_table4_curves.csv" | tr -d ' ')" = 1442 ]
[ "$(wc -l < "$tmp/model_refit_fermat.csv" | tr -d ' ')" = 57601 ]
echo "B1555+375 regression: positions, parity, magnification, delays, chi-square and CSV grids passed."
