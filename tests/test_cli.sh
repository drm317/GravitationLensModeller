#!/bin/sh
set -eu
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
./lens 0 0 .05 0 1 0 0 4 --pixels 400 --prefix "$tmp/empty" > "$tmp/log"
awk '/Captured extended-source flux magnification:/ {x=$5; if(x<0.99999 || x>1.00001) exit 1; found=1} END {if(!found) exit 1}' "$tmp/log"
[ "$(wc -l < "$tmp/empty_critical.csv" | tr -d ' ')" = 1 ]
./lens 0 0 .05 1 1 0 0 4 --pixels 400 --prefix "$tmp/ring" > "$tmp/log"
awk '/Captured extended-source flux magnification:/ {x=$5; if(x<50.1324 || x>50.1328) exit 1; found=1} END {if(!found) exit 1}' "$tmp/log"
./lens --pixels 33 --curve-points 32 --grid --prefix "$tmp/sie" > "$tmp/log"
[ "$(wc -l < "$tmp/sie_critical.csv" | tr -d ' ')" = 34 ]
[ "$(wc -l < "$tmp/sie_grid.csv" | tr -d ' ')" = 1090 ]
grep -q 'undefined' "$tmp/sie_grid.csv"
if ./lens 0 0 .05 1 0 >/dev/null 2>&1; then exit 1; fi
if ./lens --pixels 0 >/dev/null 2>&1; then exit 1; fi
if ./lens 0 0 .05 1 1 .8 .8 >/dev/null 2>&1; then exit 1; fi
echo "CLI regression checks passed (no lens, SIS ring, CSV dimensions, singularity, invalid input)."
./lens .2 0 .05 1 1 0 0 4 --point-only --fermat-grid 17 --time-delay-distance 1000 --prefix "$tmp/double" > "$tmp/log"
[ ! -e "$tmp/double.pgm" ]
[ "$(wc -l < "$tmp/double_images.csv" | tr -d ' ')" = 3 ]
[ "$(wc -l < "$tmp/double_fermat.csv" | tr -d ' ')" = 290 ]
awk -F, 'NR==2 {if($1!=1||$8!=1||$9!="minimum"||$15!=0)exit 1}
         NR==3 {if($1!=2||$8!=-1||$9!="saddle"||$15<11.20019||$15>11.20021)exit 1}' "$tmp/double_images.csv"
grep -q '"solver_status": "ok"' "$tmp/double_config.json"
./lens 0 0 .05 1 1 0 0 4 --point-only --prefix "$tmp/point_ring" > "$tmp/log"
[ "$(wc -l < "$tmp/point_ring_images.csv" | tr -d ' ')" = 1 ]
grep -q '"solver_status": "einstein_ring"' "$tmp/point_ring_config.json"
./lens --point-only --prefix "$tmp/no_distance" > "$tmp/log"
awk -F, 'NR>1 {if($15!="")exit 1}' "$tmp/no_distance_images.csv"
grep -q '"time_delay_distance_mpc": null' "$tmp/no_distance_config.json"
if ./lens --time-delay-distance 0 >/dev/null 2>&1; then exit 1; fi
if ./lens --solver-steps 63 >/dev/null 2>&1; then exit 1; fi
echo "Point-image CLI checks passed (catalogue, physical delay, ring, arrival grid, absent distance)."
