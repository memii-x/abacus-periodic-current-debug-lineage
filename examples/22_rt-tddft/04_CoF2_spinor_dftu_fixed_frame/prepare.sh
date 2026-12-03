#!/usr/bin/env bash
set -euo pipefail

assets=$(realpath "$1")
output=$(realpath -m "$2")
example=$(cd "$(dirname "$0")" && pwd)
for file in Co.upf F.upf Co_gga_8au_100Ry_4s2p2d1f.orb F_gga_7au_100Ry_2s2p1d.orb; do
    test -s "$assets/$file"
done

for name in z-full z-reduced xy-full xy-reduced z-prefix z-join; do
    case_dir="$output/$name"
    mkdir -p "$output"
    mkdir "$case_dir"
    cp "$example"/{INPUT,STRU,KPT} "$case_dir/"
    cd "$case_dir"
    for file in Co.upf F.upf Co_gga_8au_100Ry_4s2p2d1f.orb F_gga_7au_100Ry_2s2p1d.orb; do
        ln -s "$assets/$file" "$file"
    done
    steps=7
    reduced=1
    case "$name" in
        *-full) reduced=0 ;;
        z-prefix) steps=4 ;;
    esac
    printf '
md_nstep %d
td_kpoint_symmetry %d
' "$steps" "$reduced" >> INPUT
    if [[ "$name" == xy-* ]]; then
        cat >> INPUT <<'INP'
td_ttype 5 5
td_vext_dire 1 2
td_erf_rate 10 10
td_erf_t0 0.03 0.03
td_erf_amp 0.001414213562373095 0.001414213562373095
INP
    else
        cat >> INPUT <<'INP'
td_ttype 3
td_vext_dire 3
td_heavi_t0 8
td_heavi_amp 0.002
INP
    fi
    if [[ "$name" == z-join ]]; then
        prefix="$output/z-prefix/OUT.CoF2"
        mkdir checkpoint
        for file in Restart_md.txt Restart_td.txt WFC; do
            ln -s "$prefix/$file" "checkpoint/$file"
        done
        printf 'md_restart 1
init_wfc file binary
read_file_dir checkpoint
' >> INPUT
    fi
done
