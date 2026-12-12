#!/bin/bash
# Usage: tao_mat_dump.sh lattice.bmad out.txt -- name;s;key;mat6(36) for each tracking element
B=${ACC_EXE:-${ACC_ROOT_DIR:-$(cd $(dirname $0)/.. && pwd)}/production/bin}
lat=$1; out=$2
n=$(printf 'pipe lat_list -track_only 1@0>>*|model ele.ix_ele\nexit\n' | $B/tao -lat $lat -noplot 2>&1 | grep -cE '^ *[0-9]+$')
cmds=""
for ((a=0; a<n; a+=200)); do e=$((a+199)); [ $e -ge $n ] && e=$((n-1))
  cmds+="pipe lat_list -track_only 1@0>>$a:$e|model ele.name,ele.s,ele.key,ele.mat6"$'\n'; done
printf '%sexit\n' "$cmds" | $B/tao -lat $lat -noplot 2>&1 | tr -d '\r' | awk '/^Tao> pipe/{p=1;next} /^Tao>/{p=0} p && /;/' > $out
wc -l $out
