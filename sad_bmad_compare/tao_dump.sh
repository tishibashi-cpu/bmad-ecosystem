#!/bin/bash
# Usage: tao_dump.sh lattice.bmad out.txt  -- full-precision Twiss/orbit at tracking elements (exit end)
B=${ACC_EXE:-${ACC_ROOT_DIR:-$(cd $(dirname $0)/.. && pwd)}/production/bin}
lat=$1; out=$2
n=$(printf 'pipe lat_list -track_only 1@0>>*|model ele.ix_ele\nexit\n' | $B/tao -lat $lat -noplot 2>&1 | grep -cE '^ *[0-9]+$')
F1="ele.name,ele.s,ele.a.beta,ele.a.alpha,ele.b.beta,ele.b.alpha,ele.a.phi,ele.b.phi"
F2="ele.x.eta,ele.x.etap,ele.y.eta,ele.y.etap,orbit.vec.1,orbit.vec.2,orbit.vec.3,orbit.vec.4"
cmds=""
for ((a=0; a<n; a+=1000)); do e=$((a+999)); [ $e -ge $n ] && e=$((n-1))
  cmds+="pipe lat_list -track_only 1@0>>$a:$e|model $F1"$'\n'"pipe lat_list -track_only 1@0>>$a:$e|model $F2"$'\n'; done
printf '%sexit\n' "$cmds" | $B/tao -lat $lat -noplot 2>&1 | tr -d '\r' | awk -v out=$out '
  /^Tao> pipe/{k++; part=(k%2==1)?1:2; next} /^Tao>/{part=0}
  part==1 && /;/{a[++i]=$0} part==2 && /;/{b[++j]=$0}
  END{print "# name;s;beta_a;alpha_a;beta_b;alpha_b;phi_a;phi_b;eta_x;etap_x;eta_y;etap_y;orbit_x;orbit_px;orbit_y;orbit_py" > out
      if(i!=j){print "mismatch",i,j; exit 1}
      for(m=1;m<=i;m++) print a[m]";"b[m] > out; print i" rows"}'
