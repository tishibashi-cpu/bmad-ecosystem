#!/bin/bash
# SAD <-> Bmad lattice comparison.
# Usage: run_compare.sh <sad_lattice.sad> <line_name> [work_dir]
#   SAD_GS        : path to SAD's gs           (default: gs in PATH)
#   ACC_ROOT_DIR  : bmad-ecosystem root        (set by util/dist_source_me)
# Steps: strip FFS commands from the SAD file -> SAD periodic Twiss + element matrices
#        -> sad_to_bmad.py (+ postprocess) -> Tao dumps -> compare_twiss.py / compare_mat.py
set -e
here=$(cd $(dirname $0) && pwd)
sad=$(realpath $1); line=$2; work=${3:-compare_$(basename $1 .sad)}
GS=${SAD_GS:-gs}
export ACC_ROOT_DIR=${ACC_ROOT_DIR:-$(dirname $here)}
mkdir -p $work && cd $work
base=$(basename $sad .sad)
# Lattice definition only: everything before the first FFS command.
n=$(grep -n -m1 -E '^ *FFS' $sad | cut -d: -f1 || true)
if [ -n "$n" ]; then head -n $((n-1)) $sad > ${base}_lat.sad; else cp $sad ${base}_lat.sad; fi
# SAD
for d in twiss mat; do
  { cat ${base}_lat.sad; echo "FFS USE=$line;"; cat $here/sad/${d}_dump.sad; } > sad_$d.sad
  $GS sad_$d.sad < /dev/null > sad_$d.log 2>&1
done
# Bmad conversion
{ cat ${base}_lat.sad; echo "FFS USE=$line;"; } > ${base}_conv.sad
cat > sad_to_bmad.params <<PAR
sad_lattice_file = "${base}_conv.sad"
bmad_lattice_file = "${base}.bmad"
lattice_geometry = "closed"
patch_for_fshift = "MAYBE"
sad_to_bmad_postprocess_exe = "$ACC_ROOT_DIR/production/bin/sad_to_bmad_postprocess"
calc_fshift_for = 'bmad'
ignore_marker_offsets = False
header_lines = ''' '''
footer_lines = ''' '''
PAR
python3 $ACC_ROOT_DIR/util_programs/sad_to_bmad/sad_to_bmad.py sad_to_bmad.params > convert.log 2>&1
# Tao
$here/tao_dump.sh ${base}.bmad bmad_twiss.txt
$here/tao_mat_dump.sh ${base}.bmad bmad_mat.txt
# Compare
python3 $here/compare_twiss.py sad_twiss.dat bmad_twiss.txt cmp_twiss.csv | tee compare_twiss.txt
python3 $here/compare_mat.py sad_mat.dat bmad_mat.txt 30 > compare_mat.txt
echo "element-matrix comparison: $work/compare_mat.txt"
