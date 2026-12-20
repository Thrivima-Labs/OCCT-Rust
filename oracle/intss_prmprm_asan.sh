#!/bin/sh
# AddressSanitizer run of the occt-intss PrmPrm oracle. The OCCT sources that do the work (IntPatch_PrmPrm-
# Intersection with its T3Bits, IntPatch_RstInt, IntPatch_CSFunction, IntPatch_CurvIntSurf, IntPatch_WLineTool,
# IntPatch_SpecialPoints, IntPatch_PolyLine, IntPatch_PolyArc, IntPatch_Polygo, Intf_InterferencePolygon2d,
# IntWalk_PWalking, IntWalk_TheInt2S, IntWalk_TheFunctionOfTheInt2S, IntImp_ComputeTangence, IntPolyh_Intersection,
# IntPolyh_MaillageAffinage, IntPolyh_Triangle, math_FunctionSetRoot) are compiled into the oracle with
# -fsanitize=address, so ASan sees their heap and stack accesses; the rest comes from the installed release
# libraries. No_Exception as in the release build.
#   oracle/intss_prmprm_asan.sh [outdir]   (default /tmp/intss-prmprm-asan); prints the ASan verdict for every
#   golden and whether the output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-prmprm-asan}
mkdir -p "$D"
SRC="IntPatch_PrmPrmIntersection.cxx IntPatch_PrmPrmIntersection_T3Bits.cxx IntPatch_RstInt.cxx IntPatch_CSFunction.cxx
 IntPatch_CurvIntSurf_0.cxx IntPatch_WLineTool.cxx IntPatch_SpecialPoints.cxx IntPatch_PolyLine.cxx IntPatch_PolyArc.cxx
 IntPatch_Polygo.cxx Intf_InterferencePolygon2d.cxx IntWalk_PWalking.cxx IntWalk_TheInt2S_0.cxx
 IntWalk_TheFunctionOfTheInt2S_0.cxx IntImp_ComputeTangence.cxx IntPolyh_Intersection.cxx IntPolyh_MaillageAffinage.cxx
 IntPolyh_Triangle.cxx math_FunctionSetRoot.cxx"
s=""
inc=""
for f in $SRC; do p=$(find "$R" -name "$f" | head -1); s="$s $p"; inc="$inc -I$(dirname "$p")"; done
g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception -I"$O/include/opencascade" $inc \
  -Wno-deprecated-declarations -Wno-cpp "$H/oracle/intss_prmprm.cpp" $s -o "$D/intss_prmprm" -L"$O/lib" \
  -Wl,--disable-new-dtags,-rpath,"$O/lib" \
  -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep -lTKGeomAlgo -lTKTopAlgo
part=0
for n in intss_prmprm intss_prmprm_q intss_prmprm_lst intss_prmprm_grid intss_prmprm_b intss_prmprm_q2 intss_prmprm_wlt \
  intss_prmprm_tz; do
  if OMP_NUM_THREADS=1 "$D/intss_prmprm" "$part" > "$D/$n.json" 2> "$D/$n.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$n.err)"; fi
  if cmp -s "$D/$n.json" "$H/goldens/$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "$n: $v, $g"
  part=$((part + 1))
done
