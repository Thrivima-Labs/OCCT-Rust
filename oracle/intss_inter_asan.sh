#!/bin/sh
# AddressSanitizer run of the IntPatch_Intersection oracle. The dispatcher and what it runs (IntPatch_Intersection,
# ImpImp with its boundary search, ALineToWLine, WLineTool, SpecialPoints, ImpPrm, PrmPrm, RstInt, the line model,
# IntSurf, IntAna's quadric intersections, IntWalk_PWalking and IntPolyh) are compiled into the oracle with
# -fsanitize=address, so ASan sees their heap accesses; the rest comes from the installed release libraries.
# No_Exception as in the release build.
#   oracle/intss_inter_asan.sh [outdir]   (default /tmp/intss-inter-asan); prints each part's ASan verdict and
#   whether its output equals the golden. KEEP=1 keeps the build directory.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-inter-asan}
mkdir -p "$D"
G=$R/ModelingAlgorithms/TKGeomAlgo
P=$G/IntPatch
S=$G/IntSurf
W=$G/IntWalk
Y=$G/IntPolyh
A=$R/ModelingData/TKGeomBase/IntAna
F=$G/Intf
SRC="$P/IntPatch_Intersection.cxx $P/IntPatch_ImpImpIntersection.cxx $P/IntPatch_TheSOnBounds_0.cxx
 $P/IntPatch_ArcFunction.cxx $P/IntPatch_HInterTool.cxx $P/IntPatch_ThePathPointOfTheSOnBounds_0.cxx
 $P/IntPatch_TheSegmentOfTheSOnBounds_0.cxx $P/IntPatch_ALineToWLine.cxx $P/IntPatch_WLineTool.cxx
 $P/IntPatch_SpecialPoints.cxx $P/IntPatch_ImpPrmIntersection.cxx $P/IntPatch_PrmPrmIntersection.cxx
 $P/IntPatch_PrmPrmIntersection_T3Bits.cxx $P/IntPatch_RstInt.cxx $P/IntPatch_CurvIntSurf_0.cxx
 $P/IntPatch_CSFunction.cxx $P/IntPatch_Point.cxx $P/IntPatch_Line.cxx $P/IntPatch_PointLine.cxx
 $P/IntPatch_GLine.cxx $P/IntPatch_ALine.cxx $P/IntPatch_RLine.cxx $P/IntPatch_WLine.cxx $S/IntSurf_Quadric.cxx
 $S/IntSurf_LineOn2S.cxx $S/IntSurf_PntOn2S.cxx $S/IntSurf.cxx $A/IntAna_QuadQuadGeo.cxx $A/IntAna_IntQuadQuad.cxx
 $A/IntAna_Curve.cxx $W/IntWalk_PWalking.cxx $(ls $Y/IntPolyh_*.cxx)"
for f in $SRC; do [ -f "$f" ] || { echo "missing $f"; exit 1; }; done
for f in $SRC; do
  o="$D/$(basename "$f" .cxx).o"
  [ -f "$o" ] || g++ -c -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception \
    -I"$O/include/opencascade" -I"$P" -I"$S" -I"$A" -I"$F" -I"$W" -I"$Y" -I"$G/IntStart" -I"$G/IntImp" \
    -Wno-deprecated-declarations -Wno-cpp "$f" -o "$o"
done
g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -I"$O/include/opencascade" \
  -Wno-deprecated-declarations -Wno-cpp "$H/oracle/intss_inter.cpp" "$D"/*.o -o "$D/intss_inter" \
  -L"$O/lib" -Wl,--disable-new-dtags,-rpath,"$O/lib" -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep \
  -lTKGeomAlgo -lTKTopAlgo -lTKPrim
p=0
for g in intss_inter_gg intss_inter_inf intss_inter_gp intss_inter_pp intss_inter_aux; do
  if ASAN_OPTIONS=detect_leaks=0 "$D/intss_inter" $p > "$D/$g.json" 2> "$D/$g.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$g.err)"; fi
  if cmp -s "$D/$g.json" "$H/goldens/$g.json"; then c="output = golden"; else c="output differs from golden"; fi
  echo "$g: $v, $c"
  rm -f "$D/$g.json"
  p=$((p + 1))
done
[ "${KEEP:-0}" = 1 ] || rm -rf "$D"
