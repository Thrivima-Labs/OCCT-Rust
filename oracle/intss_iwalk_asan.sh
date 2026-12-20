#!/bin/sh
# AddressSanitizer run of the occt-intss "iwalk" oracles (intss_iwalk, intss_iwalk_imp). The ported sources and
# what they call on the hot path (IntPatch_TheIWalking with its IWLine, IntPatch_ImpPrmIntersection,
# IntPatch_RstInt, IntPatch_SpecialPoints, IntPatch_WLine/RLine/PointLine/Point, IntSurf_LineOn2S and the start
# point searches of intss_tools_asan.sh, math_FunctionSetRoot, TopTrans_CurveTransition) are compiled into each
# oracle with -fsanitize=address; the rest comes from the installed release libraries. No_Exception as in the
# release build.
#   oracle/intss_iwalk_asan.sh [outdir]   (default /tmp/intss-iwalk-asan); prints each oracle's ASan verdict and
#   whether its output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-iwalk-asan}
mkdir -p "$D"
P=$R/ModelingAlgorithms/TKGeomAlgo/IntPatch
S=$R/ModelingAlgorithms/TKGeomAlgo/IntSurf
G=$R/ModelingData/TKG3d/Adaptor3d
M=$R/FoundationClasses/TKMath/math
T=$(dirname "$(find "$R" -name TopTrans_CurveTransition.cxx | head -1)")
SRC="$P/IntPatch_TheIWalking_0.cxx $P/IntPatch_TheIWLineOfTheIWalking_0.cxx $P/IntPatch_ImpPrmIntersection.cxx
 $P/IntPatch_RstInt.cxx $P/IntPatch_SpecialPoints.cxx $P/IntPatch_WLine.cxx $P/IntPatch_RLine.cxx
 $P/IntPatch_PointLine.cxx $P/IntPatch_Point.cxx $P/IntPatch_TheSOnBounds_0.cxx $P/IntPatch_TheSearchInside_0.cxx
 $P/IntPatch_TheSurfFunction_0.cxx $P/IntPatch_ArcFunction.cxx $S/IntSurf_LineOn2S.cxx $S/IntSurf_PntOn2S.cxx
 $S/IntSurf_PathPoint.cxx $S/IntSurf_Quadric.cxx $S/IntSurf.cxx $G/Adaptor3d_TopolTool.cxx
 $M/math_FunctionSetRoot.cxx $T/TopTrans_CurveTransition.cxx"
for f in $SRC; do [ -f "$f" ] || { echo "missing $f"; exit 1; }; done
for f in $SRC; do
  o="$D/$(basename "$f" .cxx).o"
  [ -f "$o" ] || g++ -c -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception \
    -I"$O/include/opencascade" -I"$P" -I"$S" -I"$G" -I"$M" -I"$T" -I"$R/ModelingAlgorithms/TKGeomAlgo/IntWalk" \
    -I"$R/ModelingAlgorithms/TKGeomAlgo/IntStart" -I"$R/ModelingAlgorithms/TKGeomAlgo/IntImp" \
    -Wno-deprecated-declarations -Wno-cpp "$f" -o "$o"
done
for n in intss_iwalk intss_iwalk_imp; do
  g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception -I"$O/include/opencascade" \
    -I"$H/oracle" -Wno-deprecated-declarations -Wno-cpp "$H/oracle/$n.cpp" "$D"/*.o -o "$D/$n" \
    -L"$O/lib" -Wl,--disable-new-dtags,-rpath,"$O/lib" -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep \
    -lTKGeomAlgo -lTKTopAlgo -lTKPrim
  if "$D/$n" > "$D/$n.json" 2> "$D/$n.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$n.err)"; fi
  if cmp -s "$D/$n.json" "$H/goldens/$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "$n: $v, $g"
done
