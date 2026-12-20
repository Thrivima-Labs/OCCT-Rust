#!/bin/sh
# AddressSanitizer run of the occt-intss "tools" oracles (intss_tools_{quad,surf,arc,sob,inside}). The ported
# sources and what they call on the hot path (IntSurf_Quadric, IntSurf::MakeTransition/SetPeriod, IntSurf path and
# interior points, Adaptor3d_TopolTool, Adaptor3d_HSurfaceTool, Adaptor3d_CurveOnSurface, IntPatch_HInterTool,
# IntPatch_HCurve2dTool, IntPatch_ArcFunction, IntPatch_TheSOnBounds with its path point and segment,
# IntPatch_TheSearchInside, IntPatch_TheSurfFunction, IntCurveSurface_HInter, math_FunctionAllRoots/Sample) are
# compiled into each oracle with -fsanitize=address; the rest comes from the installed release libraries.
# No_Exception as in the release build.
#   oracle/intss_tools_asan.sh [outdir]   (default /tmp/intss-tools-asan); prints each oracle's ASan verdict and
#   whether its output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-tools-asan}
mkdir -p "$D"
P=$R/ModelingAlgorithms/TKGeomAlgo/IntPatch
S=$R/ModelingAlgorithms/TKGeomAlgo/IntSurf
C=$R/ModelingAlgorithms/TKGeomAlgo/IntCurveSurface
G=$R/ModelingData/TKG3d/Adaptor3d
M=$R/FoundationClasses/TKMath/math
SRC="$S/IntSurf_Quadric.cxx $S/IntSurf.cxx $S/IntSurf_PathPoint.cxx $S/IntSurf_InteriorPoint.cxx
 $S/IntSurf_Transition.cxx $G/Adaptor3d_TopolTool.cxx $G/Adaptor3d_HSurfaceTool.cxx $G/Adaptor3d_CurveOnSurface.cxx
 $P/IntPatch_HInterTool.cxx $P/IntPatch_HCurve2dTool.cxx $P/IntPatch_ArcFunction.cxx $P/IntPatch_TheSOnBounds_0.cxx
 $P/IntPatch_ThePathPointOfTheSOnBounds_0.cxx $P/IntPatch_TheSegmentOfTheSOnBounds_0.cxx
 $P/IntPatch_TheSearchInside_0.cxx $P/IntPatch_TheSurfFunction_0.cxx $C/IntCurveSurface_HInter.cxx
 $C/IntCurveSurface_Intersection.cxx $M/math_FunctionAllRoots.cxx $M/math_FunctionSample.cxx"
for f in $SRC; do [ -f "$f" ] || { echo "missing $f"; exit 1; }; done
# The sources once, as objects shared by the five oracles.
for f in $SRC; do
  o="$D/$(basename "$f" .cxx).o"
  [ -f "$o" ] || g++ -c -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception \
    -I"$O/include/opencascade" -I"$P" -I"$S" -I"$C" -I"$G" -I"$M" -I"$R/ModelingAlgorithms/TKGeomAlgo/IntStart" \
    -I"$R/ModelingAlgorithms/TKGeomAlgo/IntImp" -Wno-deprecated-declarations -Wno-cpp "$f" -o "$o"
done
for n in quad surf arc sob inside; do
  g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception -I"$O/include/opencascade" \
    -Wno-deprecated-declarations -Wno-cpp "$H/oracle/intss_tools_$n.cpp" "$D"/*.o -o "$D/intss_tools_$n" \
    -L"$O/lib" -Wl,--disable-new-dtags,-rpath,"$O/lib" -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep \
    -lTKGeomAlgo -lTKTopAlgo -lTKPrim
  if "$D/intss_tools_$n" > "$D/intss_tools_$n.json" 2> "$D/intss_tools_$n.err"; then v="ASan clean"; else v="ASan FAILED (see $D/intss_tools_$n.err)"; fi
  if cmp -s "$D/intss_tools_$n.json" "$H/goldens/intss_tools_$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "intss_tools_$n: $v, $g"
done
