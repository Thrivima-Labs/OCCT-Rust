#!/bin/sh
# AddressSanitizer run of the IntPatch_ImpImpIntersection oracle. The ImpImp sources and what they call on the hot
# path (IntPatch_ImpImpIntersection*.cxx, the boundary search IntPatch_TheSOnBounds with IntPatch_ArcFunction and
# IntPatch_HInterTool, the data model IntPatch_Point/GLine/ALine/RLine/WLine, IntSurf_Quadric, IntAna_QuadQuadGeo
# and IntAna_IntQuadQuad, IntAna_Curve) are compiled into the oracle with -fsanitize=address, so ASan sees their heap
# accesses; the rest comes from the installed release libraries. No_Exception as in the release build.
#   oracle/intss_impimp_asan.sh [outdir]   (default /tmp/intss-impimp-asan); prints each part's ASan verdict and
#   whether its output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-impimp-asan}
mkdir -p "$D"
P=$R/ModelingAlgorithms/TKGeomAlgo/IntPatch
A=$R/ModelingData/TKGeomBase/IntAna
S=$R/ModelingAlgorithms/TKGeomAlgo/IntSurf
SRC="$P/IntPatch_ImpImpIntersection.cxx $P/IntPatch_TheSOnBounds_0.cxx $P/IntPatch_ArcFunction.cxx
 $P/IntPatch_HInterTool.cxx $P/IntPatch_Point.cxx $P/IntPatch_GLine.cxx $P/IntPatch_ALine.cxx $P/IntPatch_RLine.cxx
 $P/IntPatch_WLine.cxx $P/IntPatch_PointLine.cxx $P/IntPatch_Line.cxx $P/IntPatch_ThePathPointOfTheSOnBounds_0.cxx
 $P/IntPatch_TheSegmentOfTheSOnBounds_0.cxx $S/IntSurf_Quadric.cxx $S/IntSurf_LineOn2S.cxx $S/IntSurf.cxx
 $A/IntAna_QuadQuadGeo.cxx $A/IntAna_IntQuadQuad.cxx $A/IntAna_Curve.cxx"
for f in $SRC; do [ -f "$f" ] || { echo "missing $f"; exit 1; }; done
g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception -I"$O/include/opencascade" -I"$P" \
  -I"$A" -I"$S" -I"$R/ModelingAlgorithms/TKGeomAlgo/IntStart" -Wno-deprecated-declarations -Wno-cpp \
  "$H/oracle/intss_impimp.cpp" $SRC -o "$D/intss_impimp" -L"$O/lib" \
  -Wl,--disable-new-dtags,-rpath,"$O/lib" -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep -lTKGeomAlgo \
  -lTKTopAlgo -lTKPrim
for p in 0 1 2 3; do
  case $p in 0) n=intss_impimp;; 1) n=intss_impimp_ct;; 2) n=intss_impimp_cycy;; 3) n=intss_impimp_cycy2;; esac
  if "$D/intss_impimp" $p > "$D/$n.json" 2> "$D/$n.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$n.err)"; fi
  if cmp -s "$D/$n.json" "$H/goldens/$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "$n: $v, $g"
done
