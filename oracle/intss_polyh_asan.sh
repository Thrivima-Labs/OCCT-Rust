#!/bin/sh
# AddressSanitizer run of the IntPolyh oracles. The IntPolyh sources and the polyhedron that gives
# IntPolyh_Tools::ComputeDeflection are compiled into the oracle with -fsanitize=address, so ASan sees their heap
# accesses (the IntPolyh_Array growth and stale reuse in particular); the rest comes from the installed release
# libraries. No_Exception as in the release build.
#   oracle/intss_polyh_asan.sh [outdir]   (default /tmp/intss-polyh-asan); prints each oracle's ASan verdict and
#   whether its output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-polyh-asan}
mkdir -p "$D"
P=$R/ModelingAlgorithms/TKGeomAlgo/IntPolyh
SRC="$P/IntPolyh_Couple.cxx $P/IntPolyh_Edge.cxx $P/IntPolyh_Intersection.cxx $P/IntPolyh_MaillageAffinage.cxx
 $P/IntPolyh_Point.cxx $P/IntPolyh_SectionLine.cxx $P/IntPolyh_StartPoint.cxx $P/IntPolyh_Tools.cxx
 $P/IntPolyh_Triangle.cxx $R/ModelingAlgorithms/TKGeomAlgo/IntCurveSurface/IntCurveSurface_ThePolyhedronOfHInter.cxx"
for n in intss_polyh intss_polyh_mail; do
  g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception -I"$O/include/opencascade" -I"$P" \
    -Wno-deprecated-declarations -Wno-cpp "$H/oracle/$n.cpp" $SRC -o "$D/$n" -L"$O/lib" \
    -Wl,--disable-new-dtags,-rpath,"$O/lib" -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep -lTKGeomAlgo \
    -lTKTopAlgo -lTKPrim
  if "$D/$n" > "$D/$n.json" 2> "$D/$n.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$n.err)"; fi
  if cmp -s "$D/$n.json" "$H/goldens/$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "$n: $v, $g"
done
