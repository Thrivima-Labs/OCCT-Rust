#!/bin/sh
# AddressSanitizer run of the occt-intss "model" oracles (intss_model, intss_model pl, intss_model poly,
# intss_model_sp, intss_model_a2w). The ported sources (IntPatch_Point, Line, PointLine, GLine, ALine, RLine, WLine,
# Polygo, PolyLine, PolyArc, SpecialPoints, ALineToWLine) and what they call on the hot path (IntAna_Curve,
# IntSurf_LineOn2S, PntOn2S, Quadric, IntSurf::SetPeriod, Intf_Polygon2d) are compiled into each oracle with
# -fsanitize=address; the rest comes from the installed release libraries. No_Exception as in the release build,
# so header checks (NCollection_Sequence::Value...) do not throw in the sources under test. The oracles' own files
# are compiled without No_Exception, as the oracles are: they catch the inline checks of FirstPoint/LastPoint and
# Vertex on out-of-range indices (the "fi"/"li" -1 of the goldens), which release OCCT would read out of bounds.
# Their file comes first on the link line, so its (throwing) copies of the inline functions are the ones kept.
#   oracle/intss_model_asan.sh [outdir]   (default /tmp/intss-model-asan; removed at the end unless KEEP=1);
#   prints each oracle's ASan verdict and whether its output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-model-asan}
mkdir -p "$D"
P=$R/ModelingAlgorithms/TKGeomAlgo/IntPatch
S=$R/ModelingAlgorithms/TKGeomAlgo/IntSurf
A=$R/ModelingData/TKGeomBase/IntAna
F=$R/ModelingAlgorithms/TKGeomAlgo/Intf
SRC="$P/IntPatch_Point.cxx $P/IntPatch_Line.cxx $P/IntPatch_PointLine.cxx $P/IntPatch_GLine.cxx $P/IntPatch_ALine.cxx
 $P/IntPatch_RLine.cxx $P/IntPatch_WLine.cxx $P/IntPatch_Polygo.cxx $P/IntPatch_PolyLine.cxx $P/IntPatch_PolyArc.cxx
 $P/IntPatch_SpecialPoints.cxx $P/IntPatch_ALineToWLine.cxx $A/IntAna_Curve.cxx $S/IntSurf_LineOn2S.cxx
 $S/IntSurf_PntOn2S.cxx $S/IntSurf_Quadric.cxx $S/IntSurf.cxx $F/Intf_Polygon2d.cxx"
for f in $SRC; do [ -f "$f" ] || { echo "missing $f"; exit 1; }; done
for f in $SRC; do
  o="$D/$(basename "$f" .cxx).o"
  [ -f "$o" ] || g++ -c -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception \
    -I"$O/include/opencascade" -I"$P" -I"$S" -I"$A" -I"$F" -Wno-deprecated-declarations -Wno-cpp "$f" -o "$o"
done
for n in intss_model intss_model_sp intss_model_a2w; do
  g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -I"$O/include/opencascade" \
    -Wno-deprecated-declarations -Wno-cpp "$H/oracle/$n.cpp" "$D"/*.o -o "$D/$n" \
    -L"$O/lib" -Wl,--disable-new-dtags,-rpath,"$O/lib" -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep \
    -lTKGeomAlgo -lTKTopAlgo -lTKPrim
done
run() {
  g=$1; shift
  if ASAN_OPTIONS=detect_leaks=0 "$@" > "$D/$g.json" 2> "$D/$g.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$g.err)"; fi
  if cmp -s "$D/$g.json" "$H/goldens/$g.json"; then c="output = golden"; else c="output differs from golden"; fi
  echo "$g: $v, $c"
  rm -f "$D/$g.json"
}
run intss_model "$D/intss_model"
run intss_model_pl "$D/intss_model" pl
run intss_model_poly "$D/intss_model" poly
run intss_model_sp "$D/intss_model_sp"
run intss_model_a2w "$D/intss_model_a2w"
[ "${KEEP:-0}" = 1 ] || rm -rf "$D"
