#!/bin/sh
# AddressSanitizer run of the occt-intss walk oracle. The OCCT sources that do the work (IntWalk_PWalking,
# IntWalk_TheInt2S, IntWalk_TheFunctionOfTheInt2S, IntImp_ComputeTangence, math_FunctionSetRoot,
# math_NewtonFunctionSetRoot, Extrema_GenLocateExtPS, Extrema_FuncPSNorm) are compiled into the oracle with
# -fsanitize=address, so ASan sees their heap and stack accesses; the rest comes from the installed release
# libraries. No_Exception as in the release build.
#   oracle/intss_walk_asan.sh [outdir]   (default /tmp/intss-walk-asan); prints the ASan verdict for both goldens
#   and whether the output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/intss-walk-asan}
mkdir -p "$D"
SRC="IntWalk_PWalking.cxx IntWalk_TheInt2S_0.cxx IntWalk_TheFunctionOfTheInt2S_0.cxx IntImp_ComputeTangence.cxx
 math_FunctionSetRoot.cxx math_NewtonFunctionSetRoot.cxx Extrema_GenLocateExtPS.cxx Extrema_FuncPSNorm.cxx"
s=""
for f in $SRC; do s="$s $(find "$R" -name "$f" | head -1)"; done
g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception -I"$O/include/opencascade" \
  -I"$R/ModelingAlgorithms/TKGeomAlgo/IntWalk" -I"$R/ModelingAlgorithms/TKGeomAlgo/IntImp" \
  -I"$R/FoundationClasses/TKMath/math" -I"$R/ModelingData/TKGeomBase/Extrema" -Wno-deprecated-declarations -Wno-cpp \
  "$H/oracle/intss_walk.cpp" $s -o "$D/intss_walk" -L"$O/lib" -Wl,--disable-new-dtags,-rpath,"$O/lib" \
  -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep -lTKGeomAlgo -lTKTopAlgo
for mode in "" hard; do
  n=intss_walk${mode:+_$mode}
  if [ -z "$mode" ]; then a=16; else a=12; fi
  if OMP_NUM_THREADS=1 "$D/intss_walk" $a $mode > "$D/$n.json" 2> "$D/$n.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$n.err)"; fi
  if cmp -s "$D/$n.json" "$H/goldens/$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "$n: $v, $g"
done
