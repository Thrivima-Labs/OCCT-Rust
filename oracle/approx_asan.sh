#!/bin/sh
# AddressSanitizer runs of the occt-approx oracles. The OCCT sources that do the work (AppParCurves/AppDef/Approx
# instantiations, math, BSplCLib, PLib) are compiled into the oracle with -fsanitize=address, so ASan sees their
# heap accesses; the rest comes from the installed release libraries. No_Exception as in the release build.
#   oracle/approx_asan.sh [outdir]   (default /tmp/approx-asan); prints each oracle's ASan verdict and whether its
#   output equals the golden.
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/approx-asan}
mkdir -p "$D"
COMMON="AppParCurves.cxx AppParCurves_MultiBSpCurve.cxx AppParCurves_MultiCurve.cxx AppParCurves_MultiPoint.cxx
 math_Recipes.cxx math_Householder.cxx math_BFGS.cxx math_Gauss.cxx math_Crout.cxx math_BrentMinimum.cxx
 math_BracketMinimum.cxx AppDef_MyLineTool.cxx AppDef_MultiLine.cxx AppDef_MultiPointConstraint.cxx
 BSplCLib.cxx BSplCLib_1.cxx BSplCLib_2.cxx BSplCLib_3.cxx BSplCLib_BzSyntaxes.cxx PLib.cxx"
FIT="AppDef_TheLeastSquares_0.cxx AppDef_BSplineCompute_0.cxx AppDef_MyGradientbisOfBSplineCompute_0.cxx
 AppDef_MyBSplGradientOfBSplineCompute_0.cxx AppDef_ParFunctionOfMyGradientbisOfBSplineCompute_0.cxx
 AppDef_BSpParFunctionOfMyBSplGradientOfBSplineCompute_0.cxx AppDef_Gradient_BFGSOfMyGradientbisOfBSplineCompute_0.cxx
 AppDef_BSpGradient_BFGSOfMyBSplGradientOfBSplineCompute_0.cxx AppDef_ParLeastSquareOfMyGradientbisOfBSplineCompute_0.cxx
 AppDef_BSpParLeastSquareOfMyBSplGradientOfBSplineCompute_0.cxx GeomAPI_PointsToBSpline.cxx Geom2dAPI_PointsToBSpline.cxx"
CL="AppDef_Compute_0.cxx AppDef_MyGradientOfCompute_0.cxx AppDef_ParFunctionOfMyGradientOfCompute_0.cxx
 AppDef_Gradient_BFGSOfMyGradientOfCompute_0.cxx AppDef_ParLeastSquareOfMyGradientOfCompute_0.cxx
 AppDef_ResConstraintOfMyGradientOfCompute_0.cxx Approx_MCurvesToBSpCurve.cxx Convert_CompBezierCurvesToBSplineCurve.cxx
 Convert_CompBezierCurves2dToBSplineCurve2d.cxx"
build() {
  n=$1; shift
  s=""
  for f in "$@"; do s="$s $(find "$R" -name "$f" | head -1)"; done
  g++ -O1 -g -fsanitize=address -std=c++17 -ffp-contract=off -DNo_Exception -I"$O/include/opencascade" \
    -I"$R/ModelingData/TKGeomBase/AppParCurves" -I"$R/ModelingData/TKGeomBase/Approx" \
    -I"$R/ModelingData/TKGeomBase/AppDef" -I"$R/FoundationClasses/TKMath/BSplCLib" \
    -I"$R/FoundationClasses/TKMath/PLib" -I"$R/FoundationClasses/TKMath/math" -I"$R/FoundationClasses/TKMath/Convert" -Wno-deprecated-declarations -Wno-cpp \
    "$H/oracle/$n.cpp" $s -o "$D/$n" -L"$O/lib" -Wl,--disable-new-dtags,-rpath,"$O/lib" \
    -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep -lTKGeomAlgo -lTKTopAlgo
}
build approx_interp $COMMON GeomAPI_Interpolate.cxx Geom2dAPI_Interpolate.cxx
build approx_lsq $COMMON AppDef_TheLeastSquares_0.cxx
build approx_fit $COMMON $FIT
build approx_cl $COMMON $CL
build approx_surf $COMMON $FIT GeomAPI_PointsToBSplineSurface.cxx
for n in approx_interp approx_lsq approx_fit approx_cl approx_surf; do
  if "$D/$n" > "$D/$n.json" 2> "$D/$n.err"; then v="ASan clean"; else v="ASan FAILED (see $D/$n.err)"; fi
  if cmp -s "$D/$n.json" "$H/goldens/$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "$n: $v, $g"
done
