#!/bin/sh
# AddressSanitizer runs of the occt-approx2 oracles. The OCCT sources under test (AdvApprox, PLib_JacobiPolynomial,
# PLib, math_Uzawa, AppParCurves_ResolConstraint, Approx_SameParameter, Approx_CurveOnSurface, Adaptor3d_CurveOnSurface, Extrema locate, BSplCLib, math, the
# polynomial-to-poles converter) are compiled into the oracle with -fsanitize=address,undefined so the sanitizers
# see them; the rest comes from the installed release libraries. No_Exception as in the release build.
#   oracle/approx2_asan.sh [outdir]   (default /tmp/approx2-asan); prints each oracle's verdict and whether its
#   output equals the golden.
# ASan does not see reads of uninitialised stack memory (Approx_SameParameter::IncreaseInitialNbSamples, see
# docs/occt-approx2.md): the oracle detects those cases itself and leaves them out ("ub").
set -e
O=$HOME/.local/opt/occt-8.0.2
R=$HOME/Documents/occt-rs-ref/occt-8.0.2/src
H=$(cd "$(dirname "$0")/.." && pwd)
D=${1:-/tmp/approx2-asan}
mkdir -p "$D"
ADV="AdvApprox_ApproxAFunction.cxx AdvApprox_SimpleApprox.cxx AdvApprox_DichoCutting.cxx AdvApprox_PrefCutting.cxx
 AdvApprox_PrefAndRec.cxx PLib_JacobiPolynomial.cxx PLib.cxx Convert_CompPolynomialToPoles.cxx
 BSplCLib.cxx BSplCLib_1.cxx BSplCLib_2.cxx BSplCLib_3.cxx BSplCLib_BzSyntaxes.cxx math_Gauss.cxx math_Recipes.cxx"
SP="Approx_SameParameter.cxx Adaptor3d_CurveOnSurface.cxx GeomLib_MakeCurvefromApprox.cxx Geom2dAdaptor.cxx"
COS="Approx_CurveOnSurface.cxx Adaptor3d_HSurfaceTool.cxx Approx_Curve3d.cxx Approx_Curve2d.cxx GeomLib.cxx"
build() {
  n=$1; shift
  s=""
  inc=""
  for f in "$@"; do p=$(find "$R" -name "$f" | head -1); s="$s $p"; inc="$inc -I$(dirname "$p")"; done
  g++ -O1 -g -fsanitize=address,undefined -fno-sanitize=vptr -std=c++17 -ffp-contract=off -DNo_Exception \
    -I"$O/include/opencascade" $inc -Wno-deprecated-declarations -Wno-cpp \
    "$H/oracle/$n.cpp" $s -o "$D/$n" -L"$O/lib" -Wl,--disable-new-dtags,-rpath,"$O/lib" \
    -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep -lTKGeomAlgo -lTKTopAlgo -lTKPrim -lTKBO -lTKBool \
    -lTKShHealing -lTKMesh -lTKFillet -lTKOffset
}
NAMES=${NAMES:-"approx2_adv approx2_plib approx2_sameparam approx2_cos approx2_curve approx2_geomlib approx2_resol"}
for n in $NAMES; do
  case $n in
    approx2_adv | approx2_plib) build $n $ADV PLib_HermitJacobi.cxx ;;
    approx2_sameparam) build $n $ADV $SP ;;
    approx2_resol) build $n math_Uzawa.cxx math_Crout.cxx AppParCurves.cxx AppDef_ResConstraintOfMyGradientOfCompute_0.cxx ;;
    approx2_cos) build $n $ADV $SP $COS ;;
    *) build $n $ADV $SP $COS ;;
  esac
done
for n in $NAMES; do
  if UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 "$D/$n" > "$D/$n.json" 2> "$D/$n.err"; then v="ASan/UBSan clean"; else v="ASan/UBSan FAILED (see $D/$n.err)"; fi
  if cmp -s "$D/$n.json" "$H/goldens/$n.json"; then g="output = golden"; else g="output differs from golden"; fi
  echo "$n: $v, $g"
done
