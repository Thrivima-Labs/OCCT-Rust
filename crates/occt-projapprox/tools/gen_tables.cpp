// Writes OCCT 8.0.2's AppCont_ContMatrices tables (the .pxx literals as the C++ compiler rounds them) as raw
// little-endian doubles into src/app_cont/tables/. Build and run from the crate directory:
//   g++ -O0 -std=c++17 -I$HOME/Documents/occt-rs-ref/occt-8.0.2/src/ModelingData/TKGeomBase/AppCont tools/gen_tables.cpp -o /tmp/gen_tables && /tmp/gen_tables
#include <cstdio>
#include <AppCont_ContMatrices_BB.pxx>
#include <AppCont_ContMatrices_InvM.pxx>
#include <AppCont_ContMatrices_IBP.pxx>
#include <AppCont_ContMatrices_IBT.pxx>
#include <AppCont_ContMatrices_VB.pxx>
using namespace AppCont_ContMatrices;
template <size_t N> void dump(const char *name, const double (&a)[N]) {
  char path[256];
  std::snprintf(path, sizeof path, "src/app_cont/tables/%s.bin", name);
  FILE *f = std::fopen(path, "wb");
  std::fwrite(a, sizeof(double), N, f);
  std::fclose(f);
  std::printf("%s %zu\n", name, N);
}
int main() {
  dump("bb", THE_BBMATRIX_DATA);
  dump("invm", THE_INV_MMATRIX_DATA);
  dump("ibp", THE_IBPMATRIX_DATA);
  dump("ibt", THE_IBTMATRIX_DATA);
  dump("vb", THE_VBMATRIX_DATA);
}
