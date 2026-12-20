// Benchmark pair for occt-brepfill vs OCCT 8.0.2.
// Identical splitmix64 inputs, single thread, best of 5 runs, prints checksum.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "oracle.hxx"

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepGProp.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <GProp_GProps.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

static TopoDS_Wire make_rect(double z, double hx, double hy) {
  BRepBuilderAPI_MakeWire mw;
  gp_Pnt p1(-hx, -hy, z), p2(hx, -hy, z), p3(hx, hy, z), p4(-hx, hy, z);
  mw.Add(BRepBuilderAPI_MakeEdge(p1, p2).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p2, p3).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p3, p4).Edge());
  mw.Add(BRepBuilderAPI_MakeEdge(p4, p1).Edge());
  return mw.Wire();
}

static TopoDS_Wire make_circle(double z, double r) {
  gp_Circ c(gp_Ax2(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)), r);
  BRepBuilderAPI_MakeWire mw(BRepBuilderAPI_MakeEdge(c).Edge());
  return mw.Wire();
}

static double vol(const TopoDS_Shape& s) {
  GProp_GProps p;
  BRepGProp::VolumeProperties(s, p);
  return p.Mass();
}

int main() {
  constexpr int N = 50;
  constexpr int ROUNDS = 5;

  double best_ms = 1e30;
  double checksum = 0.0;

  for (int r = 0; r < ROUNDS; ++r) {
    oracle::Rng rng(0xB4EF111122334455ULL);
    double sum = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < N; ++i) {
      double h = rng.uniform(3.0, 9.0);
      double r1 = rng.uniform(1.0, 2.5);
      double r2 = rng.uniform(0.8, 2.2);
      double r3 = rng.uniform(0.5, 1.8);

      // 1. Ruled frustum loft
      {
        BRepOffsetAPI_ThruSections ts(true, true, 1.0e-6);
        ts.AddWire(make_rect(0.0, r1, r2));
        ts.AddWire(make_rect(h, r2, r3));
        ts.Build();
        if (ts.IsDone()) sum += vol(ts.Shape());
      }
      // 2. Smooth 3-circle loft
      {
        BRepOffsetAPI_ThruSections ts(true, false, 1.0e-4);
        ts.AddWire(make_circle(0.0, r1));
        ts.AddWire(make_circle(h * 0.5, r2));
        ts.AddWire(make_circle(h, r3));
        ts.Build();
        if (ts.IsDone()) sum += vol(ts.Shape());
      }
      // 3. MakePipe arc + rectangle face -> solid
      {
        gp_Circ sp(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5.0);
        TopoDS_Wire spine = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(sp, 0.0, M_PI / 2.0).Edge()).Wire();
        BRepBuilderAPI_MakeWire mw;
        double dx = 0.4 * r1, dz = 0.4 * r3;
        gp_Pnt q1(5.0 - dx, 0, -dz), q2(5.0 + dx, 0, -dz), q3(5.0 + dx, 0, dz), q4(5.0 - dx, 0, dz);
        mw.Add(BRepBuilderAPI_MakeEdge(q1, q2).Edge());
        mw.Add(BRepBuilderAPI_MakeEdge(q2, q3).Edge());
        mw.Add(BRepBuilderAPI_MakeEdge(q3, q4).Edge());
        mw.Add(BRepBuilderAPI_MakeEdge(q4, q1).Edge());
        TopoDS_Face prof = BRepBuilderAPI_MakeFace(mw.Wire(), true).Face();
        BRepOffsetAPI_MakePipe mp(spine, prof);
        if (mp.IsDone()) sum += vol(mp.Shape());
      }
      // 4. MakePipeShell 3 circles along line
      {
        TopoDS_Wire spine = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(0, 0, h)).Edge()).Wire();
        BRepOffsetAPI_MakePipeShell ps(spine);
        ps.Add(make_circle(0.0, r1), false, false);
        ps.Add(make_circle(h * 0.5, r2), false, false);
        ps.Add(make_circle(h, r3), false, false);
        ps.Build();
        if (ps.IsDone() && ps.MakeSolid()) sum += vol(ps.Shape());
      }
    }
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    best_ms = std::min(best_ms, ms);
    checksum = sum;
  }
  std::printf("occt-cpp: n=%d best_ms=%.3f checksum=%.12f\n", N, best_ms, checksum);
  return 0;
}
