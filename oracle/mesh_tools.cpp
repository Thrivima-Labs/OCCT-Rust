// Oracle for OCCT 8.0.2 TKMesh low-level geometry/classification/Delaunay tools:
//   - BRepMesh_GeomTool::{IntLinLin, IntSegSeg, SquareDeflectionOfSegment, Normal}
//   - BRepMesh_CircleTool::MakeCircle
//   - BRepMesh_Classifier::{RegisterWire, Perform}
//   - BRepMesh_Delaun (2D point sets)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.
#include "oracle.hxx"

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepMesh_CircleTool.hxx>
#include <BRepMesh_Classifier.hxx>
#include <BRepMesh_DataStructureOfDelaun.hxx>
#include <BRepMesh_Delaun.hxx>
#include <BRepMesh_GeomTool.hxx>
#include <BRepMesh_Vertex.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <NCollection_IncAllocator.hxx>
#include <NCollection_Sequence.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TopAbs_Orientation.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_XY.hxx>

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using oracle::arr;
using oracle::num;
using oracle::Out;
using oracle::Rng;
using oracle::str;

namespace {

std::string int_flag_name(BRepMesh_GeomTool::IntFlag f) {
  switch (f) {
    case BRepMesh_GeomTool::NoIntersection: return "NoIntersection";
    case BRepMesh_GeomTool::Cross: return "Cross";
    case BRepMesh_GeomTool::EndPointTouch: return "EndPointTouch";
    case BRepMesh_GeomTool::PointOnSegment: return "PointOnSegment";
    case BRepMesh_GeomTool::Glued: return "Glued";
    case BRepMesh_GeomTool::Same: return "Same";
  }
  return "Unknown";
}

void emit_int_lin_lin(Out& out, Rng& rng) {
  // Edge cases
  struct Case { double x1, y1, x2, y2, x3, y3, x4, y4; };
  std::vector<Case> cases = {
      {0, 0, 1, 1, 0, 1, 1, 0},
      {0, 0, 2, 0, 1, -1, 1, 1},
      {0, 0, 1, 0, 0, 1, 1, 1},           // parallel
      {0, 0, 2, 0, 1, 0, 3, 0},           // same line
      {0, 0, 0, 0, 0, 0, 1, 1},           // zero length
      {0, 0, 1e-16, 0, 0, 0, 0, 1e-16},   // tiny
      {1, 2, 5, 4, 2, 1, 4, 6},
  };
  for (int i = 0; i < 400; ++i) {
    cases.push_back({rng.uniform(-10, 10), rng.uniform(-10, 10),
                     rng.uniform(-10, 10), rng.uniform(-10, 10),
                     rng.uniform(-10, 10), rng.uniform(-10, 10),
                     rng.uniform(-10, 10), rng.uniform(-10, 10)});
  }
  for (const auto& c : cases) {
    gp_XY ip(0, 0);
    double params[2] = {0, 0};
    auto f = BRepMesh_GeomTool::IntLinLin(
        gp_XY(c.x1, c.y1), gp_XY(c.x2, c.y2),
        gp_XY(c.x3, c.y3), gp_XY(c.x4, c.y4),
        ip, params);
    std::ostringstream os;
    os << "{\"op\":\"int_lin_lin\",\"in\":"
       << arr({c.x1, c.y1, c.x2, c.y2, c.x3, c.y3, c.x4, c.y4})
       << ",\"flag\":" << str(int_flag_name(f));
    if (f == BRepMesh_GeomTool::Cross) {
      os << ",\"out\":" << arr({ip.X(), ip.Y(), params[0], params[1]});
    }
    os << "}";
    out.case_(os.str());
  }
}

void emit_int_seg_seg(Out& out, Rng& rng) {
  struct Case { double x1, y1, x2, y2, x3, y3, x4, y4; };
  std::vector<Case> cases = {
      {0, 0, 2, 2, 0, 2, 2, 0},       // cross
      {0, 0, 2, 0, 2, 0, 4, 0},       // end touch
      {0, 0, 2, 0, 2, 0, 2, 2},       // corner touch
      {0, 0, 4, 0, 2, 0, 2, 2},       // point on segment (T)
      {0, 0, 4, 0, 1, 0, 3, 0},       // overlapping collinear (glued)
      {0, 0, 2, 0, 1, 0, 3, 0},       // partial overlap collinear (glued)
      {0, 0, 2, 0, 0, 0, 2, 0},       // identical
      {0, 0, 2, 0, 2, 0, 0, 0},       // identical reversed
      {0, 0, 2, 0, 0, 1, 2, 1},       // parallel disjoint
      {0, 0, 1, 0, 2, 0, 3, 0},       // collinear disjoint
      {0, 0, 1, 0, 0.5, 0.5, 0.5, 2}, // non-intersecting cross
      {0, 0, 2, 0, 0, 0, 1, 0},       // shared endpoint + collinear inside
      {0, 0, 2, 0, 0, 0, 0.5, 0.5},   // shared endpoint angled
      {0, 0, 2, 0, 1e-8, 0, 1, 1},    // near-endpoint touch
      {0, 0, 2, 0, 1, 1e-8, 1, 2},    // near-segment touch
  };
  for (int i = 0; i < 150; ++i) {
    cases.push_back({rng.uniform(-5, 5), rng.uniform(-5, 5),
                     rng.uniform(-5, 5), rng.uniform(-5, 5),
                     rng.uniform(-5, 5), rng.uniform(-5, 5),
                     rng.uniform(-5, 5), rng.uniform(-5, 5)});
  }
  for (const auto& c : cases) {
    for (int m = 0; m < 4; ++m) {
      bool touch = (m & 1) != 0;
      bool onseg = (m & 2) != 0;
      gp_Pnt2d ip(0, 0);
      auto f = BRepMesh_GeomTool::IntSegSeg(
          gp_XY(c.x1, c.y1), gp_XY(c.x2, c.y2),
          gp_XY(c.x3, c.y3), gp_XY(c.x4, c.y4),
          touch, onseg, ip);
      std::ostringstream os;
      os << "{\"op\":\"int_seg_seg\",\"in\":"
         << arr({c.x1, c.y1, c.x2, c.y2, c.x3, c.y3, c.x4, c.y4})
         << ",\"touch\":" << (touch ? "true" : "false")
         << ",\"onseg\":" << (onseg ? "true" : "false")
         << ",\"flag\":" << str(int_flag_name(f));
      if (f == BRepMesh_GeomTool::Cross || f == BRepMesh_GeomTool::PointOnSegment) {
        os << ",\"out\":" << arr({ip.X(), ip.Y()});
      }
      os << "}";
      out.case_(os.str());
    }
  }
}

void emit_sq_defl(Out& out, Rng& rng) {
  struct Case { gp_Pnt p1, p2, pm; };
  std::vector<Case> cases = {
      {gp_Pnt(0, 0, 0), gp_Pnt(2, 0, 0), gp_Pnt(1, 1, 0)},
      {gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)},
      {gp_Pnt(0, 0, 0), gp_Pnt(1e-8, 0, 0), gp_Pnt(0, 1, 0)},
      {gp_Pnt(1, 2, 3), gp_Pnt(4, 6, 3), gp_Pnt(2.5, 4, 5)},
  };
  for (int i = 0; i < 200; ++i) {
    cases.push_back({
        gp_Pnt(rng.uniform(-10, 10), rng.uniform(-10, 10), rng.uniform(-10, 10)),
        gp_Pnt(rng.uniform(-10, 10), rng.uniform(-10, 10), rng.uniform(-10, 10)),
        gp_Pnt(rng.uniform(-10, 10), rng.uniform(-10, 10), rng.uniform(-10, 10))});
  }
  for (const auto& c : cases) {
    double d = BRepMesh_GeomTool::SquareDeflectionOfSegment(c.p1, c.p2, c.pm);
    std::ostringstream os;
    os << "{\"op\":\"sq_defl\",\"in\":"
       << arr({c.p1.X(), c.p1.Y(), c.p1.Z(),
               c.p2.X(), c.p2.Y(), c.p2.Z(),
               c.pm.X(), c.pm.Y(), c.pm.Z()})
       << ",\"out\":" << num(d) << "}";
    out.case_(os.str());
  }
}

void emit_make_circle(Out& out, Rng& rng) {
  struct Case { gp_XY p1, p2, p3; };
  std::vector<Case> cases = {
      {gp_XY(0, 0), gp_XY(1, 0), gp_XY(0, 1)},
      {gp_XY(-1, 0), gp_XY(1, 0), gp_XY(0, 1)},
      {gp_XY(0, 0), gp_XY(1, 0), gp_XY(2, 0)},           // collinear
      {gp_XY(0, 0), gp_XY(0, 0), gp_XY(1, 0)},           // coincident
      {gp_XY(0, 0), gp_XY(1e-10, 0), gp_XY(0, 1)},       // near-coincident
      {gp_XY(100, 200), gp_XY(101, 200), gp_XY(100, 201)}, // large offset
      {gp_XY(1e-4, 2e-4), gp_XY(3e-4, 2e-4), gp_XY(2e-4, 4e-4)}, // small
  };
  for (int i = 0; i < 400; ++i) {
    cases.push_back({
        gp_XY(rng.uniform(-100, 100), rng.uniform(-100, 100)),
        gp_XY(rng.uniform(-100, 100), rng.uniform(-100, 100)),
        gp_XY(rng.uniform(-100, 100), rng.uniform(-100, 100))});
  }
  for (const auto& c : cases) {
    gp_XY loc(0, 0);
    double r = 0;
    bool ok = BRepMesh_CircleTool::MakeCircle(c.p1, c.p2, c.p3, loc, r);
    std::ostringstream os;
    os << "{\"op\":\"make_circle\",\"in\":"
       << arr({c.p1.X(), c.p1.Y(), c.p2.X(), c.p2.Y(), c.p3.X(), c.p3.Y()})
       << ",\"ok\":" << (ok ? "true" : "false");
    if (ok) {
      os << ",\"out\":" << arr({loc.X(), loc.Y(), r});
    }
    os << "}";
    out.case_(os.str());
  }
}

void emit_normals(Out& out, Rng& rng) {
  gp_Ax3 ax3(gp_Pnt(1, -2, 3), gp_Dir(0.2, -0.3, 1.0));
  struct SurfDef { std::string kind; occ::handle<Geom_Surface> s; double u0, u1, v0, v1; };
  std::vector<SurfDef> surfs = {
      {"plane", new Geom_Plane(ax3), -5, 5, -5, 5},
      {"cyl", new Geom_CylindricalSurface(ax3, 2.5), 0, 2 * M_PI, -3, 3},
      {"cone", new Geom_ConicalSurface(ax3, 0.4, 1.5), 0, 2 * M_PI, -3.75, 4},
      {"sphere", new Geom_SphericalSurface(ax3, 3.0), 0, 2 * M_PI, -M_PI / 2, M_PI / 2},
      {"torus", new Geom_ToroidalSurface(ax3, 4.0, 1.2), 0, 2 * M_PI, 0, 2 * M_PI},
  };
  for (const auto& sd : surfs) {
    for (int rev = 0; rev <= 1; ++rev) {
      TopoDS_Face face = BRepBuilderAPI_MakeFace(sd.s, Precision::Confusion()).Face();
      if (rev) face.Orientation(TopAbs_REVERSED);
      occ::handle<BRepAdaptor_Surface> adaptor = new BRepAdaptor_Surface(face, false);
      std::vector<std::pair<double, double>> uvs = {
          {sd.u0, sd.v0}, {sd.u0, sd.v1}, {sd.u1, sd.v0},
          {0.5 * (sd.u0 + sd.u1), 0.5 * (sd.v0 + sd.v1)},
      };
      for (int i = 0; i < 25; ++i) {
        uvs.push_back({rng.uniform(sd.u0, sd.u1), rng.uniform(sd.v0, sd.v1)});
      }
      for (const auto& uv : uvs) {
        gp_Pnt p;
        gp_Dir n;
        bool ok = BRepMesh_GeomTool::Normal(adaptor, uv.first, uv.second, p, n);
        std::ostringstream os;
        os << "{\"op\":\"normal\",\"surf\":" << str(sd.kind)
           << ",\"rev\":" << (rev ? "true" : "false")
           << ",\"uv\":" << arr({uv.first, uv.second})
           << ",\"ok\":" << (ok ? "true" : "false");
        if (ok) {
          os << ",\"p\":" << arr({p.X(), p.Y(), p.Z()})
             << ",\"n\":" << arr({n.X(), n.Y(), n.Z()});
        }
        os << "}";
        out.case_(os.str());
      }
    }
  }
}

void emit_classifier(Out& out, Rng& rng) {
  auto run = [&](const std::string& name,
                 const std::vector<std::vector<gp_Pnt2d>>& wires,
                 const std::pair<double, double>& tol_uv,
                 const std::pair<double, double>& ru,
                 const std::pair<double, double>& rv,
                 const std::vector<gp_Pnt2d>& queries) {
    occ::handle<BRepMesh_Classifier> cls = new BRepMesh_Classifier;
    std::ostringstream wos;
    wos << "[";
    for (size_t wi = 0; wi < wires.size(); ++wi) {
      if (wi) wos << ",";
      wos << "[";
      NCollection_Sequence<const gp_Pnt2d*> seq;
      for (size_t pi = 0; pi < wires[wi].size(); ++pi) {
        if (pi) wos << ",";
        wos << arr({wires[wi][pi].X(), wires[wi][pi].Y()});
        seq.Append(&wires[wi][pi]);
      }
      wos << "]";
      cls->RegisterWire(seq, tol_uv, ru, rv);
    }
    wos << "]";
    std::ostringstream qos;
    qos << "[";
    std::ostringstream ros;
    ros << "[";
    for (size_t qi = 0; qi < queries.size(); ++qi) {
      if (qi) { qos << ","; ros << ","; }
      qos << arr({queries[qi].X(), queries[qi].Y()});
      TopAbs_State st = cls->Perform(queries[qi]);
      ros << (st == TopAbs_IN ? 0 : (st == TopAbs_OUT ? 1 : 2));
    }
    qos << "]";
    ros << "]";
    std::ostringstream os;
    os << "{\"op\":\"classifier\",\"name\":" << str(name)
       << ",\"tol\":" << arr({tol_uv.first, tol_uv.second})
       << ",\"ru\":" << arr({ru.first, ru.second})
       << ",\"rv\":" << arr({rv.first, rv.second})
       << ",\"wires\":" << wos.str()
       << ",\"queries\":" << qos.str()
       << ",\"states\":" << ros.str() << "}";
    out.case_(os.str());
  };

  std::vector<gp_Pnt2d> sq_ccw = {{0, 0}, {10, 0}, {10, 10}, {0, 10}};
  std::vector<gp_Pnt2d> sq_cw  = {{0, 0}, {0, 10}, {10, 10}, {10, 0}};
  std::vector<gp_Pnt2d> hole_cw = {{3, 3}, {3, 7}, {7, 7}, {7, 3}};
  std::vector<gp_Pnt2d> lshape = {{0, 0}, {10, 0}, {10, 4}, {4, 4}, {4, 10}, {0, 10}};
  std::vector<gp_Pnt2d> q_sq = {
      {5, 5}, {0, 0}, {10, 5}, {5, 0}, {-1, 5}, {11, 5}, {5, 11}, {5, -1},
      {3, 3}, {7, 7}, {2, 2}, {8, 8}, {6, 8}, {8, 6}, {1, 9}, {9, 1},
  };
  for (int i = 0; i < 60; ++i) {
    q_sq.push_back(gp_Pnt2d(rng.uniform(-2, 12), rng.uniform(-2, 12)));
  }
  run("square_ccw", {sq_ccw}, {1e-5, 1e-5}, {0, 10}, {0, 10}, q_sq);
  run("square_cw_only", {sq_cw}, {1e-5, 1e-5}, {0, 10}, {0, 10}, q_sq);
  run("square_with_hole", {sq_ccw, hole_cw}, {1e-5, 1e-5}, {0, 10}, {0, 10}, q_sq);
  run("l_shape", {lshape}, {1e-5, 1e-5}, {0, 10}, {0, 10}, q_sq);
}

void emit_delaun_2d(Out& out, Rng& rng) {
  auto run = [&](const std::string& name, const std::vector<gp_XY>& pts) {
    IMeshData::Array1OfVertexOfDelaun verts(1, (int)pts.size());
    for (int i = 0; i < (int)pts.size(); ++i) {
      verts(i + 1) = BRepMesh_Vertex(pts[i], i, BRepMesh_Free);
    }
    BRepMesh_Delaun mesher(verts);
    const auto& ds = mesher.Result();
    std::ostringstream pos, tos;
    pos << "[";
    for (size_t i = 0; i < pts.size(); ++i) {
      if (i) pos << ",";
      pos << arr({pts[i].X(), pts[i].Y()});
    }
    pos << "]";
    tos << "[";
    bool first = true;
    for (IMeshData::IteratorOfMapOfInteger it(ds->ElementsOfDomain()); it.More(); it.Next()) {
      const auto& t = ds->GetElement(it.Key());
      int n[3];
      ds->ElementNodes(t, n);
      if (!first) tos << ",";
      first = false;
      tos << "[" << n[0] << "," << n[1] << "," << n[2] << "]";
    }
    tos << "]";
    std::ostringstream os;
    os << "{\"op\":\"delaun2d\",\"name\":" << str(name)
       << ",\"pts\":" << pos.str()
       << ",\"nb_nodes\":" << ds->NbNodes()
       << ",\"nb_tris\":" << ds->ElementsOfDomain().Extent()
       << ",\"tris\":" << tos.str() << "}";
    out.case_(os.str());
  };

  run("unit_square", {{0, 0}, {1, 0}, {1, 1}, {0, 1}});
  std::vector<gp_XY> grid;
  for (int y = 0; y < 5; ++y)
    for (int x = 0; x < 5; ++x)
      grid.push_back(gp_XY(x * 1.5, y * 1.2));
  run("grid_5x5", grid);

  std::vector<gp_XY> circle;
  for (int i = 0; i < 16; ++i) {
    double a = 2.0 * M_PI * i / 16.0;
    circle.push_back(gp_XY(std::cos(a) * 3.0, std::sin(a) * 3.0));
  }
  circle.push_back(gp_XY(0.0, 0.0));
  run("circle_16", circle);

  for (int k = 0; k < 10; ++k) {
    int n = 8 + k * 4;
    std::vector<gp_XY> cloud;
    for (int i = 0; i < n; ++i) {
      cloud.push_back(gp_XY(rng.uniform(-10, 10), rng.uniform(-10, 10)));
    }
    run("rand_" + std::to_string(k), cloud);
  }
}

}  // namespace

int main() {
  Out out;
  out.begin("mesh_tools");
  Rng rng(0x4D4553485F543031ull);
  emit_int_lin_lin(out, rng);
  emit_int_seg_seg(out, rng);
  emit_sq_defl(out, rng);
  emit_make_circle(out, rng);
  emit_normals(out, rng);
  emit_classifier(out, rng);
  emit_delaun_2d(out, rng);
  out.end();
  return 0;
}
