// Shared by the occt-intss iwalk oracles (oracle/intss_iwalk*.cpp): implicit/parametric pairs built around a point
// of the parametric surface (tangent and near-tangent planes, spheres and cylinders, cones with their apex on the
// surface, ...), both surfaces as .brep text + UV bounds (rebuilt by crates/occt-intss/tests/intss_iwalk*.rs through
// tests/intss_tools_common), and IntPatch_ImpPrmIntersection's file-static ComputeTangency (copied verbatim from
// OCCT 8.0.2, it is not exported) that turns IntPatch_TheSOnBounds' points into the walk's path points.
#pragma once
#include "intss_tools_common.hxx"
#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor3d_HVertex.hxx>
#include <Adaptor3d_TopolTool.hxx>
#include <IntPatch_ArcFunction.hxx>
#include <IntPatch_TheIWalking.hxx>
#include <IntPatch_TheIWLineOfTheIWalking.hxx>
#include <IntPatch_ThePathPointOfTheSOnBounds.hxx>
#include <IntPatch_TheSOnBounds.hxx>
#include <IntPatch_TheSearchInside.hxx>
#include <IntPatch_TheSurfFunction.hxx>
#include <IntSurf_InteriorPoint.hxx>
#include <IntSurf_PathPoint.hxx>
#include <IntSurf_Quadric.hxx>
#include <IntSurf_QuadricTool.hxx>
#include <NCollection_Sequence.hxx>
#include <TopTrans_CurveTransition.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>

namespace iwk {
using namespace tools;

struct Case {
  std::string name, qbrep, pbrep;
  double qb[4], pb[4];
  Handle(Geom_Surface) qs, ps;
  occ::handle<GeomAdaptor_Surface> qa, pa;
  occ::handle<Adaptor3d_TopolTool> qt, pt;
  std::string json() const {
    return "\"name\":" + jstr(name) + ",\"q\":" + jstr(qbrep) + ",\"qb\":" + oracle::arr({qb[0], qb[1], qb[2], qb[3]}) +
           ",\"p\":" + jstr(pbrep) + ",\"pb\":" + oracle::arr({pb[0], pb[1], pb[2], pb[3]});
  }
};

inline gp_Dir rotated(const gp_Dir &d, const gp_Dir &axis, double a) { return d.Rotated(gp_Ax1(gp_Pnt(0, 0, 0), axis), a); }

/// A parametric surface (torus, Bezier, B-spline, extrusion, revolution, offset, trimmed B-spline) with finite
/// bounds, and a quadric related to one of its points. Returns false when the point is singular.
inline bool makeCase(Rng &r, Case &c) {
  static const int kinds[] = {4, 5, 6, 7, 8, 9, 10, 12};
  int k = kinds[r.next() % 8];
  std::string pname;
  Handle(Geom_Surface) s0 = rsurface(r, k, pname);
  double u0, u1, v0, v1;
  s0->Bounds(u0, u1, v0, v1);
  if (Precision::IsInfinite(u0)) u0 = -3;
  if (Precision::IsInfinite(u1)) u1 = 3;
  if (Precision::IsInfinite(v0)) v0 = -3;
  if (Precision::IsInfinite(v1)) v1 = 3;
  if (r.next() % 3 == 0) {
    double du = u1 - u0, dv = v1 - v0;
    u0 += du * r.uniform(0, 0.3); u1 -= du * r.uniform(0, 0.3);
    v0 += dv * r.uniform(0, 0.3); v1 -= dv * r.uniform(0, 0.3);
  }
  c.pb[0] = u0; c.pb[1] = u1; c.pb[2] = v0; c.pb[3] = v1;
  c.ps = roundTrip(s0, c.pbrep);
  double u = r.uniform(u0, u1), v = r.uniform(v0, v1);
  gp_Pnt P; gp_Vec Du, Dv;
  c.ps->D1(u, v, P, Du, Dv);
  gp_Vec Nv = Du.Crossed(Dv);
  if (Nv.Magnitude() < 1e-6 || Du.Magnitude() < 1e-6) return false;
  gp_Dir N(Nv), T(Du), B = N.Crossed(T);
  int m = (int)(r.next() % 8);
  if ((k == 8 || k == 9) && r.next() % 2 == 0) m = 8 + (int)(r.next() % 3);
  static const double eps[] = {0.0, 1e-7, 1e-3, 0.02};
  Handle(Geom_Surface) q;
  std::string qn;
  double L = 20;
  c.qb[0] = -L; c.qb[1] = L; c.qb[2] = -L; c.qb[3] = L;
  switch (m) {
    case 0: {  // plane tangent / near tangent / crossing at P
      int e = (int)(r.next() % 5);
      double a = e < 4 ? eps[e] : r.uniform(0.05, 1.5);
      gp_Dir n = rotated(N, r.next() % 2 ? T : B, a);
      q = new Geom_Plane(gp_Ax3(P, n)); qn = "plane" + std::to_string(e);
      break;
    }
    case 1: {
      q = new Geom_Plane(gp_Ax3(P, rdir(r))); qn = "plane_any";
      break;
    }
    case 2: {  // sphere tangent at P (either side), near tangent, or through
      double R = r.uniform(0.3, 4);
      int e = (int)(r.next() % 4);
      double s = (r.next() % 2 ? 1 : -1) * (1 + eps[e] * (r.next() % 2 ? 1 : -1));
      q = new Geom_SphericalSurface(gp_Ax3(P.Translated(gp_Vec(N) * (R * s)), rdir(r)), R); qn = "sphere_tan" + std::to_string(e);
      c.qb[0] = 0; c.qb[1] = 2 * M_PI; c.qb[2] = -M_PI / 2; c.qb[3] = M_PI / 2;
      break;
    }
    case 3: {
      q = new Geom_SphericalSurface(gp_Ax3(P, rdir(r)), r.uniform(0.2, 3)); qn = "sphere_at";
      c.qb[0] = 0; c.qb[1] = 2 * M_PI; c.qb[2] = -M_PI / 2; c.qb[3] = M_PI / 2;
      break;
    }
    case 4: {
      q = new Geom_CylindricalSurface(gp_Ax3(P, rdir(r)), r.uniform(0.2, 2)); qn = "cyl_at";
      c.qb[0] = 0; c.qb[1] = 2 * M_PI;
      break;
    }
    case 5: {  // cylinder tangent along T at P
      double R = r.uniform(0.3, 3);
      int e = (int)(r.next() % 4);
      double s = (r.next() % 2 ? 1 : -1) * (1 + eps[e]);
      q = new Geom_CylindricalSurface(gp_Ax3(P.Translated(gp_Vec(N) * (R * s)), r.next() % 2 ? T : B), R);
      qn = "cyl_tan" + std::to_string(e);
      c.qb[0] = 0; c.qb[1] = 2 * M_PI;
      break;
    }
    case 6: {  // cone with its apex at P
      gp_Dir ax = r.next() % 2 ? N : rdir(r);
      q = new Geom_ConicalSurface(gp_Ax3(P, ax), r.uniform(0.2, 1.2), 0.0); qn = "cone_apex";
      c.qb[0] = 0; c.qb[1] = 2 * M_PI; c.qb[2] = r.next() % 2 ? -L : 0.0;
      break;
    }
    case 8: case 9: case 10: {  // a quadric through a restriction: segments of IntPatch_TheSOnBounds
      if (k == 8) {
        Handle(Geom_SurfaceOfLinearExtrusion) E = Handle(Geom_SurfaceOfLinearExtrusion)::DownCast(c.ps);
        gp_Dir D = E->Direction();
        gp_Pnt P0 = c.ps->Value(r.next() % 2 ? u0 : u1, v0);
        gp_Dir M = D.Crossed(rdir(r));
        if (m == 8) { q = new Geom_Plane(gp_Ax3(P0, M)); qn = "plane_seg"; }
        else {
          double R = r.uniform(0.3, 3);
          q = new Geom_CylindricalSurface(gp_Ax3(P0.Translated(gp_Vec(M.Crossed(D)) * R), D), R); qn = "cyl_seg";
          c.qb[0] = 0; c.qb[1] = 2 * M_PI;
        }
      } else {
        gp_Pnt P0 = c.ps->Value(0.3, r.next() % 2 ? v0 : v1);
        double rho = std::hypot(P0.X(), P0.Y()), z0 = P0.Z();
        if (rho < 1e-3) return false;
        if (m == 8) { q = new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, z0), gp_Dir(0, 0, 1))); qn = "plane_seg"; }
        else if (m == 9) {
          q = new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), rho); qn = "cyl_seg";
          c.qb[0] = 0; c.qb[1] = 2 * M_PI;
        } else {
          double cz = z0 + r.uniform(-3, 3);
          q = new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, cz), gp_Dir(0, 0, 1)), std::hypot(rho, z0 - cz)); qn = "sphere_seg";
          c.qb[0] = 0; c.qb[1] = 2 * M_PI; c.qb[2] = -M_PI / 2; c.qb[3] = M_PI / 2;
        }
      }
      break;
    }
    default: {
      double R = r.uniform(0.2, 2);
      q = new Geom_ConicalSurface(gp_Ax3(P.Translated(gp_Vec(rdir(r)) * r.uniform(0, 1)), rdir(r)), r.uniform(0.1, 1.3), R);
      qn = "cone_any";
      c.qb[0] = 0; c.qb[1] = 2 * M_PI;
      break;
    }
  }
  c.qs = roundTrip(q, c.qbrep);
  c.name = qn + "/" + pname;
  c.qa = new GeomAdaptor_Surface(c.qs, c.qb[0], c.qb[1], c.qb[2], c.qb[3], 0, 0);
  c.pa = new GeomAdaptor_Surface(c.ps, c.pb[0], c.pb[1], c.pb[2], c.pb[3], 0, 0);
  c.qt = new Adaptor3d_TopolTool(c.qa);
  c.pt = new Adaptor3d_TopolTool(c.pa);
  return true;
}

inline IntSurf_Quadric quadricOf(const occ::handle<Adaptor3d_Surface> &S) {
  IntSurf_Quadric Q;
  switch (S->GetType()) {
    case GeomAbs_Plane: Q.SetValue(S->Plane()); break;
    case GeomAbs_Cylinder: Q.SetValue(S->Cylinder()); break;
    case GeomAbs_Sphere: Q.SetValue(S->Sphere()); break;
    default: Q.SetValue(S->Cone()); break;
  }
  return Q;
}

// ---- IntPatch_ImpPrmIntersection.cxx (OCCT 8.0.2) lines 220-469, verbatim

void ComputeTangency(const IntPatch_TheSOnBounds&             solrst,
                     NCollection_Sequence<IntSurf_PathPoint>& seqpdep,
                     const occ::handle<Adaptor3d_TopolTool>&  Domain,
                     IntPatch_TheSurfFunction&                Func,
                     const occ::handle<Adaptor3d_Surface>&    PSurf,
                     NCollection_Array1<int>&                 Destination)
{
  int                            i, k, NbPoints, seqlength;
  double                         theparam, test;
  bool                           fairpt, ispassing;
  TopAbs_Orientation             arcorien, vtxorien;
  occ::handle<Adaptor2d_Curve2d> thearc;
  occ::handle<Adaptor3d_HVertex> vtx, vtxbis;
  // bool ispassing;
  IntPatch_ThePathPointOfTheSOnBounds PStart;
  IntSurf_PathPoint                   PPoint;
  gp_Vec                              vectg;
  gp_Dir2d                            dirtg;
  gp_Pnt                              ptbid;
  gp_Vec                              d1u, d1v, v1, v2;
  gp_Pnt2d                            p2d;
  gp_Vec2d                            d2d;
  //
  double      aX[2], aF[1], aD[1][2];
  math_Vector X(aX, 1, 2);
  math_Vector F(aF, 1, 1);
  math_Matrix D(aD, 1, 1, 1, 2);
  //
  seqlength = 0;
  NbPoints  = solrst.NbPoints();
  for (i = 1; i <= NbPoints; i++)
  {
    if (Destination(i) == 0)
    {
      PStart    = solrst.Point(i);
      thearc    = PStart.Arc();
      theparam  = PStart.Parameter();
      arcorien  = Domain->Orientation(thearc);
      ispassing = (arcorien == TopAbs_INTERNAL || arcorien == TopAbs_EXTERNAL);

      thearc->D0(theparam, p2d);
      X(1) = p2d.X();
      X(2) = p2d.Y();
      PPoint.SetValue(PStart.Value(), X(1), X(2));

      Func.Values(X, F, D);
      if (Func.IsTangent())
      {
        PPoint.SetTangency(true);
        Destination(i) = seqlength + 1;
        if (!PStart.IsNew())
        {
          vtx = PStart.Vertex();
          for (k = i + 1; k <= NbPoints; k++)
          {
            if (Destination(k) == 0)
            {
              PStart = solrst.Point(k);
              if (!PStart.IsNew())
              {
                vtxbis = PStart.Vertex();
                if (Domain->Identical(vtx, vtxbis))
                {
                  thearc   = PStart.Arc();
                  theparam = PStart.Parameter();
                  arcorien = Domain->Orientation(thearc);
                  ispassing =
                    ispassing && (arcorien == TopAbs_INTERNAL || arcorien == TopAbs_EXTERNAL);

                  thearc->D0(theparam, p2d);
                  PPoint.AddUV(p2d.X(), p2d.Y());
                  Destination(k) = seqlength + 1;
                }
              }
            }
          }
        }
        PPoint.SetPassing(ispassing);
        seqpdep.Append(PPoint);
        seqlength++;
      }
      else
      { // on a un point de depart potentiel

        vectg = Func.Direction3d();
        dirtg = Func.Direction2d();

        PSurf->D1(X(1), X(2), ptbid, d1u, d1v);
        thearc->D1(theparam, p2d, d2d);
        v2.SetLinearForm(d2d.X(), d1u, d2d.Y(), d1v);
        v1 = d1u.Crossed(d1v);

        test = vectg.Dot(v1.Crossed(v2));
        if (PStart.IsNew())
        {
          if ((test < 0. && arcorien == TopAbs_FORWARD)
              || (test > 0. && arcorien == TopAbs_REVERSED))
          {
            vectg.Reverse();
            dirtg.Reverse();
          }
          PPoint.SetDirections(vectg, dirtg);
          PPoint.SetPassing(ispassing);
          Destination(i) = seqlength + 1;
          seqpdep.Append(PPoint);
          seqlength++;
        }
        else
        { // traiter la transition complexe
          gp_Dir                   bidnorm(1., 1., 1.);
          double                   tole = 1.e-8;
          TopAbs_Orientation       LocTrans;
          TopTrans_CurveTransition comptrans;
          comptrans.Reset(vectg, bidnorm, 0.);
          if (arcorien == TopAbs_FORWARD || arcorien == TopAbs_REVERSED)
          {
            // pour essai

            vtx      = PStart.Vertex();
            vtxorien = Domain->Orientation(vtx);
            if (std::abs(test) <= tole)
            {
              LocTrans = TopAbs_EXTERNAL; // et pourquoi pas INTERNAL
            }
            else
            {
              if (((test > 0.) && arcorien == TopAbs_FORWARD)
                  || ((test < 0.) && arcorien == TopAbs_REVERSED))
              {
                LocTrans = TopAbs_FORWARD;
              }
              else
              {
                LocTrans = TopAbs_REVERSED;
              }
              if (arcorien == TopAbs_REVERSED)
              {
                v2.Reverse();
              }
            }

            comptrans.Compare(tole, v2, bidnorm, 0., LocTrans, vtxorien);
          }
          Destination(i) = seqlength + 1;
          for (k = i + 1; k <= NbPoints; k++)
          {
            if (Destination(k) == 0)
            {
              PStart = solrst.Point(k);
              if (!PStart.IsNew())
              {
                vtxbis = PStart.Vertex();
                if (Domain->Identical(vtx, vtxbis))
                {
                  thearc   = PStart.Arc();
                  theparam = PStart.Parameter();
                  arcorien = Domain->Orientation(thearc);

                  PPoint.AddUV(X(1), X(2));

                  thearc->D1(theparam, p2d, d2d);
                  PPoint.AddUV(p2d.X(), p2d.Y());

                  if (arcorien == TopAbs_FORWARD || arcorien == TopAbs_REVERSED)
                  {
                    ispassing = false;
                    v2.SetLinearForm(d2d.X(), d1u, d2d.Y(), d1v);

                    test     = vectg.Dot(v1.Crossed(v2));
                    vtxorien = Domain->Orientation(PStart.Vertex());
                    if (std::abs(test) <= tole)
                    {
                      LocTrans = TopAbs_EXTERNAL; // et pourquoi pas INTERNAL
                    }
                    else
                    {
                      if (((test > 0.) && arcorien == TopAbs_FORWARD)
                          || ((test < 0.) && arcorien == TopAbs_REVERSED))
                      {
                        LocTrans = TopAbs_FORWARD;
                      }
                      else
                      {
                        LocTrans = TopAbs_REVERSED;
                      }
                      if (arcorien == TopAbs_REVERSED)
                      {
                        v2.Reverse();
                      }
                    }

                    comptrans.Compare(tole, v2, bidnorm, 0., LocTrans, vtxorien);
                  }
                  Destination(k) = seqlength + 1;
                }
              }
            }
          }
          fairpt = true;
          if (!ispassing)
          {
            TopAbs_State Before = comptrans.StateBefore();
            TopAbs_State After  = comptrans.StateAfter();
            if ((Before == TopAbs_UNKNOWN) || (After == TopAbs_UNKNOWN))
            {
              fairpt = false;
            }
            else if (Before == TopAbs_IN)
            {
              if (After == TopAbs_IN)
              {
                ispassing = true;
              }
              else
              {
                vectg.Reverse();
                dirtg.Reverse();
              }
            }
            else
            {
              if (After != TopAbs_IN)
              {
                fairpt = false;
              }
            }
          }
          if (fairpt)
          {
            PPoint.SetDirections(vectg, dirtg);
            PPoint.SetPassing(ispassing);
            seqpdep.Append(PPoint);
            seqlength++;
          }
          else
          { // il faut remettre en "ordre" si on ne garde pas le point.
            for (k = i; k <= NbPoints; k++)
            {
              if (Destination(k) == seqlength + 1)
              {
                Destination(k) = -Destination(k);
              }
            }
          }
        }
      }
    }
  }}

}  // namespace iwk
