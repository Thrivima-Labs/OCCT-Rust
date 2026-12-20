//! Port of `IntTools_ShrunkRange.{hxx,cxx}` (OCCT 8.0.2).

use occt_bnd::BndBox;
use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor};
use occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint;
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Vertex};

use crate::bnd_curve_helper::add_curve_adaptor_range;
use crate::error::Result;
use crate::helpers::find_valid_range;

/// Computes a working (shrunk) range `[ts1, ts2]` for the 3D curve of an edge.
#[derive(Debug, Clone)]
pub struct ShrunkRange {
    my_edge: Option<Edge>,
    my_v1: Option<Vertex>,
    my_v2: Option<Vertex>,
    my_t1: f64,
    my_t2: f64,
    my_ts1: f64,
    my_ts2: f64,
    my_bnd_box: BndBox,
    my_is_done: bool,
    my_is_splittable: bool,
    my_length: f64,
}

impl Default for ShrunkRange {
    fn default() -> Self {
        Self::new()
    }
}

impl ShrunkRange {
    pub fn new() -> Self {
        Self {
            my_edge: None,
            my_v1: None,
            my_v2: None,
            my_t1: -99.0,
            my_t2: -99.0,
            my_ts1: -99.0,
            my_ts2: -99.0,
            my_bnd_box: BndBox::new(),
            my_is_done: false,
            my_is_splittable: false,
            my_length: 0.0,
        }
    }

    pub fn set_data(&mut self, e: Edge, t1: f64, t2: f64, v1: Vertex, v2: Vertex) {
        self.my_edge = Some(e);
        self.my_v1 = Some(v1);
        self.my_v2 = Some(v2);
        self.my_t1 = t1;
        self.my_t2 = t2;
        self.my_is_done = false;
        self.my_is_splittable = false;
        self.my_length = 0.0;
    }

    pub fn set_shrunk_range(&mut self, t1: f64, t2: f64) -> Result<()> {
        self.my_ts1 = t1;
        self.my_ts2 = t2;
        if let Some(ref e) = self.my_edge {
            let bac = BRepAdaptorCurve::new(e)?;
            add_curve_adaptor_range(
                &CurveAdaptor::BRep(Box::new(bac)),
                t1,
                t2,
                0.0,
                &mut self.my_bnd_box,
            )?;
        }
        Ok(())
    }

    #[inline]
    pub fn shrunk_range(&self) -> (f64, f64) {
        (self.my_ts1, self.my_ts2)
    }

    #[inline]
    pub fn bnd_box(&self) -> &BndBox {
        &self.my_bnd_box
    }

    #[inline]
    pub fn edge(&self) -> Option<&Edge> {
        self.my_edge.as_ref()
    }

    #[inline]
    pub fn is_done(&self) -> bool {
        self.my_is_done
    }

    #[inline]
    pub fn is_splittable(&self) -> bool {
        self.my_is_splittable
    }

    #[inline]
    pub fn length(&self) -> f64 {
        self.my_length
    }

    pub fn perform(&mut self) -> Result<()> {
        self.my_is_done = false;
        self.my_is_splittable = false;

        let a_dtol = precision::confusion();
        let a_pdtol = precision::p_confusion();

        if self.my_t2 - self.my_t1 < a_pdtol {
            return Ok(());
        }

        let (Some(ref edge), Some(ref v1), Some(ref v2)) =
            (&self.my_edge, &self.my_v1, &self.my_v2)
        else {
            return Ok(());
        };

        let p1 = bt::pnt(v1);
        let p2 = bt::pnt(v2);
        let a_tol_e = bt::tolerance_edge(edge);
        let mut a_tol_v1 = bt::tolerance_vertex(v1);
        let mut a_tol_v2 = bt::tolerance_vertex(v2);
        if a_tol_v1 < a_tol_e {
            a_tol_v1 = a_tol_e;
        }
        if a_tol_v2 < a_tol_e {
            a_tol_v2 = a_tol_e;
        }
        a_tol_v1 += a_dtol;
        a_tol_v2 += a_dtol;

        let bac = BRepAdaptorCurve::new(edge)?;
        let ca = CurveAdaptor::BRep(Box::new(bac));
        let Some((ts1, ts2)) = find_valid_range(
            &ca, a_tol_e, self.my_t1, &p1, a_tol_v1, self.my_t2, &p2, a_tol_v2,
        ) else {
            return Ok(());
        };
        self.my_ts1 = ts1;
        self.my_ts2 = ts2;
        if (self.my_ts2 - self.my_ts1) < a_pdtol {
            return Ok(());
        }

        let mut a_ptol_e = ca.resolution(a_tol_e)?;
        let a_ptol_e_min = (self.my_t2 - self.my_t1) / 100.0;
        if a_ptol_e > a_ptol_e_min {
            a_ptol_e = a_ptol_e_min;
        }
        self.my_length = AbscissaPoint::length(&ca, self.my_ts1, self.my_ts2, Some(a_ptol_e))?;
        if self.my_length < a_dtol {
            return Ok(());
        }

        self.my_is_done = true;
        if self.my_length > (2.0 * a_tol_e + 2.0 * a_dtol) {
            self.my_is_splittable = true;
        }

        add_curve_adaptor_range(&ca, self.my_ts1, self.my_ts2, a_tol_e + a_dtol, &mut self.my_bnd_box)?;
        Ok(())
    }
}
