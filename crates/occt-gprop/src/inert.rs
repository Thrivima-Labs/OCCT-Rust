//! BRepGProp_Sinert and BRepGProp_Vinert (ModelingAlgorithms/TKTopAlgo/BRepGProp/BRepGProp_Sinert.cxx,
//! BRepGProp_Vinert.cxx): the surface and volume properties of one face, as a GProp_GProps whose reference point
//! is `loc`, computed by BRepGProp_Gauss.
//!
//! Like the OCCT objects, a `Sinert` / `Vinert` keeps its last result: a Perform that stops early (an edge without
//! a pcurve) leaves the previous mass, centre and inertia in place.

use occt_gp::{Pln, Pnt};

use crate::domain::Domain;
use crate::face::GFace;
use crate::gauss::{Gauss, GaussResult, GaussType};
use crate::gprops::GProps;
use crate::Result;

fn store(p: &mut GProps, r: GaussResult) {
    if r.mass.is_nan() {
        return;
    }
    p.dim = r.mass;
    p.g = r.g;
    p.inertia = r.inertia;
}

/// BRepGProp_Sinert
#[derive(Clone, Copy, Debug, Default)]
pub struct Sinert {
    pub props: GProps,
    epsilon: f64,
}

impl Sinert {
    pub fn new(loc: Pnt) -> Sinert {
        Sinert {
            props: GProps::new(loc),
            epsilon: 0.0,
        }
    }
    /// SetLocation
    pub fn set_location(&mut self, loc: Pnt) {
        self.props.loc = loc;
    }
    /// Perform(Surface): natural restriction.
    pub fn perform_natural(&mut self, s: &GFace) -> Result<()> {
        self.epsilon = 1.0;
        let loc = self.props.loc;
        let r = Gauss::new(GaussType::Sinert).compute_natural(s, &loc, &[], true)?;
        store(&mut self.props, r);
        Ok(())
    }
    /// Perform(Surface, Domain)
    pub fn perform_domain(&mut self, s: &mut GFace, d: &mut Domain) -> Result<()> {
        self.epsilon = 1.0;
        let loc = self.props.loc;
        let r = Gauss::new(GaussType::Sinert).compute_sinert_domain(s, d, &loc)?;
        store(&mut self.props, r);
        Ok(())
    }
    /// Perform(Surface, Domain, Eps): adaptive; returns the error estimate.
    pub fn perform_eps(&mut self, s: &mut GFace, d: &mut Domain, eps: f64) -> Result<f64> {
        let loc = self.props.loc;
        let (r, e) = Gauss::new(GaussType::Sinert).compute_adaptive(s, d, &loc, eps, &[], true)?;
        store(&mut self.props, r);
        self.epsilon = e;
        Ok(e)
    }
    /// GetEpsilon
    pub fn epsilon(&self) -> f64 {
        self.epsilon
    }
}

/// The reference of a volume integral: a point, or a plane (the volume between the face and the plane).
#[derive(Clone, Copy, Debug)]
pub enum VRef {
    /// The volume of the cone from the face to this point.
    Point(Pnt),
    /// The volume between the face and this plane.
    Plane(Pln),
}

/// BRepGProp_Vinert
#[derive(Clone, Copy, Debug, Default)]
pub struct Vinert {
    pub props: GProps,
    epsilon: f64,
}

impl Vinert {
    pub fn new(loc: Pnt) -> Vinert {
        Vinert {
            props: GProps::new(loc),
            epsilon: 0.0,
        }
    }
    /// SetLocation
    pub fn set_location(&mut self, loc: Pnt) {
        self.props.loc = loc;
    }

    /// The coefficients the Perform overloads pass to BRepGProp_Gauss: {0,0,0} with no reference, the point minus
    /// the location by point, the plane coefficients with d moved to the location by plane.
    fn coeffs(&self, r: Option<&VRef>) -> ([f64; 4], bool) {
        let loc = self.props.loc;
        match r {
            None => ([0.0; 4], true),
            Some(VRef::Point(o)) => (
                [o.x() - loc.x(), o.y() - loc.y(), o.z() - loc.z(), 0.0],
                true,
            ),
            Some(VRef::Plane(p)) => {
                let (a, b, c, d) = p.coefficients();
                let d = -d - a * loc.x() - b * loc.y() - c * loc.z();
                ([a, b, c, d], false)
            }
        }
    }

    /// Perform(Surface[, Origin | Plane]): natural restriction, fixed orders.
    pub fn perform_natural(&mut self, s: &GFace, r: Option<&VRef>) -> Result<()> {
        let (c, by_point) = self.coeffs(r);
        self.epsilon = 1.0;
        let loc = self.props.loc;
        let res = Gauss::new(GaussType::Vinert).compute_natural(s, &loc, &c, by_point)?;
        store(&mut self.props, res);
        Ok(())
    }
    /// Perform(Surface, Domain[, Origin | Plane]): fixed orders along the boundary.
    pub fn perform_domain(
        &mut self,
        s: &mut GFace,
        d: &mut Domain,
        r: Option<&VRef>,
    ) -> Result<()> {
        let (c, by_point) = self.coeffs(r);
        self.epsilon = 1.0;
        let loc = self.props.loc;
        let res = Gauss::new(GaussType::Vinert).compute_vinert_domain(s, d, &loc, &c, by_point)?;
        store(&mut self.props, res);
        Ok(())
    }
    /// Perform(Surface, Domain[, Origin | Plane], Eps): adaptive; returns the error estimate.
    pub fn perform_eps(
        &mut self,
        s: &mut GFace,
        d: &mut Domain,
        r: Option<&VRef>,
        eps: f64,
    ) -> Result<f64> {
        let (c, by_point) = self.coeffs(r);
        let loc = self.props.loc;
        let (res, e) =
            Gauss::new(GaussType::Vinert).compute_adaptive(s, d, &loc, eps, &c, by_point)?;
        store(&mut self.props, res);
        self.epsilon = e;
        Ok(e)
    }
    /// GetEpsilon
    pub fn epsilon(&self) -> f64 {
        self.epsilon
    }
}
