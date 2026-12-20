//! GProp_GProps, GProp_PrincipalProps and GProp::HOperator (ModelingData/TKGeomBase/GProp: GProp.cxx,
//! GProp_GProps.cxx, GProp_PrincipalProps.cxx).
//!
//! A `GProps` is the global properties of a system: its mass (length, area or volume when the density is 1), its
//! centre of mass and its matrix of inertia, accumulated about a reference point `loc`. As in OCCT, `g` holds the
//! centre of mass *relative to* `loc` (CentreOfMass is `loc + g`) and `inertia` the matrix of inertia about `loc`.

use occt_gp::{gp, Ax1, Mat, Pnt, Vec3, XYZ};
use occt_math::linalg::Jacobi;
use occt_math::matrix::Matrix;

use crate::Error;

/// GProp::HOperator(G, Q, Mass, Operator): the Huygens operator, the inertia of a point mass at G about Q.
pub fn h_operator(g: &Pnt, q: &Pnt, mass: f64) -> Mat {
    let qg = g.xyz() - q.xyz();
    let ixx = qg.y * qg.y + qg.z * qg.z;
    let iyy = qg.x * qg.x + qg.z * qg.z;
    let izz = qg.y * qg.y + qg.x * qg.x;
    let ixy = -qg.x * qg.y;
    let iyz = -qg.y * qg.z;
    let ixz = -qg.x * qg.z;
    let mut m = Mat::from_cols(
        XYZ::new(ixx, ixy, ixz),
        XYZ::new(ixy, iyy, iyz),
        XYZ::new(ixz, iyz, izz),
    );
    m.multiply_scalar(mass);
    m
}

/// GProp_GProps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GProps {
    /// Centre of mass relative to `loc`.
    pub(crate) g: Pnt,
    /// Reference point of the inertia.
    pub(crate) loc: Pnt,
    /// Mass (length, area, volume).
    pub(crate) dim: f64,
    /// Matrix of inertia about `loc`.
    pub(crate) inertia: Mat,
}

impl Default for GProps {
    /// GProp_GProps(): reference point at the origin, everything zero.
    fn default() -> Self {
        GProps::new(gp::ORIGIN)
    }
}

impl GProps {
    /// GProp_GProps(SystemLocation)
    pub fn new(system_location: Pnt) -> GProps {
        GProps {
            g: gp::ORIGIN,
            loc: system_location,
            dim: 0.0,
            inertia: Mat::default(),
        }
    }

    /// The raw fields as a GProp_GProps subclass sets them: centre relative to `loc`, inertia about `loc`.
    pub fn from_parts(g: Pnt, loc: Pnt, dim: f64, inertia: Mat) -> GProps {
        GProps {
            g,
            loc,
            dim,
            inertia,
        }
    }

    /// The reference point (`loc`).
    pub fn location(&self) -> Pnt {
        self.loc
    }

    /// GProp_GProps::Add(Item, Density): Standard_DomainError when Density <= gp::Resolution().
    pub fn add(&mut self, item: &GProps, density: f64) -> Result<(), Error> {
        if density <= gp::resolution() {
            return Err(Error::Domain("GProp_GProps::Add: density"));
        }
        if self.loc.distance(&item.loc) <= gp::resolution() {
            let mut gxyz = item.g.xyz().multiplied(item.dim * density);
            self.g.0 = self.g.xyz().multiplied(self.dim);
            gxyz += self.g.xyz();
            self.dim += item.dim * density;
            if self.dim.abs() >= 1.0e-20 {
                gxyz.divide(self.dim);
                self.g.0 = gxyz;
            } else {
                self.g.0 = XYZ::new(0., 0., 0.);
            }
            self.inertia = self.inertia.added(&item.inertia.multiplied_scalar(density));
        } else {
            let itemloc = self.loc.xyz() - item.loc.xyz();
            let itemg = item.loc.xyz() + item.g.xyz();
            let mut gxyz = item.g.xyz() - itemloc;
            gxyz = gxyz.multiplied(item.dim * density);
            self.g.0 = self.g.xyz().multiplied(self.dim);
            gxyz += self.g.xyz();
            self.dim += item.dim * density;
            if self.dim.abs() >= 1.0e-20 {
                gxyz.divide(self.dim);
                self.g.0 = gxyz;
            } else {
                self.g.0 = XYZ::new(0., 0., 0.);
            }
            // The inertia of the item at the system's reference point, by Huygens' theorem.
            let mut item_inertia = item.inertia;
            if item.g.xyz().modulus() > gp::resolution() {
                let h = h_operator(&Pnt(itemg), &item.loc, item.dim);
                item_inertia = item_inertia.subtracted(&h);
            }
            let h = h_operator(&Pnt(itemg), &self.loc, item.dim);
            item_inertia = item_inertia.added(&h);
            self.inertia = self.inertia.added(&item_inertia.multiplied_scalar(density));
        }
        Ok(())
    }

    /// GProp_GProps::Mass
    #[inline]
    pub fn mass(&self) -> f64 {
        self.dim
    }

    /// GProp_GProps::CentreOfMass
    #[inline]
    pub fn centre_of_mass(&self) -> Pnt {
        Pnt(self.loc.xyz() + self.g.xyz())
    }

    /// GProp_GProps::MatrixOfInertia: the matrix of inertia about the centre of mass. (OCCT applies the Huygens
    /// operator to `g` about the origin, i.e. to the offset of the centre from `loc`.)
    pub fn matrix_of_inertia(&self) -> Mat {
        let h = h_operator(&self.g, &gp::ORIGIN, self.dim);
        self.inertia.subtracted(&h)
    }

    /// GProp_GProps::StaticMoments
    pub fn static_moments(&self) -> (f64, f64, f64) {
        let g = self.loc.xyz() + self.g.xyz();
        (g.x * self.dim, g.y * self.dim, g.z * self.dim)
    }

    /// GProp_GProps::MomentOfInertia(A)
    pub fn moment_of_inertia(&self, a: &Ax1) -> f64 {
        let d = a.direction().xyz();
        if self.loc.distance(a.location()) <= gp::resolution() {
            d.dot(d.multiplied_mat(&self.inertia))
        } else {
            let mut axis_inertia = self.matrix_of_inertia();
            let h = h_operator(&Pnt(self.loc.xyz() + self.g.xyz()), a.location(), self.dim);
            axis_inertia = axis_inertia.added(&h);
            d.dot(d.multiplied_mat(&axis_inertia))
        }
    }

    /// GProp_GProps::RadiusOfGyration(A)
    pub fn radius_of_gyration(&self, a: &Ax1) -> f64 {
        (self.moment_of_inertia(a) / self.dim).sqrt()
    }

    /// GProp_GProps::PrincipalProperties: the eigenvalues and eigenvectors of the matrix of inertia (math_Jacobi).
    pub fn principal_properties(&self) -> Result<PrincipalProps, Error> {
        let mut diag = Matrix::new(1, 3, 1, 3);
        let axis_inertia = self.matrix_of_inertia();
        for j in 1..=3 {
            for i in 1..=3 {
                *diag.value_mut(i, j) = axis_inertia.m[(i - 1) as usize][(j - 1) as usize];
            }
        }
        let jac = Jacobi::new(&diag).map_err(|_| Error::NotDone("math_Jacobi"))?;
        let ixx = jac.value(1).map_err(|_| Error::NotDone("math_Jacobi"))?;
        let iyy = jac.value(2).map_err(|_| Error::NotDone("math_Jacobi"))?;
        let izz = jac.value(3).map_err(|_| Error::NotDone("math_Jacobi"))?;
        let v = jac.vectors().map_err(|_| Error::NotDone("math_Jacobi"))?;
        let vxx = Vec3::new(v.value(1, 1), v.value(2, 1), v.value(3, 1));
        let vyy = Vec3::new(v.value(1, 2), v.value(2, 2), v.value(3, 2));
        let vzz = Vec3::new(v.value(1, 3), v.value(2, 3), v.value(3, 3));
        // Protection against dim == 0 (a single point).
        let (mut rxx, mut ryy, mut rzz) = (0.0, 0.0, 0.0);
        if 0.0 != self.dim {
            rxx = (ixx / self.dim).abs().sqrt();
            ryy = (iyy / self.dim).abs().sqrt();
            rzz = (izz / self.dim).abs().sqrt();
        }
        Ok(PrincipalProps {
            i: [ixx, iyy, izz],
            r: [rxx, ryy, rzz],
            v: [vxx, vyy, vzz],
            g: Pnt(self.g.xyz() + self.loc.xyz()),
        })
    }
}

/// GProp_PrincipalProps: principal moments, radii of gyration and axes of inertia, and the centre of mass.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PrincipalProps {
    i: [f64; 3],
    r: [f64; 3],
    v: [Vec3; 3],
    g: Pnt,
}

impl Default for PrincipalProps {
    /// GProp_PrincipalProps(): RealLast moments and radii, the coordinate axes, the centre at RealLast.
    fn default() -> Self {
        let l = f64::MAX;
        PrincipalProps {
            i: [l; 3],
            r: [l; 3],
            v: [
                Vec3::new(1., 0., 0.),
                Vec3::new(0., 1., 0.),
                Vec3::new(0., 0., 1.),
            ],
            g: Pnt::new(l, l, l),
        }
    }
}

/// OCCT's Epsilon(x) (Standard_Real.hxx).
fn epsilon(x: f64) -> f64 {
    occt_math::poly::epsilon(x)
}

impl PrincipalProps {
    /// GProp_PrincipalProps(Ixx, Iyy, Izz, Rxx, Ryy, Rzz, Vxx, Vyy, Vzz, G)
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        ixx: f64,
        iyy: f64,
        izz: f64,
        rxx: f64,
        ryy: f64,
        rzz: f64,
        vxx: Vec3,
        vyy: Vec3,
        vzz: Vec3,
        g: Pnt,
    ) -> Self {
        PrincipalProps {
            i: [ixx, iyy, izz],
            r: [rxx, ryy, rzz],
            v: [vxx, vyy, vzz],
            g,
        }
    }
    /// HasSymmetryAxis(): two moments equal within 1e-10 relative.
    pub fn has_symmetry_axis(&self) -> bool {
        let rel = 1.0e-10;
        let [i1, i2, i3] = self.i;
        let eps1 = i1.abs() * rel;
        let eps2 = i2.abs() * rel;
        (i1 - i2).abs() <= eps1 || (i1 - i3).abs() <= eps1 || (i2 - i3).abs() <= eps2
    }
    /// HasSymmetryAxis(aTol)
    pub fn has_symmetry_axis_tol(&self, tol: f64) -> bool {
        let [i1, i2, i3] = self.i;
        let eps1 = (i1 * tol).abs() + epsilon(i1).abs();
        let eps2 = (i2 * tol).abs() + epsilon(i2).abs();
        (i1 - i2).abs() <= eps1 || (i1 - i3).abs() <= eps1 || (i2 - i3).abs() <= eps2
    }
    /// HasSymmetryPoint(): all three moments equal within 1e-10 relative.
    pub fn has_symmetry_point(&self) -> bool {
        let [i1, i2, i3] = self.i;
        let eps1 = i1.abs() * 1.0e-10;
        (i1 - i2).abs() <= eps1 && (i1 - i3).abs() <= eps1
    }
    /// HasSymmetryPoint(aTol)
    pub fn has_symmetry_point_tol(&self, tol: f64) -> bool {
        let [i1, i2, i3] = self.i;
        let eps1 = (i1 * tol).abs() + epsilon(i1).abs();
        (i1 - i2).abs() <= eps1 && (i1 - i3).abs() <= eps1
    }
    /// Moments(Ixx, Iyy, Izz)
    pub fn moments(&self) -> (f64, f64, f64) {
        (self.i[0], self.i[1], self.i[2])
    }
    pub fn first_axis_of_inertia(&self) -> &Vec3 {
        &self.v[0]
    }
    pub fn second_axis_of_inertia(&self) -> &Vec3 {
        &self.v[1]
    }
    pub fn third_axis_of_inertia(&self) -> &Vec3 {
        &self.v[2]
    }
    /// RadiusOfGyration(Rxx, Ryy, Rzz)
    pub fn radius_of_gyration(&self) -> (f64, f64, f64) {
        (self.r[0], self.r[1], self.r[2])
    }
    /// The centre of mass.
    pub fn centre(&self) -> Pnt {
        self.g
    }
}
