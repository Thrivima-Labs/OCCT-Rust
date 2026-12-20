//! Port of `IntTools_TopolTool.{hxx,cxx}` (OCCT 8.0.2).

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::SurfaceType;
use occt_gp::{elslib, precision, Pnt, Pnt2d, Vec3};
use occt_intss::adaptor::topol_tool::TopolTool as BaseTopolTool;

use crate::error::Result;

/// Port of `IntTools_TopolTool`, extending `Adaptor3d_TopolTool` with surface-adaptive
/// sample point counts and coordinates.
#[derive(Clone)]
pub struct TopolTool<'a> {
    pub base: BaseTopolTool<'a>,
    my_nb_smpl_u: i32,
    my_nb_smpl_v: i32,
    my_u0: f64,
    my_v0: f64,
    my_du: f64,
    my_dv: f64,
}

impl<'a> TopolTool<'a> {
    pub fn new(surface: &'a SurfaceAdaptor) -> Result<Self> {
        let base = BaseTopolTool::new(surface)?;
        Ok(Self {
            base,
            my_nb_smpl_u: 0,
            my_nb_smpl_v: 0,
            my_u0: 0.0,
            my_v0: 0.0,
            my_du: 1.0,
            my_dv: 1.0,
        })
    }

    pub fn initialize(&mut self, surface: &'a SurfaceAdaptor) -> Result<()> {
        self.base.initialize(surface)?;
        self.my_nb_smpl_u = 0;
        self.my_nb_smpl_v = 0;
        self.my_du = 1.0;
        self.my_dv = 1.0;
        Ok(())
    }

    pub fn compute_sample_points(&mut self) -> Result<()> {
        let s = self.base.surface();
        let mut uinf = s.first_u_parameter();
        let mut usup = s.last_u_parameter();
        let mut vinf = s.first_v_parameter();
        let mut vsup = s.last_v_parameter();
        const MAX_NB_SAMPLE: i32 = 50;

        if usup < uinf {
            std::mem::swap(&mut uinf, &mut usup);
        }
        if vsup < vinf {
            std::mem::swap(&mut vinf, &mut vsup);
        }

        let isbiguinf = precision::is_negative_infinite(uinf);
        let isbigusup = precision::is_positive_infinite(usup);
        let isbigvinf = precision::is_negative_infinite(vinf);
        let isbigvsup = precision::is_positive_infinite(vsup);

        if isbiguinf && isbigusup {
            uinf = -1.0e5;
            usup = 1.0e5;
        } else if isbiguinf {
            uinf = usup - 2.0e5;
        } else if isbigusup {
            usup = uinf + 2.0e5;
        }

        if isbigvinf && isbigvsup {
            vinf = -1.0e5;
            vsup = 1.0e5;
        } else if isbigvinf {
            vinf = vsup - 2.0e5;
        } else if isbigvsup {
            vsup = vinf + 2.0e5;
        }

        self.my_u0 = uinf;
        self.my_v0 = vinf;

        let mut nbsu: i32 = 0;
        let mut nbsv: i32 = 0;
        let typ_s = s.get_type()?;
        let defl = 1.0e-2_f64;

        match typ_s {
            SurfaceType::Plane => {
                nbsu = 10;
                nbsv = 10;
            }
            SurfaceType::Cylinder => {
                let radius = s.cylinder()?.radius();
                let mut max_angle = std::f64::consts::FRAC_PI_2;
                if radius > defl {
                    max_angle = (1.0 - defl / radius).acos() * 2.0;
                }
                if max_angle > precision::angular() {
                    nbsu = ((usup - uinf) / max_angle) as i32;
                }
                nbsv = (vsup - vinf) as i32;
                nbsv /= 10;
                nbsu = nbsu.clamp(2, MAX_NB_SAMPLE);
                nbsv = nbsv.clamp(2, MAX_NB_SAMPLE);
            }
            SurfaceType::Cone => {
                let cone = s.cone()?;
                let c1 = elslib::cone_v_iso(
                    cone.position(),
                    cone.ref_radius(),
                    cone.semi_angle(),
                    vinf,
                );
                let mut radius = c1.radius();
                let c2 = elslib::cone_v_iso(
                    cone.position(),
                    cone.ref_radius(),
                    cone.semi_angle(),
                    vsup,
                );
                if radius < c2.radius() {
                    radius = c2.radius();
                }
                let mut max_angle = std::f64::consts::FRAC_PI_2;
                if radius > defl {
                    max_angle = (1.0 - defl / radius).acos() * 2.0;
                }
                if max_angle > precision::angular() {
                    nbsu = ((usup - uinf) / max_angle) as i32;
                }
                nbsv = (vsup - vinf) as i32;
                nbsv /= 10;
                nbsu = nbsu.clamp(10, MAX_NB_SAMPLE);
                nbsv = nbsv.clamp(10, MAX_NB_SAMPLE);
            }
            SurfaceType::Sphere | SurfaceType::Torus => {
                let (radius1, radius2) = if typ_s == SurfaceType::Torus {
                    let t = s.torus()?;
                    let cu1 = elslib::torus_u_iso(
                        t.position(),
                        t.major_radius(),
                        t.minor_radius(),
                        uinf,
                    );
                    let cu2 = elslib::torus_u_iso(
                        t.position(),
                        t.major_radius(),
                        t.minor_radius(),
                        usup,
                    );
                    let r2 = if cu1.radius() < cu2.radius() {
                        cu2.radius()
                    } else {
                        cu1.radius()
                    };
                    let cv1 = elslib::torus_v_iso(
                        t.position(),
                        t.major_radius(),
                        t.minor_radius(),
                        vinf,
                    );
                    let cv2 = elslib::torus_v_iso(
                        t.position(),
                        t.major_radius(),
                        t.minor_radius(),
                        vsup,
                    );
                    let r1 = if cv1.radius() < cv2.radius() {
                        cv2.radius()
                    } else {
                        cv1.radius()
                    };
                    (r1, r2)
                } else {
                    let r = s.sphere()?.radius();
                    (r, r)
                };
                let mut max_angle = std::f64::consts::FRAC_PI_2;
                if radius1 > defl {
                    max_angle = (1.0 - defl / radius1).acos() * 2.0;
                }
                if max_angle > precision::angular() {
                    nbsu = ((usup - uinf) / max_angle) as i32;
                }
                max_angle = std::f64::consts::FRAC_PI_2;
                if radius2 > defl {
                    max_angle = (1.0 - defl / radius2).acos() * 2.0;
                }
                if max_angle > precision::angular() {
                    nbsv = ((vsup - vinf) / max_angle) as i32;
                }
                nbsu = nbsu.clamp(10, MAX_NB_SAMPLE);
                nbsv = nbsv.clamp(10, MAX_NB_SAMPLE);
            }
            SurfaceType::BezierSurface => {
                let bz = s.bezier()?;
                nbsv = 3 + bz.nb_v_poles();
                nbsu = 3 + bz.nb_u_poles();
                if nbsu > 10 || nbsv > 10 {
                    let (nu, nv) = analyse(bz.poles(), bz.nb_u_poles() as usize, bz.nb_v_poles() as usize);
                    nbsu = nu;
                    nbsv = nv;
                }
                nbsu = nbsu.max(10);
                nbsv = nbsv.max(10);
            }
            SurfaceType::BSplineSurface => {
                let bs = s.bspline()?;
                nbsv = bs.nb_v_knots() * bs.v_degree();
                if nbsv < 4 {
                    nbsv = 4;
                }
                nbsu = bs.nb_u_knots() * bs.u_degree();
                if nbsu < 4 {
                    nbsu = 4;
                }
                if nbsu > 10 || nbsv > 10 {
                    let (nu, nv) = analyse(bs.poles(), bs.nb_u_poles() as usize, bs.nb_v_poles() as usize);
                    nbsu = nu;
                    nbsv = nv;
                }
                nbsu = nbsu.max(10);
                nbsv = nbsv.max(10);
                let u_len = (usup - uinf) / s.u_resolution(1.0)?;
                let v_len = (vsup - vinf) / s.v_resolution(1.0)?;
                let ratio = u_len / v_len;
                if ratio >= 10.0 {
                    nbsu = (nbsu * 2).min(MAX_NB_SAMPLE);
                } else if ratio <= 0.1 {
                    nbsv = (nbsv * 2).min(MAX_NB_SAMPLE);
                }
            }
            SurfaceType::SurfaceOfExtrusion => {
                nbsu = 15;
                nbsv = (vsup - vinf) as i32;
                nbsv /= 10;
                nbsv = nbsv.clamp(15, MAX_NB_SAMPLE);
            }
            SurfaceType::SurfaceOfRevolution => {
                nbsv = 15;
                nbsu = 15;
            }
            _ => {
                nbsu = 10;
                nbsv = 10;
            }
        }

        self.my_nb_smpl_u = nbsu;
        self.my_nb_smpl_v = nbsv;
        self.my_du = (usup - uinf) / ((self.my_nb_smpl_u + 1) as f64);
        self.my_dv = (vsup - vinf) / ((self.my_nb_smpl_v + 1) as f64);
        Ok(())
    }

    pub fn nb_samples_u(&mut self) -> Result<i32> {
        if self.my_nb_smpl_u <= 0 {
            self.compute_sample_points()?;
        }
        Ok(self.my_nb_smpl_u)
    }

    pub fn nb_samples_v(&mut self) -> Result<i32> {
        if self.my_nb_smpl_v <= 0 {
            self.compute_sample_points()?;
        }
        Ok(self.my_nb_smpl_v)
    }

    pub fn nb_samples(&mut self) -> Result<i32> {
        if self.my_nb_smpl_u <= 0 {
            self.compute_sample_points()?;
        }
        Ok(self.my_nb_smpl_u * self.my_nb_smpl_v)
    }

    pub fn sample_point(&mut self, index: i32) -> Result<(Pnt2d, Pnt)> {
        if self.base.u_parameters().is_none() {
            if self.my_nb_smpl_u <= 0 {
                self.compute_sample_points()?;
            }
            let iv = 1 + index / self.my_nb_smpl_u;
            let iu = 1 + index - (iv - 1) * self.my_nb_smpl_u;
            let u = self.my_u0 + (iu as f64) * self.my_du;
            let v = self.my_v0 + (iv as f64) * self.my_dv;
            let p3d = self.base.surface().value(u, v)?;
            Ok((Pnt2d::new(u, v), p3d))
        } else {
            Ok(self.base.sample_point(index)?)
        }
    }

    pub fn sample_pnts(&mut self, defl: f64, nu_min: i32, nv_min: i32) -> Result<()> {
        self.base.sample_pnts(defl, nu_min, nv_min)?;
        self.my_nb_smpl_u = self.base.nb_samples_u()?;
        self.my_nb_smpl_v = self.base.nb_samples_v()?;
        if let (Some(u_pars), Some(v_pars)) =
            (self.base.u_parameters(), self.base.v_parameters())
        {
            self.my_u0 = u_pars[0];
            self.my_v0 = v_pars[0];
            self.my_du = (u_pars[(self.my_nb_smpl_u - 1) as usize] - self.my_u0)
                / ((self.my_nb_smpl_u - 1) as f64);
            self.my_dv = (v_pars[(self.my_nb_smpl_v - 1) as usize] - self.my_v0)
                / ((self.my_nb_smpl_v - 1) as f64);
        }
        Ok(())
    }
}

/// Faithful port of `static void Analyse(const NCollection_Array2<gp_Pnt>&, int&, int&)`
/// in `IntTools_TopolTool.cxx`.
/// Note: `poles` is row-major `(iu * nbvp + iv)`.
fn analyse(poles: &[Pnt], nbup: usize, nbvp: usize) -> (i32, i32) {
    let at = |i: usize, j: usize| -> &Pnt { &poles[i * nbvp + j] };
    let mut sh = 1i32;
    let mut nbch = 0i32;
    if nbvp > 2 {
        for i in 0..nbup {
            let a = at(i, 0);
            let b = at(i, 1);
            let c = at(i, 2);
            let mut vi = Vec3::new(
                c.x() - b.x() - b.x() + a.x(),
                c.y() - b.y() - b.y() + a.y(),
                c.z() - b.z() - b.z() + a.z(),
            );
            let mut loc_nbch = 0i32;
            for j in 2..(nbvp - 1) {
                let ax = at(i, j - 1);
                let bx = at(i, j);
                let cx = at(i, j + 1);
                let vip1 = Vec3::new(
                    cx.x() - bx.x() - bx.x() + ax.x(),
                    cx.y() - bx.y() - bx.y() + ax.y(),
                    cx.z() - bx.z() - bx.z() + ax.z(),
                );
                let pd = vi.dot(&vip1);
                vi = vip1;
                if pd > 1.0e-7 || pd < -1.0e-7 {
                    if pd > 0.0 {
                        if sh == -1 {
                            sh = 1;
                            loc_nbch += 1;
                        }
                    } else if sh == 1 {
                        sh = -1;
                        loc_nbch += 1;
                    }
                }
            }
            if loc_nbch > nbch {
                nbch = loc_nbch;
            }
        }
    }
    let nbsv = nbch + 5;

    nbch = 0;
    if nbup > 2 {
        for j in 0..nbvp {
            let a = at(0, j);
            let b = at(1, j);
            let c = at(2, j);
            let mut vi = Vec3::new(
                c.x() - b.x() - b.x() + a.x(),
                c.y() - b.y() - b.y() + a.y(),
                c.z() - b.z() - b.z() + a.z(),
            );
            let mut loc_nbch = 0i32;
            for i in 2..(nbup - 1) {
                let ax = at(i - 1, j);
                let bx = at(i, j);
                let cx = at(i + 1, j);
                let vip1 = Vec3::new(
                    cx.x() - bx.x() - bx.x() + ax.x(),
                    cx.y() - bx.y() - bx.y() + ax.y(),
                    cx.z() - bx.z() - bx.z() + ax.z(),
                );
                let pd = vi.dot(&vip1);
                vi = vip1;
                if pd > 1.0e-7 || pd < -1.0e-7 {
                    if pd > 0.0 {
                        if sh == -1 {
                            sh = 1;
                            loc_nbch += 1;
                        }
                    } else if sh == 1 {
                        sh = -1;
                        loc_nbch += 1;
                    }
                }
            }
            if loc_nbch > nbch {
                nbch = loc_nbch;
            }
        }
    }
    let nbsu = nbch + 5;
    (nbsu, nbsv)
}
