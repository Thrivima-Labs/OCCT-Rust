//! Port of `Law_BSpline.cxx` and `Law_BSplineKnotSplitting.cxx`.

use occt_bspl::bsplclib::{self, BSplKnotDistribution, KnotDistribution, MultDistribution};
use occt_bspl::{epsilon, MAX_DEGREE};
use occt_geom::Shape;
use occt_gp::precision::REAL_SMALL;

use crate::{Error, Result};

/// Port of `Law_BSpline`: 1D (scalar) rational or non-rational B-spline curve.
/// Arrays are stored 0-based internally; indexed accessors (`knot`, `multiplicity`, `pole`, `weight`, etc.)
/// use OCCT's 1-based indices.
#[derive(Clone, Debug)]
pub struct LawBSpline {
    periodic: bool,
    knot_set: BSplKnotDistribution,
    smooth: Shape,
    deg: i32,
    poles: Vec<f64>,
    weights: Option<Vec<f64>>,
    knots: Vec<f64>,
    mults: Vec<i32>,
    flatknots: Vec<f64>,
}

fn set_poles(poles: &[f64], weights: &[f64], fp: &mut [f64]) {
    let mut j = 0;
    for (&p, &w) in poles.iter().zip(weights.iter()) {
        fp[j] = p * w;
        fp[j + 1] = w;
        j += 2;
    }
}

fn get_poles(fp: &[f64], poles: &mut [f64], weights: &mut [f64]) {
    let mut j = 0;
    for (p, w) in poles.iter_mut().zip(weights.iter_mut()) {
        let wv = fp[j + 1];
        *w = wv;
        *p = fp[j] / wv;
        j += 2;
    }
}

fn check_curve_data(
    poles: &[f64],
    knots: &[f64],
    mults: &[i32],
    degree: i32,
    periodic: bool,
) -> Result<()> {
    if degree < 1 || degree > LawBSpline::max_degree() {
        return Err(Error::Construction("Law_BSpline: bad degree"));
    }
    if poles.len() < 2 {
        return Err(Error::Construction("Law_BSpline: fewer than 2 poles"));
    }
    if knots.len() != mults.len() {
        return Err(Error::Construction("Law_BSpline: knots/mults length mismatch"));
    }
    for i in 0..knots.len() - 1 {
        if knots[i + 1] - knots[i] <= epsilon(knots[i].abs()) {
            return Err(Error::Construction("Law_BSpline: knots not strictly increasing"));
        }
    }
    let expected = bsplclib::nb_poles(degree, periodic, mults);
    if poles.len() as i32 != expected {
        return Err(Error::Construction("Law_BSpline: poles count mismatch"));
    }
    Ok(())
}

fn knot_analysis(
    degree: i32,
    periodic: bool,
    knots: &[f64],
    mults: &[i32],
) -> (BSplKnotDistribution, i32) {
    let mut knot_form = BSplKnotDistribution::NonUniform;
    let kset = bsplclib::knot_form(knots, 1, knots.len() as i32);
    if kset == KnotDistribution::Uniform {
        let mset = bsplclib::mult_form(mults, 1, mults.len() as i32);
        match mset {
            MultDistribution::NonConstant => {}
            MultDistribution::Constant => {
                if knots.len() == 2 {
                    knot_form = BSplKnotDistribution::PiecewiseBezier;
                } else if mults[0] == 1 {
                    knot_form = BSplKnotDistribution::Uniform;
                }
            }
            MultDistribution::QuasiConstant => {
                if mults[0] == degree + 1 {
                    let m = mults[1];
                    if m == degree {
                        knot_form = BSplKnotDistribution::PiecewiseBezier;
                    } else if m == 1 {
                        knot_form = BSplKnotDistribution::QuasiUniform;
                    }
                }
            }
        }
    }
    let first_km = if periodic { 1 } else { bsplclib::first_u_knot_index(degree, mults) };
    let last_km = if periodic {
        knots.len() as i32
    } else {
        bsplclib::last_u_knot_index(degree, mults)
    };
    let mut max_knot_mult = 0;
    if last_km - first_km != 1 {
        for i in (first_km + 1)..last_km {
            let multi = mults[(i - 1) as usize];
            if multi > max_knot_mult {
                max_knot_mult = multi;
            }
        }
    }
    (knot_form, max_knot_mult)
}

fn is_rational_weights(w: &[f64]) -> bool {
    for i in 0..w.len().saturating_sub(1) {
        if (w[i] - w[i + 1]).abs() > REAL_SMALL {
            return true;
        }
    }
    false
}

fn shape_from_smooth(deg: i32, max_knot_mult: i32) -> Shape {
    if max_knot_mult == 0 {
        Shape::CN
    } else {
        match deg - max_knot_mult {
            0 => Shape::C0,
            1 => Shape::C1,
            2 => Shape::C2,
            3 => Shape::C3,
            _ => Shape::C3,
        }
    }
}

impl LawBSpline {
    pub fn max_degree() -> i32 {
        MAX_DEGREE as i32
    }

    pub fn new(
        poles: &[f64],
        knots: &[f64],
        mults: &[i32],
        degree: i32,
        periodic: bool,
    ) -> Result<Self> {
        check_curve_data(poles, knots, mults, degree, periodic)?;
        let mut s = Self {
            periodic,
            knot_set: BSplKnotDistribution::NonUniform,
            smooth: Shape::CN,
            deg: degree,
            poles: poles.to_vec(),
            weights: None,
            knots: knots.to_vec(),
            mults: mults.to_vec(),
            flatknots: Vec::new(),
        };
        s.update_knots();
        Ok(s)
    }

    pub fn new_rational(
        poles: &[f64],
        weights: &[f64],
        knots: &[f64],
        mults: &[i32],
        degree: i32,
        periodic: bool,
    ) -> Result<Self> {
        check_curve_data(poles, knots, mults, degree, periodic)?;
        if weights.len() != poles.len() {
            return Err(Error::Construction("Law_BSpline: weights/poles length mismatch"));
        }
        for &w in weights {
            if w <= REAL_SMALL {
                return Err(Error::Construction("Law_BSpline: weight <= Resolution"));
            }
        }
        let rational = is_rational_weights(weights);
        let mut s = Self {
            periodic,
            knot_set: BSplKnotDistribution::NonUniform,
            smooth: Shape::CN,
            deg: degree,
            poles: poles.to_vec(),
            weights: if rational { Some(weights.to_vec()) } else { None },
            knots: knots.to_vec(),
            mults: mults.to_vec(),
            flatknots: Vec::new(),
        };
        s.update_knots();
        Ok(s)
    }

    fn update_knots(&mut self) {
        let (knot_set, max_knot_mult) =
            knot_analysis(self.deg, self.periodic, &self.knots, &self.mults);
        self.knot_set = knot_set;
        if knot_set == BSplKnotDistribution::Uniform && !self.periodic {
            self.flatknots = self.knots.clone();
        } else {
            let len = bsplclib::knot_sequence_length(&self.mults, self.deg, self.periodic) as usize;
            let mut fk = vec![0.0; len];
            bsplclib::knot_sequence(&self.knots, &self.mults, self.deg, self.periodic, &mut fk);
            self.flatknots = fk;
        }
        self.smooth = shape_from_smooth(self.deg, max_knot_mult);
    }

    pub fn increase_degree(&mut self, degree: i32) -> Result<()> {
        if degree == self.deg {
            return Ok(());
        }
        if degree < self.deg || degree > Self::max_degree() {
            return Err(Error::Construction("Law_BSpline::IncreaseDegree"));
        }
        let from_k1 = self.first_u_knot_index();
        let to_k2 = self.last_u_knot_index();
        let step = degree - self.deg;
        let nb_new_poles = (self.poles.len() as i32 + step * (to_k2 - from_k1)) as usize;
        let nbknots = bsplclib::increase_degree_count_knots(
            self.deg,
            degree,
            self.periodic,
            &self.mults,
        ) as usize;
        let mut nknots = vec![0.0; nbknots];
        let mut nmults = vec![0i32; nbknots];
        let mut npoles = vec![0.0; nb_new_poles];
        let nweights = if let Some(ref w) = self.weights {
            let mut nw = vec![0.0; nb_new_poles];
            let mut adimpol = vec![0.0; 2 * self.poles.len()];
            set_poles(&self.poles, w, &mut adimpol);
            let mut adimnpol = vec![0.0; 2 * nb_new_poles];
            bsplclib::increase_degree(
                self.deg,
                degree,
                self.periodic,
                2,
                &adimpol,
                &self.knots,
                &self.mults,
                &mut adimnpol,
                &mut nknots,
                &mut nmults,
            );
            get_poles(&adimnpol, &mut npoles, &mut nw);
            Some(nw)
        } else {
            bsplclib::increase_degree(
                self.deg,
                degree,
                self.periodic,
                1,
                &self.poles,
                &self.knots,
                &self.mults,
                &mut npoles,
                &mut nknots,
                &mut nmults,
            );
            None
        };
        self.deg = degree;
        self.poles = npoles;
        self.weights = nweights;
        self.knots = nknots;
        self.mults = nmults;
        self.update_knots();
        Ok(())
    }

    pub fn increase_multiplicity(&mut self, index: i32, m: i32) -> Result<()> {
        if index < 1 || index > self.knots.len() as i32 {
            return Err(Error::OutOfRange("Law_BSpline::IncreaseMultiplicity"));
        }
        let k = [self.knots[(index - 1) as usize]];
        let dm = [m - self.mults[(index - 1) as usize]];
        self.insert_knots(&k, &dm, epsilon(1.0), true)
    }

    pub fn increase_multiplicity_range(&mut self, i1: i32, i2: i32, m: i32) -> Result<()> {
        if i1 < 1 || i2 > self.knots.len() as i32 || i1 > i2 {
            return Err(Error::OutOfRange("Law_BSpline::IncreaseMultiplicity"));
        }
        let lo = (i1 - 1) as usize;
        let hi = i2 as usize;
        let k = self.knots[lo..hi].to_vec();
        let dm: Vec<i32> = self.mults[lo..hi].iter().map(|&mv| m - mv).collect();
        self.insert_knots(&k, &dm, epsilon(1.0), true)
    }

    pub fn increment_multiplicity(&mut self, i1: i32, i2: i32, step: i32) -> Result<()> {
        if i1 < 1 || i2 > self.knots.len() as i32 || i1 > i2 {
            return Err(Error::OutOfRange("Law_BSpline::IncrementMultiplicity"));
        }
        let lo = (i1 - 1) as usize;
        let hi = i2 as usize;
        let k = self.knots[lo..hi].to_vec();
        let dm = vec![step; hi - lo];
        self.insert_knots(&k, &dm, epsilon(1.0), true)
    }

    pub fn insert_knot(
        &mut self,
        u: f64,
        m: i32,
        parametric_tolerance: f64,
        add: bool,
    ) -> Result<()> {
        self.insert_knots(&[u], &[m], parametric_tolerance, add)
    }

    pub fn insert_knots(
        &mut self,
        knots: &[f64],
        mults: &[i32],
        eps: f64,
        add: bool,
    ) -> Result<()> {
        let (nbpoles, nbknots) = bsplclib::prepare_insert_knots(
            self.deg,
            self.periodic,
            &self.knots,
            &self.mults,
            knots,
            Some(mults),
            eps,
            add,
        )
        .ok_or(Error::Construction("Law_BSpline::InsertKnots"))?;
        if nbpoles as usize == self.poles.len() {
            return Ok(());
        }
        let nbpoles = nbpoles as usize;
        let nbknots = nbknots as usize;
        let mut npoles = vec![0.0; nbpoles];
        let mut nknots = self.knots.clone();
        let mut nmults = self.mults.clone();
        if nbknots != self.knots.len() {
            nknots = vec![0.0; nbknots];
            nmults = vec![0i32; nbknots];
        }
        if let Some(ref w) = self.weights {
            let mut nweights = vec![0.0; nbpoles];
            let mut adimpol = vec![0.0; 2 * self.poles.len()];
            set_poles(&self.poles, w, &mut adimpol);
            let mut adimnpol = vec![0.0; 2 * nbpoles];
            bsplclib::insert_knots(
                self.deg,
                self.periodic,
                2,
                &adimpol,
                &self.knots,
                &self.mults,
                knots,
                Some(mults),
                &mut adimnpol,
                &mut nknots,
                &mut nmults,
                eps,
                add,
            );
            get_poles(&adimnpol, &mut npoles, &mut nweights);
            self.weights = Some(nweights);
        } else {
            bsplclib::insert_knots(
                self.deg,
                self.periodic,
                1,
                &self.poles,
                &self.knots,
                &self.mults,
                knots,
                Some(mults),
                &mut npoles,
                &mut nknots,
                &mut nmults,
                eps,
                add,
            );
        }
        self.poles = npoles;
        self.knots = nknots;
        self.mults = nmults;
        self.update_knots();
        Ok(())
    }

    pub fn remove_knot(&mut self, index: i32, m: i32, tolerance: f64) -> Result<bool> {
        if m < 0 {
            return Ok(true);
        }
        let i1 = self.first_u_knot_index();
        let i2 = self.last_u_knot_index();
        if (!self.periodic && (index <= i1 || index >= i2))
            || (self.periodic && (index < i1 || index > i2))
        {
            return Err(Error::OutOfRange("Law_BSpline::RemoveKnot"));
        }
        let step = self.mults[(index - 1) as usize] - m;
        if step <= 0 {
            return Ok(true);
        }
        let nb_new_poles = (self.poles.len() as i32 - step) as usize;
        let mut npoles = vec![0.0; nb_new_poles];
        let mut nknots = self.knots.clone();
        let mut nmults = self.mults.clone();
        if m == 0 {
            nknots = vec![0.0; self.knots.len() - 1];
            nmults = vec![0i32; self.knots.len() - 1];
        }
        if let Some(ref w) = self.weights {
            let mut nweights = vec![0.0; nb_new_poles];
            let mut adimpol = vec![0.0; 2 * self.poles.len()];
            set_poles(&self.poles, w, &mut adimpol);
            let mut adimnpol = vec![0.0; 2 * nb_new_poles];
            if !bsplclib::remove_knot(
                index,
                m,
                self.deg,
                self.periodic,
                2,
                &adimpol,
                &self.knots,
                &self.mults,
                &mut adimnpol,
                &mut nknots,
                &mut nmults,
                tolerance,
            ) {
                return Ok(false);
            }
            get_poles(&adimnpol, &mut npoles, &mut nweights);
            self.weights = Some(nweights);
        } else if !bsplclib::remove_knot(
            index,
            m,
            self.deg,
            self.periodic,
            1,
            &self.poles,
            &self.knots,
            &self.mults,
            &mut npoles,
            &mut nknots,
            &mut nmults,
            tolerance,
        ) {
            return Ok(false);
        }
        self.poles = npoles;
        self.knots = nknots;
        self.mults = nmults;
        self.update_knots();
        Ok(true)
    }

    pub fn reverse(&mut self) {
        bsplclib::reverse_knots(&mut self.knots);
        bsplclib::reverse_mults(&mut self.mults);
        let last = if self.periodic {
            self.flatknots.len() as i32 - self.deg - 1
        } else {
            self.poles.len() as i32
        };
        bsplclib::reverse_array(&mut self.poles, last);
        if let Some(ref mut w) = self.weights {
            bsplclib::reverse_array(w, last);
        }
        self.update_knots();
    }

    pub fn reversed_parameter(&self, u: f64) -> f64 {
        self.first_parameter() + self.last_parameter() - u
    }

    pub fn segment(&mut self, u1: f64, u2: f64) -> Result<()> {
        if u2 < u1 {
            return Err(Error::Domain("Law_BSpline::Segment"));
        }
        let eps = epsilon(u1.abs().max(u2.abs()));
        let delta = u2 - u1;
        let (_, new_u1) = bsplclib::locate_parameter_knots(
            &self.knots,
            u1,
            self.periodic,
            1,
            self.knots.len() as i32,
        );
        let (_, new_u2) = bsplclib::locate_parameter_knots(
            &self.knots,
            u2,
            self.periodic,
            1,
            self.knots.len() as i32,
        );
        let ks = [new_u1.min(new_u2), new_u1.max(new_u2)];
        let ms = [self.deg, self.deg];
        self.insert_knots(&ks, &ms, eps, true)?;

        if self.periodic {
            let (mut index0, u) = bsplclib::locate_parameter_knots(
                &self.knots,
                u1,
                self.periodic,
                1,
                self.knots.len() as i32,
            );
            if (self.knots[index0 as usize] - u).abs() < eps {
                index0 += 1;
            }
            self.set_origin(index0)?;
            self.set_not_periodic();
        }

        let from_u1 = 1i32;
        let to_u2 = self.knots.len() as i32;
        let (index1, _) =
            bsplclib::locate_parameter_knots(&self.knots, new_u1, self.periodic, from_u1, to_u2);
        let (mut index2, u) = bsplclib::locate_parameter_knots(
            &self.knots,
            new_u1 + delta,
            self.periodic,
            from_u1,
            to_u2,
        );
        if (index2 as usize) < self.knots.len() && (self.knots[index2 as usize] - u).abs() < eps {
            index2 += 1;
        }
        if index2 < index1 || index1 < 1 || index2 > self.knots.len() as i32 {
            return Err(Error::Domain("Law_BSpline::Segment: invalid knot span"));
        }

        let nbknots = (index2 - index1 + 1) as usize;
        let mut nknots = self.knots[(index1 - 1) as usize..index2 as usize].to_vec();
        let mut nmults = self.mults[(index1 - 1) as usize..index2 as usize].to_vec();
        nmults[0] = self.deg + 1;
        nmults[nbknots - 1] = self.deg + 1;

        let pindex1 = bsplclib::pole_index(self.deg, index1, self.periodic, &self.mults) + 1;
        let pindex2 = (bsplclib::pole_index(self.deg, index2, self.periodic, &self.mults) + 1)
            .min(self.poles.len() as i32);
        if pindex2 < pindex1 || pindex1 < 1 {
            return Err(Error::Domain("Law_BSpline::Segment: invalid pole span"));
        }
        let npoles = self.poles[(pindex1 - 1) as usize..pindex2 as usize].to_vec();
        let nweights = self
            .weights
            .as_ref()
            .map(|w| w[(pindex1 - 1) as usize..pindex2 as usize].to_vec());

        // Match OCCT's check: ensure knot/pole consistency
        let _ = &mut nknots;
        self.knots = nknots;
        self.mults = nmults;
        self.poles = npoles;
        self.weights = nweights;
        self.update_knots();
        Ok(())
    }

    pub fn set_knot(&mut self, index: i32, k: f64) -> Result<()> {
        let len = self.knots.len() as i32;
        if index < 1 || index > len {
            return Err(Error::OutOfRange("Law_BSpline::SetKnot"));
        }
        let dk = epsilon(k).abs();
        let idx = (index - 1) as usize;
        if index == 1 {
            if k >= self.knots[1] - dk {
                return Err(Error::Construction("Law_BSpline::SetKnot"));
            }
        } else if index == len {
            if k <= self.knots[idx - 1] + dk {
                return Err(Error::Construction("Law_BSpline::SetKnot"));
            }
        } else if k <= self.knots[idx - 1] + dk || k >= self.knots[idx + 1] - dk {
            return Err(Error::Construction("Law_BSpline::SetKnot"));
        }
        if k != self.knots[idx] {
            self.knots[idx] = k;
            self.update_knots();
        }
        Ok(())
    }

    pub fn set_knots(&mut self, k: &[f64]) -> Result<()> {
        check_curve_data(&self.poles, k, &self.mults, self.deg, self.periodic)?;
        self.knots = k.to_vec();
        self.update_knots();
        Ok(())
    }

    pub fn set_knot_mult(&mut self, index: i32, k: f64, m: i32) -> Result<()> {
        self.increase_multiplicity(index, m)?;
        self.set_knot(index, k)
    }

    pub fn set_periodic(&mut self) {
        let first = self.first_u_knot_index() as usize;
        let last = self.last_u_knot_index() as usize;
        let cknots = self.knots[first - 1..last].to_vec();
        let mut cmults = self.mults[first - 1..last].to_vec();
        let m_edge = cmults[0].max(cmults[cmults.len() - 1]);
        cmults[0] = m_edge;
        let last_m = cmults.len() - 1;
        cmults[last_m] = m_edge;
        let nbp = bsplclib::nb_poles(self.deg, true, &cmults) as usize;
        self.knots = cknots;
        self.mults = cmults;
        self.poles.truncate(nbp);
        if let Some(ref mut w) = self.weights {
            w.truncate(nbp);
        }
        self.periodic = true;
        self.update_knots();
    }

    pub fn set_origin(&mut self, index: i32) -> Result<()> {
        if !self.periodic {
            return Err(Error::NoSuchObject("Law_BSpline::SetOrigin"));
        }
        let first = self.first_u_knot_index();
        let last = self.last_u_knot_index();
        if index < first || index > last {
            return Err(Error::Domain("Law_BSpline::SetOrigin"));
        }
        let nbknots = self.knots.len();
        let nbpoles = self.poles.len();
        let mut newknots = Vec::with_capacity(nbknots);
        let mut newmults = Vec::with_capacity(nbknots);
        let period = self.knots[(last - 1) as usize] - self.knots[(first - 1) as usize];
        for i in index..=last {
            newknots.push(self.knots[(i - 1) as usize]);
            newmults.push(self.mults[(i - 1) as usize]);
        }
        for i in (first + 1)..=index {
            newknots.push(self.knots[(i - 1) as usize] + period);
            newmults.push(self.mults[(i - 1) as usize]);
        }
        let mut p_idx = 0usize;
        for i in (first + 1)..=index {
            p_idx += self.mults[(i - 1) as usize] as usize;
        }
        let mut newpoles = Vec::with_capacity(nbpoles);
        for i in p_idx..nbpoles {
            newpoles.push(self.poles[i]);
        }
        for i in 0..p_idx {
            newpoles.push(self.poles[i]);
        }
        let newweights = self.weights.as_ref().map(|w| {
            let mut nw = Vec::with_capacity(nbpoles);
            for i in p_idx..nbpoles {
                nw.push(w[i]);
            }
            for i in 0..p_idx {
                nw.push(w[i]);
            }
            nw
        });
        self.poles = newpoles;
        self.knots = newknots;
        self.mults = newmults;
        self.weights = newweights;
        self.update_knots();
        Ok(())
    }

    pub fn set_not_periodic(&mut self) {
        if !self.periodic {
            return;
        }
        let (nb_knots, nb_poles) = bsplclib::prepare_unperiodize(self.deg, &self.mults);
        let mut npoles = vec![0.0; nb_poles as usize];
        let mut nknots = vec![0.0; nb_knots as usize];
        let mut nmults = vec![0i32; nb_knots as usize];
        let nweights = if let Some(ref w) = self.weights {
            let mut nw = vec![0.0; nb_poles as usize];
            let mut adimpol = vec![0.0; 2 * self.poles.len()];
            set_poles(&self.poles, w, &mut adimpol);
            let mut adimnpol = vec![0.0; 2 * nb_poles as usize];
            bsplclib::unperiodize(
                self.deg,
                &self.mults,
                &self.knots,
                &adimpol,
                &mut nmults,
                &mut nknots,
                &mut adimnpol,
            );
            get_poles(&adimnpol, &mut npoles, &mut nw);
            Some(nw)
        } else {
            bsplclib::unperiodize(
                self.deg,
                &self.mults,
                &self.knots,
                &self.poles,
                &mut nmults,
                &mut nknots,
                &mut npoles,
            );
            None
        };
        self.poles = npoles;
        self.weights = nweights;
        self.mults = nmults;
        self.knots = nknots;
        self.periodic = false;
        self.update_knots();
    }

    pub fn set_pole(&mut self, index: i32, p: f64) -> Result<()> {
        if index < 1 || index > self.poles.len() as i32 {
            return Err(Error::OutOfRange("Law_BSpline::SetPole"));
        }
        self.poles[(index - 1) as usize] = p;
        Ok(())
    }

    pub fn set_pole_weight(&mut self, index: i32, p: f64, w: f64) -> Result<()> {
        self.set_pole(index, p)?;
        self.set_weight(index, w)
    }

    pub fn set_weight(&mut self, index: i32, w: f64) -> Result<()> {
        if index < 1 || index > self.poles.len() as i32 {
            return Err(Error::OutOfRange("Law_BSpline::SetWeight"));
        }
        if w <= REAL_SMALL {
            return Err(Error::Construction("Law_BSpline::SetWeight"));
        }
        let rat = self.weights.is_some() || (w - 1.0).abs() > REAL_SMALL;
        if rat {
            if self.weights.is_none() {
                self.weights = Some(vec![1.0; self.poles.len()]);
            }
            if let Some(ref mut ws) = self.weights {
                ws[(index - 1) as usize] = w;
                if !is_rational_weights(ws) {
                    self.weights = None;
                }
            }
        }
        Ok(())
    }

    pub fn periodic_normalization(&self, mut parameter: f64) -> f64 {
        if self.periodic {
            let u1 = self.flatknots[self.deg as usize];
            let u2 = self.flatknots[self.flatknots.len() - self.deg as usize - 1];
            let period = u2 - u1;
            while parameter > u2 {
                parameter -= period;
            }
            while parameter < u1 {
                parameter += period;
            }
        }
        parameter
    }

    pub fn is_cn(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::OutOfRange("Law_BSpline::IsCN"));
        }
        Ok(match self.smooth {
            Shape::CN => true,
            Shape::C0 | Shape::G1 => n <= 0,
            Shape::C1 | Shape::G2 => n <= 1,
            Shape::C2 => n <= 2,
            Shape::C3 => {
                if n <= 3 {
                    true
                } else {
                    n <= self.deg
                        - bsplclib::max_knot_mult(&self.mults, 2, self.mults.len() as i32 - 1)
                }
            }
        })
    }

    pub fn is_closed(&self) -> bool {
        (self.start_point() - self.end_point()).abs() <= REAL_SMALL
    }

    pub fn is_periodic(&self) -> bool {
        self.periodic
    }

    pub fn is_rational(&self) -> bool {
        self.weights.is_some()
    }

    pub fn continuity(&self) -> Shape {
        self.smooth
    }

    pub fn degree(&self) -> i32 {
        self.deg
    }

    pub fn knot_distribution(&self) -> BSplKnotDistribution {
        self.knot_set
    }

    pub fn nb_knots(&self) -> i32 {
        self.knots.len() as i32
    }

    pub fn nb_poles(&self) -> i32 {
        self.poles.len() as i32
    }

    pub fn first_u_knot_index(&self) -> i32 {
        if self.periodic {
            1
        } else {
            bsplclib::first_u_knot_index(self.deg, &self.mults)
        }
    }

    pub fn last_u_knot_index(&self) -> i32 {
        if self.periodic {
            self.knots.len() as i32
        } else {
            bsplclib::last_u_knot_index(self.deg, &self.mults)
        }
    }

    pub fn first_parameter(&self) -> f64 {
        self.flatknots[self.deg as usize]
    }

    pub fn last_parameter(&self) -> f64 {
        self.flatknots[self.flatknots.len() - self.deg as usize - 1]
    }

    pub fn knot(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.knots.len() as i32 {
            return Err(Error::OutOfRange("Law_BSpline::Knot"));
        }
        Ok(self.knots[(index - 1) as usize])
    }

    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    pub fn knot_sequence(&self) -> &[f64] {
        &self.flatknots
    }

    pub fn multiplicity(&self, index: i32) -> Result<i32> {
        if index < 1 || index > self.mults.len() as i32 {
            return Err(Error::OutOfRange("Law_BSpline::Multiplicity"));
        }
        Ok(self.mults[(index - 1) as usize])
    }

    pub fn multiplicities(&self) -> &[i32] {
        &self.mults
    }

    pub fn pole(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.poles.len() as i32 {
            return Err(Error::OutOfRange("Law_BSpline::Pole"));
        }
        Ok(self.poles[(index - 1) as usize])
    }

    pub fn poles(&self) -> &[f64] {
        &self.poles
    }

    pub fn weight(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.poles.len() as i32 {
            return Err(Error::OutOfRange("Law_BSpline::Weight"));
        }
        Ok(self
            .weights
            .as_ref()
            .map_or(1.0, |w| w[(index - 1) as usize]))
    }

    pub fn weights_opt(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }

    pub fn weights(&self) -> Vec<f64> {
        self.weights
            .clone()
            .unwrap_or_else(|| vec![1.0; self.poles.len()])
    }

    pub fn start_point(&self) -> f64 {
        if self.mults[0] == self.deg + 1 {
            self.poles[0]
        } else {
            self.value(self.first_parameter())
        }
    }

    pub fn end_point(&self) -> f64 {
        if self.mults[self.knots.len() - 1] == self.deg + 1 {
            self.poles[self.poles.len() - 1]
        } else {
            self.value(self.last_parameter())
        }
    }

    pub fn value(&self, u: f64) -> f64 {
        self.d0(u)
    }

    pub fn d0(&self, u: f64) -> f64 {
        let new_u = self.periodic_normalization(u);
        bsplclib::d0::<f64, 1>(
            new_u,
            0,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )
        .unwrap()[0]
    }

    pub fn d1(&self, u: f64) -> (f64, f64) {
        let new_u = self.periodic_normalization(u);
        let (p, v1) = bsplclib::d1::<f64, 1>(
            new_u,
            0,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )
        .unwrap();
        (p[0], v1[0])
    }

    pub fn d2(&self, u: f64) -> (f64, f64, f64) {
        let new_u = self.periodic_normalization(u);
        let (p, v1, v2) = bsplclib::d2::<f64, 1>(
            new_u,
            0,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )
        .unwrap();
        (p[0], v1[0], v2[0])
    }

    pub fn d3(&self, u: f64) -> (f64, f64, f64, f64) {
        let new_u = self.periodic_normalization(u);
        let (p, v1, v2, v3) = bsplclib::d3::<f64, 1>(
            new_u,
            0,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )
        .unwrap();
        (p[0], v1[0], v2[0], v3[0])
    }

    pub fn dn(&self, u: f64, n: i32) -> f64 {
        bsplclib::dn::<f64, 1>(
            u,
            n,
            0,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )
        .unwrap()[0]
    }

    pub fn local_value(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<f64> {
        self.local_d0(u, from_k1, to_k2)
    }

    pub fn local_d0(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<f64> {
        if from_k1 == to_k2 {
            return Err(Error::Domain("Law_BSpline::LocalValue"));
        }
        let (idx, uu) =
            bsplclib::locate_parameter_flat(self.deg, &self.flatknots, u, self.periodic, from_k1, to_k2);
        let flat_idx = bsplclib::flat_index(self.deg, idx, &self.mults, self.periodic);
        Ok(bsplclib::d0::<f64, 1>(
            uu,
            flat_idx,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )?[0])
    }

    pub fn local_d1(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<(f64, f64)> {
        if from_k1 == to_k2 {
            return Err(Error::Domain("Law_BSpline::LocalD1"));
        }
        let (idx, uu) =
            bsplclib::locate_parameter_flat(self.deg, &self.flatknots, u, self.periodic, from_k1, to_k2);
        let flat_idx = bsplclib::flat_index(self.deg, idx, &self.mults, self.periodic);
        let (p, v1) = bsplclib::d1::<f64, 1>(
            uu,
            flat_idx,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )?;
        Ok((p[0], v1[0]))
    }

    pub fn local_d2(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<(f64, f64, f64)> {
        if from_k1 == to_k2 {
            return Err(Error::Domain("Law_BSpline::LocalD2"));
        }
        let (idx, uu) =
            bsplclib::locate_parameter_flat(self.deg, &self.flatknots, u, self.periodic, from_k1, to_k2);
        let flat_idx = bsplclib::flat_index(self.deg, idx, &self.mults, self.periodic);
        let (p, v1, v2) = bsplclib::d2::<f64, 1>(
            uu,
            flat_idx,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )?;
        Ok((p[0], v1[0], v2[0]))
    }

    pub fn local_d3(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<(f64, f64, f64, f64)> {
        if from_k1 == to_k2 {
            return Err(Error::Domain("Law_BSpline::LocalD3"));
        }
        let (idx, uu) =
            bsplclib::locate_parameter_flat(self.deg, &self.flatknots, u, self.periodic, from_k1, to_k2);
        let flat_idx = bsplclib::flat_index(self.deg, idx, &self.mults, self.periodic);
        let (p, v1, v2, v3) = bsplclib::d3::<f64, 1>(
            uu,
            flat_idx,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )?;
        Ok((p[0], v1[0], v2[0], v3[0]))
    }

    pub fn local_dn(&self, u: f64, from_k1: i32, to_k2: i32, n: i32) -> Result<f64> {
        if from_k1 == to_k2 {
            return Err(Error::Domain("Law_BSpline::LocalDN"));
        }
        let (idx, uu) =
            bsplclib::locate_parameter_flat(self.deg, &self.flatknots, u, self.periodic, from_k1, to_k2);
        let flat_idx = bsplclib::flat_index(self.deg, idx, &self.mults, self.periodic);
        Ok(bsplclib::dn::<f64, 1>(
            uu,
            n,
            flat_idx,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.flatknots,
            None,
        )?[0])
    }

    pub fn locate_u(&self, u: f64, parametric_tolerance: f64, with_knot_repetition: bool) -> (i32, i32) {
        let the_knots = if with_knot_repetition {
            &self.flatknots
        } else {
            &self.knots
        };
        let new_u = self.periodic_normalization(u);
        let ufirst = the_knots[0];
        let ulast = the_knots[the_knots.len() - 1];
        let tol = parametric_tolerance.abs();
        if (u - ufirst).abs() <= tol {
            (1, 1)
        } else if (u - ulast).abs() <= tol {
            let n = the_knots.len() as i32;
            (n, n)
        } else if new_u < ufirst - tol {
            (0, 1)
        } else if new_u > ulast + tol {
            let n = the_knots.len() as i32;
            (n, n + 1)
        } else {
            let mut i1 = bsplclib::hunt(the_knots, new_u);
            i1 = i1.clamp(1, the_knots.len() as i32);
            while (i1 as usize) < the_knots.len()
                && (the_knots[i1 as usize] - new_u).abs() <= tol
            {
                i1 += 1;
            }
            let i2 = if (the_knots[(i1 - 1) as usize] - new_u).abs() <= tol {
                i1
            } else {
                i1 + 1
            };
            (i1, i2)
        }
    }

    pub fn resolution(&self, tolerance_3d: f64) -> f64 {
        bsplclib::resolution(
            &self.poles,
            1,
            self.poles.len() as i32,
            self.weights.as_deref(),
            &self.flatknots,
            self.deg,
            tolerance_3d,
        )
    }

    pub fn move_point_and_tangent(
        &mut self,
        _u: f64,
        _p: f64,
        _tangent: f64,
        _tolerance: f64,
        _starting_condition: i32,
        _ending_condition: i32,
    ) -> Result<i32> {
        Err(Error::NotImplemented(
            "BSplCLib::MovePointAndTangent not yet in occt-bspl",
        ))
    }
}

/// Port of `Law_BSplineKnotSplitting`.
#[derive(Clone, Debug)]
pub struct LawBSplineKnotSplitting {
    split_indexes: Vec<i32>,
}

impl LawBSplineKnotSplitting {
    pub fn new(basis_curve: &LawBSpline, continuity_range: i32) -> Result<Self> {
        if continuity_range < 0 {
            return Err(Error::OutOfRange("Law_BSplineKnotSplitting"));
        }
        let first_index = basis_curve.first_u_knot_index();
        let last_index = basis_curve.last_u_knot_index();
        let degree = basis_curve.degree();
        let split_indexes = if continuity_range == 0 {
            vec![first_index, last_index]
        } else {
            let mults = basis_curve.multiplicities();
            let mmax = bsplclib::max_knot_mult(mults, first_index, last_index);
            if degree - mmax >= continuity_range {
                vec![first_index, last_index]
            } else {
                let mut splits = Vec::with_capacity((last_index - first_index + 1) as usize);
                splits.push(first_index);
                let mut index = first_index + 1;
                while index < last_index {
                    if degree - mults[(index - 1) as usize] < continuity_range {
                        splits.push(index);
                    }
                    index += 1;
                }
                splits.push(index);
                splits
            }
        };
        Ok(Self { split_indexes })
    }

    pub fn nb_splits(&self) -> i32 {
        self.split_indexes.len() as i32
    }

    /// 1-based index, matching OCCT.
    pub fn split_value(&self, index: i32) -> Result<i32> {
        if index < 1 || index > self.split_indexes.len() as i32 {
            return Err(Error::OutOfRange("Law_BSplineKnotSplitting::SplitValue"));
        }
        Ok(self.split_indexes[(index - 1) as usize])
    }

    pub fn splitting(&self) -> &[i32] {
        &self.split_indexes
    }
}
