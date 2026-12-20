// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiDS/`:
//! `ChFiDS_SurfData.{hxx,lxx,cxx}` and `ChFiDS_Stripe.{hxx,lxx,cxx}`.

use std::sync::Arc;

use occt_geom::geom2d::Curve2d;
use occt_gp::Pnt2d;
use occt_topo::Orientation;

use crate::chfids::spine::ChFiDSSpine;
use crate::chfids::{ChFiDSCommonPoint, ChFiDSFaceInterference};

/// Port of `ChFiDS_SurfData`.
#[derive(Clone, Debug)]
pub struct ChFiDSSurfData {
    pfirst_on_s1: ChFiDSCommonPoint,
    plast_on_s1: ChFiDSCommonPoint,
    pfirst_on_s2: ChFiDSCommonPoint,
    plast_on_s2: ChFiDSCommonPoint,
    intf1: ChFiDSFaceInterference,
    intf2: ChFiDSFaceInterference,
    p2df1: Pnt2d,
    p2dl1: Pnt2d,
    p2df2: Pnt2d,
    p2dl2: Pnt2d,
    ufspine: f64,
    ulspine: f64,
    myfirstextend: f64,
    mylastextend: f64,
    index_of_s1: i32,
    index_of_s2: i32,
    index_of_c1: i32,
    index_of_c2: i32,
    surf: i32,
    orientation: Orientation,
    twistons1: bool,
    twistons2: bool,
    isonepiece: bool,
}

impl Default for ChFiDSSurfData {
    fn default() -> Self {
        Self {
            pfirst_on_s1: ChFiDSCommonPoint::new(),
            plast_on_s1: ChFiDSCommonPoint::new(),
            pfirst_on_s2: ChFiDSCommonPoint::new(),
            plast_on_s2: ChFiDSCommonPoint::new(),
            intf1: ChFiDSFaceInterference::new(),
            intf2: ChFiDSFaceInterference::new(),
            p2df1: Pnt2d::new(0.0, 0.0),
            p2dl1: Pnt2d::new(0.0, 0.0),
            p2df2: Pnt2d::new(0.0, 0.0),
            p2dl2: Pnt2d::new(0.0, 0.0),
            ufspine: 0.0,
            ulspine: 0.0,
            myfirstextend: 0.0,
            mylastextend: 0.0,
            index_of_s1: 0,
            index_of_s2: 0,
            index_of_c1: 0,
            index_of_c2: 0,
            surf: 0,
            orientation: Orientation::Forward,
            twistons1: false,
            twistons2: false,
            isonepiece: false,
        }
    }
}

impl ChFiDSSurfData {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn copy_from(&mut self, other: &Self) {
        *self = other.clone();
    }

    pub fn index(&self, of_s: i32) -> i32 {
        if of_s == 1 {
            self.index_of_s1
        } else {
            self.index_of_s2
        }
    }

    pub fn index_of_s1(&self) -> i32 {
        self.index_of_s1
    }
    pub fn index_of_s2(&self) -> i32 {
        self.index_of_s2
    }
    pub fn change_index_of_s1(&mut self, idx: i32) {
        self.index_of_s1 = idx;
    }
    pub fn change_index_of_s2(&mut self, idx: i32) {
        self.index_of_s2 = idx;
    }

    pub fn index_of_c1(&self) -> i32 {
        self.index_of_c1
    }
    pub fn index_of_c2(&self) -> i32 {
        self.index_of_c2
    }
    pub fn change_index_of_c1(&mut self, idx: i32) {
        self.index_of_c1 = idx;
    }
    pub fn change_index_of_c2(&mut self, idx: i32) {
        self.index_of_c2 = idx;
    }

    pub fn surf(&self) -> i32 {
        self.surf
    }
    pub fn change_surf(&mut self, idx: i32) {
        self.surf = idx;
    }

    pub fn orientation(&self) -> Orientation {
        self.orientation
    }
    pub fn change_orientation(&mut self) -> &mut Orientation {
        &mut self.orientation
    }

    pub fn is_on_curve1(&self) -> bool {
        self.index_of_c1 != 0
    }
    pub fn is_on_curve2(&self) -> bool {
        self.index_of_c2 != 0
    }
    pub fn twist_on_s1(&self) -> bool {
        self.twistons1
    }
    pub fn twist_on_s2(&self) -> bool {
        self.twistons2
    }
    pub fn set_twist_on_s1(&mut self, t: bool) {
        self.twistons1 = t;
    }
    pub fn set_twist_on_s2(&mut self, t: bool) {
        self.twistons2 = t;
    }
    pub fn is_one_piece(&self) -> bool {
        self.isonepiece
    }
    pub fn set_is_one_piece(&mut self, b: bool) {
        self.isonepiece = b;
    }

    pub fn interference(&self, on_s: i32) -> &ChFiDSFaceInterference {
        if on_s == 1 {
            &self.intf1
        } else {
            &self.intf2
        }
    }

    pub fn interference_mut(&mut self, on_s: i32) -> &mut ChFiDSFaceInterference {
        if on_s == 1 {
            &mut self.intf1
        } else {
            &mut self.intf2
        }
    }

    pub fn interference_on_s1(&self) -> &ChFiDSFaceInterference {
        &self.intf1
    }
    pub fn interference_on_s2(&self) -> &ChFiDSFaceInterference {
        &self.intf2
    }
    pub fn change_interference_on_s1(&mut self) -> &mut ChFiDSFaceInterference {
        &mut self.intf1
    }
    pub fn change_interference_on_s2(&mut self) -> &mut ChFiDSFaceInterference {
        &mut self.intf2
    }

    pub fn vertex(&self, first: bool, on_s: i32) -> &ChFiDSCommonPoint {
        match (first, on_s) {
            (true, 1) => &self.pfirst_on_s1,
            (true, _) => &self.pfirst_on_s2,
            (false, 1) => &self.plast_on_s1,
            (false, _) => &self.plast_on_s2,
        }
    }

    pub fn vertex_mut(&mut self, first: bool, on_s: i32) -> &mut ChFiDSCommonPoint {
        match (first, on_s) {
            (true, 1) => &mut self.pfirst_on_s1,
            (true, _) => &mut self.pfirst_on_s2,
            (false, 1) => &mut self.plast_on_s1,
            (false, _) => &mut self.plast_on_s2,
        }
    }

    pub fn first_spine_param(&self) -> f64 {
        self.ufspine
    }
    pub fn last_spine_param(&self) -> f64 {
        self.ulspine
    }
    pub fn set_first_spine_param(&mut self, par: f64) {
        self.ufspine = par;
    }
    pub fn set_last_spine_param(&mut self, par: f64) {
        self.ulspine = par;
    }

    pub fn first_extension_value(&self) -> f64 {
        self.myfirstextend
    }
    pub fn last_extension_value(&self) -> f64 {
        self.mylastextend
    }
    pub fn set_first_extension_value(&mut self, ext: f64) {
        self.myfirstextend = ext;
    }
    pub fn set_last_extension_value(&mut self, ext: f64) {
        self.mylastextend = ext;
    }

    pub fn get_2d_points(&self) -> (Pnt2d, Pnt2d, Pnt2d, Pnt2d) {
        (self.p2df1, self.p2dl1, self.p2df2, self.p2dl2)
    }

    pub fn get_2d_point(&self, first: bool, on_s: i32) -> Pnt2d {
        match (first, on_s) {
            (true, 1) => self.p2df1,
            (false, 1) => self.p2dl1,
            (true, 2) => self.p2df2,
            _ => self.p2dl2,
        }
    }

    pub fn set_2d_points(&mut self, p2df1: Pnt2d, p2dl1: Pnt2d, p2df2: Pnt2d, p2dl2: Pnt2d) {
        self.p2df1 = p2df1;
        self.p2dl1 = p2dl1;
        self.p2df2 = p2df2;
        self.p2dl2 = p2dl2;
    }
}

/// Port of `ChFiDS_Stripe`.
#[derive(Clone)]
pub struct ChFiDSStripe {
    pardeb1: f64,
    parfin1: f64,
    pardeb2: f64,
    parfin2: f64,
    my_spine: Option<ChFiDSSpine>,
    my_hdata: Vec<Arc<ChFiDSSurfData>>,
    pcrv1: Option<Curve2d>,
    pcrv2: Option<Curve2d>,
    my_choix: i32,
    index_of_solid: i32,
    index_of_curve1: i32,
    index_of_curve2: i32,
    index_first_p_on_s1: i32,
    index_last_p_on_s1: i32,
    index_first_p_on_s2: i32,
    index_last_p_on_s2: i32,
    beg_filled: i32,
    end_filled: i32,
    my_or1: Orientation,
    my_or2: Orientation,
    orcurv1: Orientation,
    orcurv2: Orientation,
}

impl Default for ChFiDSStripe {
    fn default() -> Self {
        Self::new()
    }
}

impl ChFiDSStripe {
    pub fn new() -> Self {
        Self {
            pardeb1: 0.0,
            parfin1: 0.0,
            pardeb2: 0.0,
            parfin2: 0.0,
            my_spine: None,
            my_hdata: Vec::new(),
            pcrv1: None,
            pcrv2: None,
            my_choix: 0,
            index_of_solid: 0,
            index_of_curve1: 0,
            index_of_curve2: 0,
            index_first_p_on_s1: 0,
            index_last_p_on_s1: 0,
            index_first_p_on_s2: 0,
            index_last_p_on_s2: 0,
            beg_filled: 0,
            end_filled: 0,
            my_or1: Orientation::Forward,
            my_or2: Orientation::Forward,
            orcurv1: Orientation::Forward,
            orcurv2: Orientation::Forward,
        }
    }

    /// Faithful quirk from `ChFiDS_Stripe.cxx`: clears `pcrv1` twice and leaves `pcrv2`.
    pub fn reset(&mut self) {
        self.my_hdata.clear();
        self.orcurv1 = Orientation::Forward;
        self.orcurv2 = Orientation::Forward;
        self.pcrv1 = None;
        if let Some(sp) = &mut self.my_spine {
            sp.reset(false);
        }
    }

    pub fn set_of_surf_data(&self) -> &[Arc<ChFiDSSurfData>] {
        &self.my_hdata
    }

    pub fn change_set_of_surf_data(&mut self) -> &mut Vec<Arc<ChFiDSSurfData>> {
        &mut self.my_hdata
    }

    pub fn spine(&self) -> Option<&ChFiDSSpine> {
        self.my_spine.as_ref()
    }

    pub fn change_spine(&mut self) -> &mut Option<ChFiDSSpine> {
        &mut self.my_spine
    }

    pub fn choix(&self) -> i32 {
        self.my_choix
    }
    pub fn set_choix(&mut self, c: i32) {
        self.my_choix = c;
    }

    pub fn parameters(&self, first: bool) -> (f64, f64) {
        if first {
            (self.pardeb1, self.parfin1)
        } else {
            (self.pardeb2, self.parfin2)
        }
    }

    pub fn set_parameters(&mut self, first: bool, pdeb: f64, pfin: f64) {
        if first {
            self.pardeb1 = pdeb;
            self.parfin1 = pfin;
        } else {
            self.pardeb2 = pdeb;
            self.parfin2 = pfin;
        }
    }

    pub fn curve(&self, first: bool) -> i32 {
        if first {
            self.index_of_curve1
        } else {
            self.index_of_curve2
        }
    }

    pub fn set_curve(&mut self, index: i32, first: bool) {
        if first {
            self.index_of_curve1 = index;
        } else {
            self.index_of_curve2 = index;
        }
    }

    pub fn p_curve(&self, first: bool) -> Option<&Curve2d> {
        if first {
            self.pcrv1.as_ref()
        } else {
            self.pcrv2.as_ref()
        }
    }

    pub fn change_p_curve(&mut self, first: bool) -> &mut Option<Curve2d> {
        if first {
            &mut self.pcrv1
        } else {
            &mut self.pcrv2
        }
    }

    pub fn orientation_on_s(&self, on_s: i32) -> Orientation {
        if on_s == 1 {
            self.my_or1
        } else {
            self.my_or2
        }
    }

    pub fn set_orientation_on_s(&mut self, or: Orientation, on_s: i32) {
        if on_s == 1 {
            self.my_or1 = or;
        } else {
            self.my_or2 = or;
        }
    }

    pub fn orientation_curve(&self, first: bool) -> Orientation {
        if first {
            self.orcurv1
        } else {
            self.orcurv2
        }
    }

    pub fn set_orientation_curve(&mut self, or: Orientation, first: bool) {
        if first {
            self.orcurv1 = or;
        } else {
            self.orcurv2 = or;
        }
    }

    pub fn index_point(&self, first: bool, on_s: i32) -> i32 {
        match (first, on_s) {
            (true, 1) => self.index_first_p_on_s1,
            (true, _) => self.index_first_p_on_s2,
            (false, 1) => self.index_last_p_on_s1,
            (false, _) => self.index_last_p_on_s2,
        }
    }

    pub fn set_index_point(&mut self, index: i32, first: bool, on_s: i32) {
        match (first, on_s) {
            (true, 1) => self.index_first_p_on_s1 = index,
            (true, _) => self.index_first_p_on_s2 = index,
            (false, 1) => self.index_last_p_on_s1 = index,
            (false, _) => self.index_last_p_on_s2 = index,
        }
    }

    pub fn solid_index(&self) -> i32 {
        self.index_of_solid
    }
    pub fn set_solid_index(&mut self, index: i32) {
        self.index_of_solid = index;
    }

    pub fn in_ds(&mut self, first: bool, nb: i32) {
        if first {
            self.beg_filled = nb;
        } else {
            self.end_filled = nb;
        }
    }

    pub fn is_in_ds(&self, first: bool) -> i32 {
        if first {
            self.beg_filled
        } else {
            self.end_filled
        }
    }
}
