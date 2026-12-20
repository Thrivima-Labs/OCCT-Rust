// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_Shell.{hxx,lxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_Shell.{hxx,lxx,cxx}`: fix faces in a shell and consistently orient faces
//! across shared edges, splitting multiconnected/disconnected shells.

use std::collections::{HashMap, HashSet, VecDeque};

use occt_shapeanalysis::shape_analysis::ShapeAnalysisShell;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Compound, Edge, Face, Orientation, Shape, ShapeEnum, Shell};

use crate::face::ShapeFixFace;
use crate::root::ShapeFixRoot;

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

/// `ShapeFix_Shell`.
pub struct ShapeFixShell {
    pub root: ShapeFixRoot,
    shell: Shell,
    err_faces: Compound,
    status: i32,
    fix_face: ShapeFixFace,
    fix_face_mode: i32,
    fix_orientation_mode: i32,
    nb_shells: i32,
    non_manifold: bool,
}

impl Default for ShapeFixShell {
    fn default() -> Self {
        Self {
            root: ShapeFixRoot::new(),
            shell: Shell::default(),
            err_faces: Compound::default(),
            status: encode_status(Status::Ok),
            fix_face: ShapeFixFace::new(),
            fix_face_mode: -1,
            fix_orientation_mode: -1,
            nb_shells: 0,
            non_manifold: false,
        }
    }
}

impl ShapeFixShell {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_shell(shell: &Shell) -> Self {
        let mut s = Self::default();
        s.init(shell);
        s
    }

    pub fn init(&mut self, shell: &Shell) {
        self.root.set_shape(shell.as_shape().clone());
        self.shell = shell.clone();
        self.nb_shells = 0;
        self.status = encode_status(Status::Ok);
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.root.set_precision(preci);
        self.fix_face.set_precision(preci);
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.root.set_min_tolerance(mintol);
        self.fix_face.set_min_tolerance(mintol);
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.root.set_max_tolerance(maxtol);
        self.fix_face.set_max_tolerance(maxtol);
    }

    pub fn set_fix_face_mode(&mut self, v: i32) {
        self.fix_face_mode = v;
    }

    pub fn set_fix_orientation_mode(&mut self, v: i32) {
        self.fix_orientation_mode = v;
    }

    pub fn set_non_manifold_flag(&mut self, flag: bool) {
        self.non_manifold = flag;
    }

    pub fn fix_face_tool(&self) -> &ShapeFixFace {
        &self.fix_face
    }

    pub fn fix_face_tool_mut(&mut self) -> &mut ShapeFixFace {
        &mut self.fix_face
    }

    pub fn shell(&self) -> &Shell {
        &self.shell
    }

    pub fn shape(&self) -> Shape {
        if let Some(ctx) = self.root.context() {
            let mut c = ctx.clone();
            c.apply(self.shell.as_shape(), ShapeEnum::Shape)
        } else {
            self.shell.as_shape().clone()
        }
    }

    pub fn nb_shells(&self) -> i32 {
        self.nb_shells
    }

    pub fn error_faces(&self) -> &Compound {
        &self.err_faces
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    /// `ShapeFix_Shell::Perform`.
    pub fn perform(&mut self) -> bool {
        let mut status = false;
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }
        self.fix_face.set_context(self.root.context().cloned());

        if ShapeFixRoot::need_fix(self.fix_face_mode, true) {
            let s = self
                .root
                .context_mut()
                .unwrap()
                .apply(self.shell.as_shape(), ShapeEnum::Shape);
            let mut iter = TIter::new(&s, true, true);
            while iter.more() {
                if let Ok(face) = Face::try_from(iter.value().clone()) {
                    self.fix_face.init(&face);
                    if self.fix_face.perform() {
                        status = true;
                        self.status |= encode_status(Status::Done1);
                    }
                }
                iter.next();
            }
            if let Some(ctx) = self.fix_face.context().cloned() {
                self.root.set_context(Some(ctx));
            }
        }

        let newsh = self
            .root
            .context_mut()
            .unwrap()
            .apply(self.shell.as_shape(), ShapeEnum::Shape);
        if ShapeFixRoot::need_fix(self.fix_orientation_mode, true) {
            if let Ok(sh) = Shell::try_from(newsh.clone()) {
                self.fix_face_orientation(&sh, true, self.non_manifold);
            }
        }

        let anewsh = self
            .root
            .context_mut()
            .unwrap()
            .apply(&newsh, ShapeEnum::Shape);
        let mut sas = ShapeAnalysisShell::new();
        let mut exp_s = Explorer::find(&anewsh, ShapeEnum::Shell);
        while exp_s.more() {
            if let Ok(cur_sh) = Shell::try_from(exp_s.current().clone()) {
                if cur_sh.as_shape().closed() {
                    sas.load_shells(cur_sh.as_shape());
                    sas.check_oriented_shells(cur_sh.as_shape(), true, false);
                    if sas.has_free_edges() {
                        cur_sh.as_shape().set_closed(false);
                    }
                    sas.clear();
                }
            }
            exp_s.next();
        }

        if status {
            self.status |= encode_status(Status::Done1);
        }
        if self.status(Status::Done2) {
            status = true;
        }
        status
    }

    /// `ShapeFix_Shell::FixFaceOrientation`.
    pub fn fix_face_orientation(
        &mut self,
        shell: &Shell,
        is_account_multi_conex: bool,
        non_manifold: bool,
    ) -> bool {
        self.nb_shells = 0;
        let b = Builder;
        self.err_faces = b.make_compound();

        let mut faces: Vec<Face> = Vec::new();
        let mut exp_f = Explorer::find(shell.as_shape(), ShapeEnum::Face);
        while exp_f.more() {
            if let Ok(f) = Face::try_from(exp_f.current().clone()) {
                faces.push(f);
            }
            exp_f.next();
        }
        if faces.is_empty() {
            return false;
        }

        // Build edge -> list of (face_index, orientation_in_face) adjacency.
        let mut edge_adj: HashMap<(usize, usize), Vec<(usize, Orientation)>> = HashMap::new();
        for (fi, face) in faces.iter().enumerate() {
            let mut exp_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                    let ek = shape_key(e.as_shape());
                    edge_adj
                        .entry(ek)
                        .or_default()
                        .push((fi, e.as_shape().orientation()));
                }
                exp_e.next();
            }
        }

        let mut multi_edges: HashSet<(usize, usize)> = HashSet::new();
        if is_account_multi_conex && !non_manifold {
            for (ek, adj) in &edge_adj {
                if adj.len() > 2 {
                    multi_edges.insert(*ek);
                }
            }
        }

        // Connected components & BFS orientation propagation.
        let mut visited: Vec<bool> = vec![false; faces.len()];
        let mut flipped: Vec<bool> = vec![false; faces.len()];
        let mut oriented_shells: Vec<Shell> = Vec::new();
        let mut any_modified = false;
        let mut has_error = false;

        // Build face -> edges list for traversal.
        let face_edges: Vec<Vec<((usize, usize), Orientation)>> = faces
            .iter()
            .map(|f| {
                let mut v = Vec::new();
                let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                while exp_e.more() {
                    if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                        v.push((shape_key(e.as_shape()), e.as_shape().orientation()));
                    }
                    exp_e.next();
                }
                v
            })
            .collect();

        for start in 0..faces.len() {
            if visited[start] {
                continue;
            }
            let comp_shell = b.make_shell();
            let mut queue = VecDeque::new();
            visited[start] = true;
            queue.push_back(start);
            let mut comp_faces = Vec::new();

            while let Some(fi) = queue.pop_front() {
                comp_faces.push(fi);
                let cur_ori_flip = flipped[fi];
                for &(ek, e_ori_i) in &face_edges[fi] {
                    if multi_edges.contains(&ek) {
                        continue;
                    }
                    if !matches!(e_ori_i, Orientation::Forward | Orientation::Reversed) {
                        continue;
                    }
                    let eff_i = if cur_ori_flip {
                        e_ori_i.reverse()
                    } else {
                        e_ori_i
                    };
                    if let Some(adj) = edge_adj.get(&ek) {
                        for &(fj, e_ori_j) in adj {
                            if fj == fi
                                || !matches!(e_ori_j, Orientation::Forward | Orientation::Reversed)
                            {
                                continue;
                            }
                            let need_flip_j = eff_i == e_ori_j;
                            if !visited[fj] {
                                visited[fj] = true;
                                flipped[fj] = need_flip_j;
                                if need_flip_j {
                                    any_modified = true;
                                }
                                queue.push_back(fj);
                            } else if flipped[fj] != need_flip_j {
                                has_error = true;
                            }
                        }
                    }
                }
            }

            for fi in comp_faces {
                let mut f = faces[fi].clone();
                if flipped[fi] {
                    let rev = f.as_shape().orientation().reverse();
                    f.set_orientation(rev);
                    if let Some(ctx) = self.root.context_mut() {
                        ctx.replace(faces[fi].as_shape(), f.as_shape());
                    }
                }
                let _ = b.add(comp_shell.as_shape(), f.as_shape());
            }
            comp_shell.set_closed(occt_topo::brep::tool::is_closed(comp_shell.as_shape()));
            oriented_shells.push(comp_shell);
        }

        self.nb_shells = oriented_shells.len() as i32;
        if oriented_shells.len() == 1 {
            self.shell = oriented_shells.pop().unwrap();
            if any_modified {
                if let Some(ctx) = self.root.context_mut() {
                    ctx.replace(shell.as_shape(), self.shell.as_shape());
                }
            }
        } else {
            let comp = b.make_compound();
            for s in &oriented_shells {
                let _ = b.add(comp.as_shape(), s.as_shape());
            }
            self.shell = oriented_shells[0].clone();
            if let Some(ctx) = self.root.context_mut() {
                ctx.replace(shell.as_shape(), comp.as_shape());
            }
            any_modified = true;
        }

        if any_modified {
            self.status |= encode_status(Status::Done2);
        }
        if has_error {
            self.status |= encode_status(Status::Fail1);
        }
        any_modified
    }
}
