// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Pure-Rust CAD file I/O (STEP AP214/AP242 and STL) for occt-rs.

//! ISO 10303-21 STEP AP214/AP242 lexer, parser, unit converter, and B-Rep reader (`read_step`).

use std::collections::{HashMap, HashSet, VecDeque};
use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid};
use occt_bspl::bsplclib;
use occt_extrema::ext_pc::ExtPC;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, ConicalSurface, Curve, CylindricalSurface, Ellipse, OffsetSurface,
    GeomAdaptorCurve, GeomCurve, GeomSurface, HCurve, HSurface, Hyperbola, Line, Parabola, Plane,
    SphericalSurface,
    Surface, SurfaceOfLinearExtrusion, SurfaceOfRevolution, ToroidalSurface, TrimmedCurve,
};
use occt_gp::{elclib, elslib, precision, Ax1, Ax2, Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d, Trsf, Vec3};
use occt_gprop::volume_properties;
use occt_shapeanalysis::shape_analysis::{tot_cross_2d, ShapeAnalysisSurface};
use occt_shapeanalysis::shape_extend::WireData;
use occt_shapefix::ShapeFixEdge;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::{
    Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Shell, Vertex, Wire,
};

use crate::error::{IoError, Result};

/// Result of importing a STEP AP214/AP242 file.
#[derive(Clone, Debug)]
pub struct StepImport {
    /// Combined imported shape (a single `Solid`/`Shell` or a `Compound` for multi-body/assembly files).
    pub shape: Shape,
    /// All imported `Solid` shapes (with assembly placements applied).
    pub solids: Vec<Shape>,
    /// Length unit scale factor converted to millimeters (`1.0` for mm, `25.4` for inch, `1000.0` for m).
    pub unit_scale_mm: f64,
    /// Number of `#id = ...;` entity instances parsed from the `DATA;` section.
    pub entity_count: usize,
    /// Non-fatal diagnostics encountered during import.
    pub warnings: Vec<String>,
}

// ============================================================================
// Part-21 Lexer & AST
// ============================================================================

#[derive(Clone, Debug)]
enum StepVal {
    Ref(u64),
    Int(i64),
    Real(f64),
    Str(String),
    Enum(String),
    List(Vec<StepVal>),
    Typed(String, Box<StepVal>),
    Null,
    Derived,
}

impl StepVal {
    fn as_ref(&self) -> Option<u64> {
        match self {
            StepVal::Ref(id) => Some(*id),
            StepVal::Typed(_, inner) => StepVal::as_ref(inner),
            _ => None,
        }
    }

    fn as_real(&self) -> Option<f64> {
        match self {
            StepVal::Real(r) => Some(*r),
            StepVal::Int(i) => Some(*i as f64),
            StepVal::Typed(_, inner) => inner.as_real(),
            _ => None,
        }
    }

    fn as_int(&self) -> Option<i64> {
        match self {
            StepVal::Int(i) => Some(*i),
            StepVal::Typed(_, inner) => inner.as_int(),
            _ => None,
        }
    }

    fn as_bool(&self) -> Option<bool> {
        match self {
            StepVal::Enum(s) if s == "T" => Some(true),
            StepVal::Enum(s) if s == "F" => Some(false),
            StepVal::Typed(_, inner) => inner.as_bool(),
            _ => None,
        }
    }

    fn as_str(&self) -> Option<&str> {
        match self {
            StepVal::Str(s) => Some(s.as_str()),
            StepVal::Typed(_, inner) => inner.as_str(),
            _ => None,
        }
    }

    fn as_enum(&self) -> Option<&str> {
        match self {
            StepVal::Enum(s) => Some(s.as_str()),
            StepVal::Typed(_, inner) => inner.as_enum(),
            _ => None,
        }
    }

    fn as_list(&self) -> Option<&[StepVal]> {
        match self {
            StepVal::List(v) => Some(v.as_slice()),
            _ => None,
        }
    }

    fn is_null(&self) -> bool {
        matches!(self, StepVal::Null)
    }
}

#[derive(Clone, Debug)]
enum StepEntity {
    Simple {
        name: String,
        args: Vec<StepVal>,
    },
    Complex(Vec<(String, Vec<StepVal>)>),
}

impl StepEntity {
    fn simple_args(&self, expected: &str) -> Option<&[StepVal]> {
        match self {
            StepEntity::Simple { name, args } if name == expected => Some(args.as_slice()),
            _ => None,
        }
    }

    fn component(&self, target: &str) -> Option<&[StepVal]> {
        match self {
            StepEntity::Simple { name, args } if name == target => Some(args.as_slice()),
            StepEntity::Complex(parts) => parts
                .iter()
                .find(|(n, _)| n == target)
                .map(|(_, a)| a.as_slice()),
            _ => None,
        }
    }

    fn has_component(&self, target: &str) -> bool {
        self.component(target).is_some()
    }

    fn primary_name(&self) -> &str {
        match self {
            StepEntity::Simple { name, .. } => name.as_str(),
            StepEntity::Complex(parts) => parts
                .first()
                .map(|(n, _)| n.as_str())
                .unwrap_or("COMPLEX"),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Hash(u64),
    Ident(String),
    Str(String),
    Enum(String),
    Int(i64),
    Real(f64),
    LParen,
    RParen,
    Comma,
    Semi,
    Eq,
    Dollar,
    Star,
}

fn tokenize_data(src: &str) -> Result<Vec<Tok>> {
    let bytes = src.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    let mut tokens = Vec::with_capacity(n / 4);

    while i < n {
        let b = bytes[i];
        // Whitespace
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        // Block comment /* ... */
        if b == b'/' && i + 1 < n && bytes[i + 1] == b'*' {
            i += 2;
            while i + 1 < n && !(bytes[i] == b'*' && bytes[i + 1] == b'/') {
                i += 1;
            }
            if i + 1 < n {
                i += 2;
            } else {
                i = n;
            }
            continue;
        }
        match b {
            b'(' => {
                tokens.push(Tok::LParen);
                i += 1;
            }
            b')' => {
                tokens.push(Tok::RParen);
                i += 1;
            }
            b',' => {
                tokens.push(Tok::Comma);
                i += 1;
            }
            b';' => {
                tokens.push(Tok::Semi);
                i += 1;
            }
            b'=' => {
                tokens.push(Tok::Eq);
                i += 1;
            }
            b'$' => {
                tokens.push(Tok::Dollar);
                i += 1;
            }
            b'*' => {
                tokens.push(Tok::Star);
                i += 1;
            }
            b'#' => {
                i += 1;
                let start = i;
                while i < n && bytes[i].is_ascii_digit() {
                    i += 1;
                }
                if start == i {
                    return Err(IoError::ParseError(format!(
                        "expected entity id after '#' at byte {start}"
                    )));
                }
                let id = src[start..i].parse::<u64>().map_err(|_| {
                    IoError::ParseError(format!("invalid entity id '{}'", &src[start..i]))
                })?;
                tokens.push(Tok::Hash(id));
            }
            b'\'' => {
                i += 1;
                let mut s = String::new();
                loop {
                    if i >= n {
                        return Err(IoError::ParseError("unterminated STEP string literal".into()));
                    }
                    if bytes[i] == b'\'' {
                        if i + 1 < n && bytes[i + 1] == b'\'' {
                            s.push('\'');
                            i += 2;
                        } else {
                            i += 1;
                            break;
                        }
                    } else {
                        let ch = src[i..].chars().next().unwrap();
                        s.push(ch);
                        i += ch.len_utf8();
                    }
                }
                tokens.push(Tok::Str(s));
            }
            b'.' => {
                // Could be an enum (.T., .MILLI.) or a real starting with '.' (.5)
                if i + 1 < n && (bytes[i + 1].is_ascii_alphabetic() || bytes[i + 1] == b'_') {
                    i += 1;
                    let start = i;
                    while i < n && bytes[i] != b'.' {
                        i += 1;
                    }
                    if i >= n {
                        return Err(IoError::ParseError("unterminated STEP enum literal".into()));
                    }
                    let e = src[start..i].to_ascii_uppercase();
                    i += 1;
                    tokens.push(Tok::Enum(e));
                } else {
                    let (tok, next_i) = lex_number(src, i)?;
                    tokens.push(tok);
                    i = next_i;
                }
            }
            b'+' | b'-' | b'0'..=b'9' => {
                let (tok, next_i) = lex_number(src, i)?;
                tokens.push(tok);
                i = next_i;
            }
            b'A'..=b'Z' | b'a'..=b'z' | b'_' => {
                let start = i;
                while i < n
                    && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_' || bytes[i] == b'-')
                {
                    i += 1;
                }
                tokens.push(Tok::Ident(src[start..i].to_ascii_uppercase()));
            }
            _ => {
                return Err(IoError::ParseError(format!(
                    "unexpected character '{}' at byte {i}",
                    b as char
                )));
            }
        }
    }
    Ok(tokens)
}

fn lex_number(src: &str, start: usize) -> Result<(Tok, usize)> {
    let bytes = src.as_bytes();
    let n = bytes.len();
    let mut i = start;
    let mut is_real = false;

    if i < n && (bytes[i] == b'+' || bytes[i] == b'-') {
        i += 1;
    }
    while i < n && bytes[i].is_ascii_digit() {
        i += 1;
    }
    if i < n && bytes[i] == b'.' {
        is_real = true;
        i += 1;
        while i < n && bytes[i].is_ascii_digit() {
            i += 1;
        }
    }
    if i < n && (bytes[i] == b'E' || bytes[i] == b'e') {
        is_real = true;
        i += 1;
        if i < n && (bytes[i] == b'+' || bytes[i] == b'-') {
            i += 1;
        }
        while i < n && bytes[i].is_ascii_digit() {
            i += 1;
        }
    }
    let slice = &src[start..i];
    if is_real {
        let val = slice.parse::<f64>().map_err(|_| {
            IoError::ParseError(format!("invalid STEP real literal '{slice}'"))
        })?;
        Ok((Tok::Real(val), i))
    } else {
        let val = slice.parse::<i64>().map_err(|_| {
            IoError::ParseError(format!("invalid STEP integer literal '{slice}'"))
        })?;
        Ok((Tok::Int(val), i))
    }
}

struct Parser<'a> {
    toks: &'a [Tok],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn peek(&self) -> Option<&'a Tok> {
        self.toks.get(self.pos)
    }

    fn next(&mut self) -> Option<&'a Tok> {
        let t = self.toks.get(self.pos)?;
        self.pos += 1;
        Some(t)
    }

    fn expect(&mut self, expected: &Tok) -> Result<()> {
        match self.next() {
            Some(t) if t == expected => Ok(()),
            other => Err(IoError::ParseError(format!(
                "expected {expected:?}, got {other:?}"
            ))),
        }
    }

    fn parse_data_section(&mut self) -> Result<HashMap<u64, StepEntity>> {
        // Advance past HEADER; ... ENDSEC; to DATA; (if present).
        let mut found_data = false;
        while let Some(t) = self.peek() {
            if matches!(t, Tok::Ident(s) if s == "DATA") {
                self.next();
                // Optional parameters on DATA(...) in Part-21 ed.3
                if matches!(self.peek(), Some(Tok::LParen)) {
                    let _ = self.parse_val_list()?;
                }
                if matches!(self.peek(), Some(Tok::Semi)) {
                    self.next();
                }
                found_data = true;
                break;
            }
            if matches!(t, Tok::Hash(_)) {
                // Allow headerless DATA snippets
                found_data = true;
                break;
            }
            self.next();
        }
        if !found_data {
            return Err(IoError::InvalidFormat(
                "STEP file does not contain a DATA section".into(),
            ));
        }

        let mut entities = HashMap::new();
        while let Some(t) = self.peek() {
            match t {
                Tok::Ident(s) if s == "ENDSEC" || s == "END-ISO-10303-21" => break,
                Tok::Hash(id) => {
                    let id = *id;
                    self.next();
                    self.expect(&Tok::Eq)?;
                    let ent = self.parse_entity()?;
                    self.expect(&Tok::Semi)?;
                    entities.insert(id, ent);
                }
                Tok::Semi => {
                    self.next();
                }
                other => {
                    return Err(IoError::ParseError(format!(
                        "unexpected token {other:?} in STEP DATA section"
                    )));
                }
            }
        }
        Ok(entities)
    }

    fn parse_entity(&mut self) -> Result<StepEntity> {
        match self.peek() {
            Some(Tok::Ident(name)) => {
                let name = name.clone();
                self.next();
                let args = self.parse_val_list()?;
                Ok(StepEntity::Simple { name, args })
            }
            Some(Tok::LParen) => {
                self.next();
                let mut parts = Vec::new();
                while let Some(t) = self.peek() {
                    if matches!(t, Tok::RParen) {
                        self.next();
                        break;
                    }
                    let name = match self.next() {
                        Some(Tok::Ident(s)) => s.clone(),
                        other => {
                            return Err(IoError::ParseError(format!(
                                "expected entity name in complex entity, got {other:?}"
                            )));
                        }
                    };
                    let args = self.parse_val_list()?;
                    parts.push((name, args));
                }
                Ok(StepEntity::Complex(parts))
            }
            other => Err(IoError::ParseError(format!(
                "expected entity definition, got {other:?}"
            ))),
        }
    }

    fn parse_val_list(&mut self) -> Result<Vec<StepVal>> {
        self.expect(&Tok::LParen)?;
        let mut vals = Vec::new();
        if matches!(self.peek(), Some(Tok::RParen)) {
            self.next();
            return Ok(vals);
        }
        loop {
            vals.push(self.parse_val()?);
            match self.peek() {
                Some(Tok::Comma) => {
                    self.next();
                }
                Some(Tok::RParen) => {
                    self.next();
                    break;
                }
                other => {
                    return Err(IoError::ParseError(format!(
                        "expected ',' or ')' in argument list, got {other:?}"
                    )));
                }
            }
        }
        Ok(vals)
    }

    fn parse_val(&mut self) -> Result<StepVal> {
        match self.next() {
            Some(Tok::Hash(id)) => Ok(StepVal::Ref(*id)),
            Some(Tok::Int(i)) => Ok(StepVal::Int(*i)),
            Some(Tok::Real(r)) => Ok(StepVal::Real(*r)),
            Some(Tok::Str(s)) => Ok(StepVal::Str(s.clone())),
            Some(Tok::Enum(e)) => Ok(StepVal::Enum(e.clone())),
            Some(Tok::Dollar) => Ok(StepVal::Null),
            Some(Tok::Star) => Ok(StepVal::Derived),
            Some(Tok::LParen) => {
                self.pos -= 1;
                Ok(StepVal::List(self.parse_val_list()?))
            }
            Some(Tok::Ident(name)) => {
                let name = name.clone();
                if matches!(self.peek(), Some(Tok::LParen)) {
                    let mut list = self.parse_val_list()?;
                    let inner = if list.len() == 1 {
                        list.pop().unwrap()
                    } else {
                        StepVal::List(list)
                    };
                    Ok(StepVal::Typed(name, Box::new(inner)))
                } else {
                    Ok(StepVal::Enum(name))
                }
            }
            other => Err(IoError::ParseError(format!(
                "unexpected token {other:?} while parsing STEP value"
            ))),
        }
    }
}

// ============================================================================
// Unit Detection
// ============================================================================

fn si_prefix_to_mm(prefix: Option<&str>) -> f64 {
    match prefix {
        None => 1000.0, // metre -> mm
        Some("MILLI") => 1.0,
        Some("CENTI") => 10.0,
        Some("DECI") => 100.0,
        Some("MICRO") => 1e-3,
        Some("NANO") => 1e-6,
        Some("KILO") => 1e6,
        _ => 1000.0,
    }
}

/// The largest length uncertainty the file assigns (UNCERTAINTY_MEASURE_WITH_UNIT, in mm), or 0.
fn file_uncertainty_mm(entities: &HashMap<u64, StepEntity>) -> f64 {
    let mut u = 0.0f64;
    for ent in entities.values() {
        let Some(args) = ent.component("UNCERTAINTY_MEASURE_WITH_UNIT") else {
            continue;
        };
        let (Some(val), Some(unit)) = (
            args.first().and_then(StepVal::as_real),
            args.get(1).and_then(StepVal::as_ref),
        ) else {
            continue;
        };
        if let Some(mm) = eval_length_unit_mm(entities, unit, 0) {
            if (val * mm).is_finite() {
                u = u.max(val * mm);
            }
        }
    }
    u
}

fn eval_length_unit_mm(entities: &HashMap<u64, StepEntity>, id: u64, depth: usize) -> Option<f64> {
    if depth > 8 {
        return None;
    }
    let ent = entities.get(&id)?;
    // Prefer CONVERSION_BASED_UNIT (e.g. INCH) over SI_UNIT
    if let Some(args) = ent.component("CONVERSION_BASED_UNIT") {
        let name = args.first().and_then(StepVal::as_str).unwrap_or("").to_ascii_uppercase();
        if let Some(mwu_id) = args.get(1).and_then(StepVal::as_ref) {
            if let Some(mwu) = entities.get(&mwu_id) {
                let mwu_args = mwu
                    .component("LENGTH_MEASURE_WITH_UNIT")
                    .or_else(|| mwu.component("MEASURE_WITH_UNIT"));
                if let Some(ma) = mwu_args {
                    if let (Some(val), Some(base_id)) = (
                        ma.first().and_then(StepVal::as_real),
                        ma.get(1).and_then(StepVal::as_ref),
                    ) {
                        if let Some(base_mm) = eval_length_unit_mm(entities, base_id, depth + 1) {
                            return Some(val * base_mm);
                        }
                    }
                }
            }
        }
        if name.contains("INCH") {
            return Some(25.4);
        }
        if name.contains("FOOT") || name.contains("FEET") {
            return Some(304.8);
        }
        if name.contains("MIL") && !name.contains("MILLI") {
            return Some(0.0254);
        }
    }
    if let Some(args) = ent.component("SI_UNIT") {
        // SI_UNIT(prefix, name) — complex entity omits nothing, simple entity has (prefix, name)
        let (prefix_val, name_val) = if args.len() >= 2 {
            (&args[0], &args[1])
        } else {
            return None;
        };
        if name_val.as_enum() == Some("METRE") {
            let prefix = if prefix_val.is_null() {
                None
            } else {
                prefix_val.as_enum()
            };
            return Some(si_prefix_to_mm(prefix));
        }
    }
    None
}

fn eval_angle_unit_rad(entities: &HashMap<u64, StepEntity>, id: u64) -> Option<f64> {
    let ent = entities.get(&id)?;
    if !ent.has_component("PLANE_ANGLE_UNIT") {
        return None;
    }
    if let Some(args) = ent.component("CONVERSION_BASED_UNIT") {
        let name = args.first().and_then(StepVal::as_str).unwrap_or("").to_ascii_uppercase();
        if let Some(mwu_id) = args.get(1).and_then(StepVal::as_ref) {
            if let Some(mwu) = entities.get(&mwu_id) {
                let ma = mwu
                    .component("PLANE_ANGLE_MEASURE_WITH_UNIT")
                    .or_else(|| mwu.component("MEASURE_WITH_UNIT"));
                if let Some(ma) = ma {
                    if let Some(val) = ma.first().and_then(StepVal::as_real) {
                        return Some(val);
                    }
                }
            }
        }
        if name.contains("DEGREE") {
            return Some(PI / 180.0);
        }
    }
    if let Some(args) = ent.component("SI_UNIT") {
        if args.get(1).and_then(StepVal::as_enum) == Some("RADIAN") {
            return Some(1.0);
        }
    }
    None
}

fn detect_units(entities: &HashMap<u64, StepEntity>) -> (f64, f64) {
    let mut len_mm: Option<f64> = None;
    let mut ang_rad: Option<f64> = None;

    // 1. Inspect GLOBAL_UNIT_ASSIGNED_CONTEXT first (canonical AP214/AP242 location).
    let mut ids: Vec<u64> = entities.keys().copied().collect();
    ids.sort_unstable();
    for &id in &ids {
        let ent = &entities[&id];
        if let Some(args) = ent.component("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
            if let Some(unit_list) = args.first().and_then(StepVal::as_list) {
                for uval in unit_list {
                    if let Some(uid) = uval.as_ref() {
                        if let Some(uent) = entities.get(&uid) {
                            if uent.has_component("LENGTH_UNIT") || uent.has_component("CONVERSION_BASED_UNIT") {
                                if let Some(s) = eval_length_unit_mm(entities, uid, 0) {
                                    // Prefer conversion-based unit if present in context
                                    if uent.has_component("CONVERSION_BASED_UNIT") || len_mm.is_none() {
                                        len_mm = Some(s);
                                    }
                                }
                            }
                            if ang_rad.is_none() {
                                if let Some(a) = eval_angle_unit_rad(entities, uid) {
                                    ang_rad = Some(a);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Fallback: scan all entities if no GLOBAL_UNIT_ASSIGNED_CONTEXT specified length unit.
    if len_mm.is_none() {
        for &id in &ids {
            let ent = &entities[&id];
            if ent.has_component("CONVERSION_BASED_UNIT")
                && (ent.has_component("LENGTH_UNIT")
                    || ent
                        .component("CONVERSION_BASED_UNIT")
                        .and_then(|a| a.first())
                        .and_then(StepVal::as_str)
                        .is_some_and(|n| {
                            let u = n.to_ascii_uppercase();
                            u.contains("INCH") || u.contains("FOOT") || u.contains("FEET")
                        }))
            {
                if let Some(s) = eval_length_unit_mm(entities, id, 0) {
                    len_mm = Some(s);
                    break;
                }
            }
        }
    }
    if len_mm.is_none() {
        for &id in &ids {
            if let Some(s) = eval_length_unit_mm(entities, id, 0) {
                len_mm = Some(s);
                break;
            }
        }
    }

    (len_mm.unwrap_or(1.0), ang_rad.unwrap_or(1.0))
}

// ============================================================================
// STEP Geometry & Topology Converter
// ============================================================================

struct StepContext<'a> {
    entities: &'a HashMap<u64, StepEntity>,
    scale: f64,
    angle_scale: f64,
    file_uncertainty: f64,
    vertex_cache: HashMap<u64, Vertex>,
    edge_cache: HashMap<u64, Edge>,
    coords_cache: HashMap<u64, Vec<Pnt>>,
    zero_len_edges: HashSet<u64>,
    vertex_alias: HashMap<u64, u64>,
    warnings: Vec<String>,
}

impl<'a> StepContext<'a> {
    fn new(
        entities: &'a HashMap<u64, StepEntity>,
        scale: f64,
        angle_scale: f64,
        file_uncertainty: f64,
    ) -> Self {
        let mut ctx = Self {
            entities,
            scale,
            angle_scale,
            file_uncertainty,
            vertex_cache: HashMap::new(),
            edge_cache: HashMap::new(),
            coords_cache: HashMap::new(),
            zero_len_edges: HashSet::new(),
            vertex_alias: HashMap::new(),
            warnings: Vec::new(),
        };
        ctx.precompute_zero_length_edges();
        ctx
    }

    fn resolve_vertex_id(&self, mut id: u64) -> u64 {
        let mut hops = 0;
        while let Some(&next) = self.vertex_alias.get(&id) {
            if next == id || hops > 64 {
                break;
            }
            id = next;
            hops += 1;
        }
        id
    }

    /// Detect zero-length `EDGE_CURVE`s (e.g., LINE with zero magnitude or coincident distinct
    /// vertices on a LINE) and alias their end vertices together so skipping the degenerate edge
    /// keeps the loop topologically connected.
    fn precompute_zero_length_edges(&mut self) {
        let mut ids: Vec<u64> = self.entities.keys().copied().collect();
        ids.sort_unstable();
        let mut pairs: Vec<(u64, u64)> = Vec::new();
        for &id in &ids {
            let ent = &self.entities[&id];
            let Some(args) = ent.component("EDGE_CURVE") else {
                continue;
            };
            let (Some(v1_id), Some(v2_id), Some(curve_id)) = (
                args.get(1).and_then(StepVal::as_ref),
                args.get(2).and_then(StepVal::as_ref),
                args.get(3).and_then(StepVal::as_ref),
            ) else {
                continue;
            };
            let Some(cent) = self.entities.get(&curve_id) else {
                continue;
            };
            if !cent.has_component("LINE") {
                continue;
            }
            let p1 = self
                .entities
                .get(&v1_id)
                .and_then(|e| e.component("VERTEX_POINT"))
                .and_then(|a| a.get(1))
                .and_then(StepVal::as_ref)
                .and_then(|pid| self.point(pid).ok());
            let p2 = self
                .entities
                .get(&v2_id)
                .and_then(|e| e.component("VERTEX_POINT"))
                .and_then(|a| a.get(1))
                .and_then(StepVal::as_ref)
                .and_then(|pid| self.point(pid).ok());
            if let (Some(a), Some(b)) = (p1, p2) {
                if a.distance(&b) <= precision::confusion() {
                    self.zero_len_edges.insert(id);
                    if v1_id != v2_id {
                        pairs.push((v1_id, v2_id));
                    }
                }
            }
        }
        for (a, b) in pairs {
            let ra = self.resolve_vertex_id(a);
            let rb = self.resolve_vertex_id(b);
            if ra != rb {
                let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
                self.vertex_alias.insert(hi, lo);
            }
        }
    }

    fn get(&self, id: u64) -> Result<&'a StepEntity> {
        self.entities.get(&id).ok_or(IoError::MissingEntity(id))
    }

    fn warn(&mut self, msg: impl Into<String>) {
        self.warnings.push(msg.into());
    }

    // ---- Basic geometric entities ----

    fn point(&self, id: u64) -> Result<Pnt> {
        let ent = self.get(id)?;
        let args = ent.component("CARTESIAN_POINT").ok_or_else(|| {
            IoError::UnsupportedEntity(format!("#{id} expected CARTESIAN_POINT, got {}", ent.primary_name()))
        })?;
        let coords = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError(format!("#{id} CARTESIAN_POINT missing coordinate list"))
        })?;
        let x = coords.first().and_then(StepVal::as_real).unwrap_or(0.0) * self.scale;
        let y = coords.get(1).and_then(StepVal::as_real).unwrap_or(0.0) * self.scale;
        let z = coords.get(2).and_then(StepVal::as_real).unwrap_or(0.0) * self.scale;
        Ok(Pnt::new(x, y, z))
    }

    fn direction(&self, id: u64) -> Result<Dir> {
        let ent = self.get(id)?;
        let args = ent.component("DIRECTION").ok_or_else(|| {
            IoError::UnsupportedEntity(format!("#{id} expected DIRECTION, got {}", ent.primary_name()))
        })?;
        let coords = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError(format!("#{id} DIRECTION missing direction ratios"))
        })?;
        let dx = coords.first().and_then(StepVal::as_real).unwrap_or(0.0);
        let dy = coords.get(1).and_then(StepVal::as_real).unwrap_or(0.0);
        let dz = coords.get(2).and_then(StepVal::as_real).unwrap_or(0.0);
        Ok(Dir::new(dx, dy, dz)?)
    }

    fn vector(&self, id: u64) -> Result<(Dir, f64)> {
        let ent = self.get(id)?;
        let args = ent.component("VECTOR").ok_or_else(|| {
            IoError::UnsupportedEntity(format!("#{id} expected VECTOR, got {}", ent.primary_name()))
        })?;
        let dir_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} VECTOR missing direction ref"))
        })?;
        let mag = args.get(2).and_then(StepVal::as_real).unwrap_or(1.0) * self.scale;
        let dir = self.direction(dir_id)?;
        if mag < 0.0 {
            Ok((dir.reversed(), -mag))
        } else {
            Ok((dir, mag))
        }
    }

    fn axis1(&self, id: u64) -> Result<Ax1> {
        let ent = self.get(id)?;
        if let Some(args) = ent.component("AXIS1_PLACEMENT") {
            let loc_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} AXIS1_PLACEMENT missing location"))
            })?;
            let loc = self.point(loc_id)?;
            let dir = match args.get(2).and_then(StepVal::as_ref) {
                Some(did) => self.direction(did)?,
                None => Dir::new(0.0, 0.0, 1.0)?,
            };
            return Ok(Ax1::new(loc, dir));
        }
        if ent.has_component("AXIS2_PLACEMENT_3D") {
            let ax2 = self.axis2(id)?;
            return Ok(*ax2.axis());
        }
        Err(IoError::UnsupportedEntity(format!(
            "#{id} expected AXIS1_PLACEMENT, got {}",
            ent.primary_name()
        )))
    }

    fn axis2(&self, id: u64) -> Result<Ax2> {
        let ent = self.get(id)?;
        let args = ent.component("AXIS2_PLACEMENT_3D").ok_or_else(|| {
            IoError::UnsupportedEntity(format!(
                "#{id} expected AXIS2_PLACEMENT_3D, got {}",
                ent.primary_name()
            ))
        })?;
        let loc_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} AXIS2_PLACEMENT_3D missing location"))
        })?;
        let loc = self.point(loc_id)?;
        let z_dir = match args.get(2).and_then(StepVal::as_ref) {
            Some(zid) => self.direction(zid)?,
            None => Dir::new(0.0, 0.0, 1.0)?,
        };
        let ax2 = match args.get(3).and_then(StepVal::as_ref) {
            Some(xid) => {
                let x_dir = self.direction(xid)?;
                Ax2::new(loc, z_dir, x_dir).unwrap_or_else(|_| Ax2::from_pnt_dir(loc, z_dir))
            }
            None => Ax2::from_pnt_dir(loc, z_dir),
        };
        Ok(ax2)
    }

    // ---- Curves ----

    /// Build a 3D `Curve` and return `(curve, param_scale)` where `param_scale` is non-1 only
    /// for STEP `LINE` entities whose `VECTOR` had a magnitude != 1.
    fn build_curve_with_scale(&self, id: u64) -> Result<(HCurve, f64)> {
        let ent = self.get(id)?;

        // Surface / seam / intersection curves carry a 3D curve as argument 1.
        if let Some(args) = ent
            .component("SURFACE_CURVE")
            .or_else(|| ent.component("SEAM_CURVE"))
            .or_else(|| ent.component("INTERSECTION_CURVE"))
        {
            let c3d_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} SURFACE_CURVE missing 3D curve ref"))
            })?;
            return self.build_curve_with_scale(c3d_id);
        }

        if let Some(args) = ent.simple_args("LINE") {
            let p_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} LINE missing point"))
            })?;
            let v_id = args.get(2).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} LINE missing vector"))
            })?;
            let p = self.point(p_id)?;
            let (dir, mag) = self.vector(v_id)?;
            return Ok((Arc::new(Curve::Line(Line::from_pnt_dir(p, dir))), mag));
        }

        if let Some(args) = ent.simple_args("CIRCLE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} CIRCLE missing axis"))
            })?;
            let r = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} CIRCLE missing radius"))
            })? * self.scale;
            let ax2 = self.axis2(ax_id)?;
            return Ok((Arc::new(Curve::Circle(Circle::new(ax2, r)?)), 1.0));
        }

        if let Some(args) = ent.simple_args("ELLIPSE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} ELLIPSE missing axis"))
            })?;
            let r1 = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} ELLIPSE missing semi_axis_1"))
            })? * self.scale;
            let r2 = args.get(3).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} ELLIPSE missing semi_axis_2"))
            })? * self.scale;
            let mut ax2 = self.axis2(ax_id)?;
            let (maj, min) = if r1 >= r2 {
                (r1, r2)
            } else {
                // Swap X and Y while preserving right-handedness (rotate +90 deg around Z).
                ax2 = Ax2::new(*ax2.location(), *ax2.direction(), *ax2.y_direction())?;
                (r2, r1)
            };
            return Ok((Arc::new(Curve::Ellipse(Ellipse::new(ax2, maj, min)?)), 1.0));
        }

        if let Some(args) = ent.simple_args("PARABOLA") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} PARABOLA missing axis"))
            })?;
            let focal = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} PARABOLA missing focal_dist"))
            })? * self.scale;
            let ax2 = self.axis2(ax_id)?;
            // ISO 10303-42 PARABOLA parameter t relates to OCCT parameter u by u = 2 * focal * t.
            let pscale = if focal > 0.0 { 2.0 * focal } else { 1.0 };
            return Ok((Arc::new(Curve::Parabola(Parabola::new(ax2, focal)?)), pscale));
        }

        if let Some(args) = ent.simple_args("HYPERBOLA") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} HYPERBOLA missing axis"))
            })?;
            let maj = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} HYPERBOLA missing semi_axis"))
            })? * self.scale;
            let min = args.get(3).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} HYPERBOLA missing semi_imag_axis"))
            })? * self.scale;
            let ax2 = self.axis2(ax_id)?;
            return Ok((Arc::new(Curve::Hyperbola(Hyperbola::new(ax2, maj, min)?)), 1.0));
        }

        if let Some(args) = ent.simple_args("POLYLINE") {
            let pts_list = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
                IoError::ParseError(format!("#{id} POLYLINE missing points"))
            })?;
            let mut pts = Vec::with_capacity(pts_list.len());
            for pv in pts_list {
                if let Some(pid) = pv.as_ref() {
                    pts.push(self.point(pid)?);
                }
            }
            if pts.len() < 2 {
                return Err(IoError::ParseError(format!("#{id} POLYLINE has fewer than 2 points")));
            }
            if pts.len() == 2 {
                let v = Vec3::from_points(&pts[0], &pts[1]);
                let dir = Dir::from_vec(v)?;
                return Ok((Arc::new(Curve::Line(Line::from_pnt_dir(pts[0], dir))), 1.0));
            }
            let n = pts.len();
            let knots: Vec<f64> = (0..n).map(|k| k as f64).collect();
            let mut mults = vec![1i32; n];
            mults[0] = 2;
            mults[n - 1] = 2;
            let bs = BSplineCurve::new(pts, knots, mults, 1, false)?;
            return Ok((Arc::new(Curve::BSpline(bs)), 1.0));
        }

        if let Some(args) = ent.simple_args("TRIMMED_CURVE") {
            let basis_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} TRIMMED_CURVE missing basis curve"))
            })?;
            let (basis, pscale) = self.build_curve_with_scale(basis_id)?;
            let u1 = self.extract_trim_param(args.get(2), &basis, pscale)?;
            let u2 = self.extract_trim_param(args.get(3), &basis, pscale)?;
            let sense = args.get(4).and_then(StepVal::as_bool).unwrap_or(true);
            let tc = TrimmedCurve::new(basis, u1, u2, sense, true)?;
            return Ok((Arc::new(Curve::Trimmed(tc)), 1.0));
        }

        // B-spline curves (simple B_SPLINE_CURVE_WITH_KNOTS / BEZIER_CURVE / UNIFORM_CURVE /
        // QUASI_UNIFORM_CURVE or complex with RATIONAL_B_SPLINE_CURVE).
        if ent.has_component("B_SPLINE_CURVE_WITH_KNOTS")
            || ent.has_component("B_SPLINE_CURVE")
            || ent.has_component("BEZIER_CURVE")
            || ent.has_component("UNIFORM_CURVE")
            || ent.has_component("QUASI_UNIFORM_CURVE")
        {
            let bs = self.build_bspline_curve(id, ent)?;
            return Ok((Arc::new(Curve::BSpline(bs)), 1.0));
        }

        Err(IoError::UnsupportedEntity(format!(
            "#{id} unsupported curve entity {}",
            ent.primary_name()
        )))
    }

    fn build_curve(&self, id: u64) -> Result<HCurve> {
        Ok(self.build_curve_with_scale(id)?.0)
    }

    fn extract_trim_param(&self, val: Option<&StepVal>, basis: &HCurve, pscale: f64) -> Result<f64> {
        let items = val.and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError("TRIMMED_CURVE missing trim selection list".into())
        })?;
        // Prefer CARTESIAN_POINT projection if available (immune to LINE vector-magnitude conventions),
        // fall back to PARAMETER_VALUE.
        let mut param_val: Option<f64> = None;
        for item in items {
            if let Some(pid) = item.as_ref() {
                if let Ok(p) = self.point(pid) {
                    if let Ok(u) = project_point_on_curve(&p, basis) {
                        return Ok(u);
                    }
                }
            }
            if let StepVal::Typed(tn, inner) = item {
                if tn == "PARAMETER_VALUE" {
                    if let Some(u) = inner.as_real() {
                        param_val = Some(u * pscale);
                    }
                }
            } else if let Some(u) = item.as_real() {
                param_val = Some(u * pscale);
            }
        }
        param_val.ok_or_else(|| IoError::ParseError("TRIMMED_CURVE could not resolve trim parameter".into()))
    }

    fn build_bspline_curve(&self, id: u64, ent: &StepEntity) -> Result<BSplineCurve> {
        let (deg, poles_val, mults_opt, knots_opt, weights_opt) = match ent {
            StepEntity::Simple { name, args } if name == "B_SPLINE_CURVE_WITH_KNOTS" => {
                // (name, degree, control_points_list, curve_form, closed_curve, self_intersect, knot_mults, knots, knot_spec)
                let deg = args.get(1).and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_CURVE_WITH_KNOTS missing degree"))
                })? as i32;
                let poles_val = args.get(2).and_then(StepVal::as_list).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_CURVE_WITH_KNOTS missing poles"))
                })?;
                let mults = args.get(6).and_then(StepVal::as_list);
                let knots = args.get(7).and_then(StepVal::as_list);
                (deg, poles_val, mults, knots, None)
            }
            StepEntity::Simple { name, args }
                if matches!(
                    name.as_str(),
                    "BEZIER_CURVE" | "UNIFORM_CURVE" | "QUASI_UNIFORM_CURVE"
                ) =>
            {
                let deg = args.get(1).and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} {name} missing degree"))
                })? as i32;
                let poles_val = args.get(2).and_then(StepVal::as_list).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} {name} missing poles"))
                })?;
                (deg, poles_val, None, None, None)
            }
            StepEntity::Complex(_) => {
                let bsc = ent.component("B_SPLINE_CURVE").ok_or_else(|| {
                    IoError::ParseError(format!("#{id} complex B-spline curve missing B_SPLINE_CURVE"))
                })?;
                // Complex component B_SPLINE_CURVE(degree, poles, form, closed, self_intersect)
                let deg = bsc.first().and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_CURVE missing degree"))
                })? as i32;
                let poles_val = bsc.get(1).and_then(StepVal::as_list).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_CURVE missing poles"))
                })?;
                let (mults, knots) = if let Some(wk) = ent.component("B_SPLINE_CURVE_WITH_KNOTS") {
                    (wk.first().and_then(StepVal::as_list), wk.get(1).and_then(StepVal::as_list))
                } else {
                    (None, None)
                };
                let weights = ent
                    .component("RATIONAL_B_SPLINE_CURVE")
                    .and_then(|r| r.first())
                    .and_then(StepVal::as_list);
                (deg, poles_val, mults, knots, weights)
            }
            _ => {
                return Err(IoError::UnsupportedEntity(format!(
                    "#{id} unsupported B-spline curve representation"
                )));
            }
        };

        let mut poles = Vec::with_capacity(poles_val.len());
        for pv in poles_val {
            let pid = pv.as_ref().ok_or_else(|| {
                IoError::ParseError(format!("#{id} B-spline pole must be a CARTESIAN_POINT ref"))
            })?;
            poles.push(self.point(pid)?);
        }

        let (knots, mults) = match (knots_opt, mults_opt) {
            (Some(kv), Some(mv)) => {
                let knots: Vec<f64> = kv.iter().filter_map(StepVal::as_real).collect();
                let mults: Vec<i32> = mv.iter().filter_map(StepVal::as_int).map(|m| m as i32).collect();
                (knots, mults)
            }
            _ => {
                // Bezier / uniform / quasi-uniform knot construction per ISO 10303-42
                make_subtype_knots(poles.len(), deg, ent)
            }
        };

        let np = poles.len() as i32;
        let periodic = np != bsplclib::nb_poles(deg, false, &mults)
            && np == bsplclib::nb_poles(deg, true, &mults);

        if let Some(wv) = weights_opt {
            let weights: Vec<f64> = wv.iter().filter_map(StepVal::as_real).collect();
            Ok(BSplineCurve::new_rational(
                poles, weights, knots, mults, deg, periodic, true,
            )?)
        } else {
            Ok(BSplineCurve::new(poles, knots, mults, deg, periodic)?)
        }
    }

    // ---- Surfaces ----

    fn build_surface(&self, id: u64) -> Result<HSurface> {
        let ent = self.get(id)?;

        if let Some(args) = ent.simple_args("PLANE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} PLANE missing placement"))
            })?;
            let ax2 = self.axis2(ax_id)?;
            return Ok(Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&ax2)))));
        }

        if let Some(args) = ent.simple_args("CYLINDRICAL_SURFACE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} CYLINDRICAL_SURFACE missing placement"))
            })?;
            let r = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} CYLINDRICAL_SURFACE missing radius"))
            })? * self.scale;
            let ax2 = self.axis2(ax_id)?;
            return Ok(Arc::new(Surface::Cylinder(CylindricalSurface::new(
                Ax3::from_ax2(&ax2),
                r,
            )?)));
        }

        if let Some(args) = ent.simple_args("CONICAL_SURFACE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} CONICAL_SURFACE missing placement"))
            })?;
            let r = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} CONICAL_SURFACE missing radius"))
            })? * self.scale;
            let ang = args.get(3).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} CONICAL_SURFACE missing semi_angle"))
            })? * self.angle_scale;
            let ax2 = self.axis2(ax_id)?;
            return Ok(Arc::new(Surface::Cone(ConicalSurface::new(
                Ax3::from_ax2(&ax2),
                ang,
                r,
            )?)));
        }

        if let Some(args) = ent.simple_args("SPHERICAL_SURFACE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} SPHERICAL_SURFACE missing placement"))
            })?;
            let r = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} SPHERICAL_SURFACE missing radius"))
            })? * self.scale;
            let ax2 = self.axis2(ax_id)?;
            return Ok(Arc::new(Surface::Sphere(SphericalSurface::new(
                Ax3::from_ax2(&ax2),
                r,
            )?)));
        }

        // a torus whose tube reaches its axis: the whole of it, as Geom_ToroidalSurface is (OCCT's
        // reader also leaves select_outer to the face's bounds)
        if let Some(args) = ent.simple_args("DEGENERATE_TOROIDAL_SURFACE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!(
                    "#{id} DEGENERATE_TOROIDAL_SURFACE missing placement"
                ))
            })?;
            let major_r = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!(
                    "#{id} DEGENERATE_TOROIDAL_SURFACE missing major_radius"
                ))
            })? * self.scale;
            let minor_r = args.get(3).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!(
                    "#{id} DEGENERATE_TOROIDAL_SURFACE missing minor_radius"
                ))
            })? * self.scale;
            let ax2 = self.axis2(ax_id)?;
            return Ok(Arc::new(Surface::Torus(ToroidalSurface::new(
                Ax3::from_ax2(&ax2),
                major_r,
                minor_r,
            )?)));
        }

        if let Some(args) = ent.simple_args("TOROIDAL_SURFACE") {
            let ax_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} TOROIDAL_SURFACE missing placement"))
            })?;
            let major_r = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} TOROIDAL_SURFACE missing major_radius"))
            })? * self.scale;
            let minor_r = args.get(3).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} TOROIDAL_SURFACE missing minor_radius"))
            })? * self.scale;
            let ax2 = self.axis2(ax_id)?;
            return Ok(Arc::new(Surface::Torus(ToroidalSurface::new(
                Ax3::from_ax2(&ax2),
                major_r,
                minor_r,
            )?)));
        }

        if let Some(args) = ent.simple_args("SURFACE_OF_LINEAR_EXTRUSION") {
            let cid = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} SURFACE_OF_LINEAR_EXTRUSION missing swept_curve"))
            })?;
            let vid = args.get(2).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} SURFACE_OF_LINEAR_EXTRUSION missing extrusion_axis"))
            })?;
            let curve = self.build_curve(cid)?;
            let (dir, _) = self.vector(vid)?;
            return Ok(Arc::new(Surface::LinearExtrusion(
                SurfaceOfLinearExtrusion::new(curve, dir),
            )));
        }

        if let Some(args) = ent.simple_args("SURFACE_OF_REVOLUTION") {
            let cid = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} SURFACE_OF_REVOLUTION missing swept_curve"))
            })?;
            let aid = args.get(2).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} SURFACE_OF_REVOLUTION missing axis_position"))
            })?;
            let curve = self.build_curve(cid)?;
            let ax1 = self.axis1(aid)?;
            return Ok(Arc::new(Surface::Revolution(SurfaceOfRevolution::new(
                curve, &ax1,
            ))));
        }

        if let Some(args) = ent.simple_args("OFFSET_SURFACE") {
            let bid = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} OFFSET_SURFACE missing basis_surface"))
            })?;
            let d = args.get(2).and_then(StepVal::as_real).ok_or_else(|| {
                IoError::ParseError(format!("#{id} OFFSET_SURFACE missing distance"))
            })?;
            let basis = self.build_surface(bid)?;
            let o = OffsetSurface::new(basis, d * self.scale, false)
                .map_err(|e| IoError::ParseError(format!("#{id} OFFSET_SURFACE: {e}")))?;
            return Ok(Arc::new(Surface::Offset(o)));
        }

        if let Some(args) = ent.simple_args("RECTANGULAR_TRIMMED_SURFACE") {
            let basis_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} RECTANGULAR_TRIMMED_SURFACE missing basis"))
            })?;
            return self.build_surface(basis_id);
        }

        if ent.has_component("B_SPLINE_SURFACE_WITH_KNOTS")
            || ent.has_component("B_SPLINE_SURFACE")
            || ent.has_component("BEZIER_SURFACE")
            || ent.has_component("UNIFORM_SURFACE")
            || ent.has_component("QUASI_UNIFORM_SURFACE")
        {
            let bs = self.build_bspline_surface(id, ent)?;
            return Ok(Arc::new(Surface::BSpline(bs)));
        }

        Err(IoError::UnsupportedEntity(format!(
            "#{id} unsupported surface entity {}",
            ent.primary_name()
        )))
    }

    fn build_bspline_surface(&self, id: u64, ent: &StepEntity) -> Result<BSplineSurface> {
        let (u_deg, v_deg, rows_val, um_opt, vm_opt, uk_opt, vk_opt, w_opt) = match ent {
            StepEntity::Simple { name, args } if name == "B_SPLINE_SURFACE_WITH_KNOTS" => {
                // (name, u_deg, v_deg, poles_grid, form, u_closed, v_closed, self_int, u_mults, v_mults, u_knots, v_knots, knot_spec)
                let u_deg = args.get(1).and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_SURFACE_WITH_KNOTS missing u_degree"))
                })? as i32;
                let v_deg = args.get(2).and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_SURFACE_WITH_KNOTS missing v_degree"))
                })? as i32;
                let rows = args.get(3).and_then(StepVal::as_list).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_SURFACE_WITH_KNOTS missing poles"))
                })?;
                (
                    u_deg,
                    v_deg,
                    rows,
                    args.get(8).and_then(StepVal::as_list),
                    args.get(9).and_then(StepVal::as_list),
                    args.get(10).and_then(StepVal::as_list),
                    args.get(11).and_then(StepVal::as_list),
                    None,
                )
            }
            StepEntity::Simple { name, args }
                if matches!(
                    name.as_str(),
                    "BEZIER_SURFACE" | "UNIFORM_SURFACE" | "QUASI_UNIFORM_SURFACE"
                ) =>
            {
                let u_deg = args.get(1).and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} {name} missing u_degree"))
                })? as i32;
                let v_deg = args.get(2).and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} {name} missing v_degree"))
                })? as i32;
                let rows = args.get(3).and_then(StepVal::as_list).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} {name} missing poles"))
                })?;
                (u_deg, v_deg, rows, None, None, None, None, None)
            }
            StepEntity::Complex(_) => {
                let bss = ent.component("B_SPLINE_SURFACE").ok_or_else(|| {
                    IoError::ParseError(format!("#{id} complex B-spline surface missing B_SPLINE_SURFACE"))
                })?;
                let u_deg = bss.first().and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_SURFACE missing u_degree"))
                })? as i32;
                let v_deg = bss.get(1).and_then(StepVal::as_int).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_SURFACE missing v_degree"))
                })? as i32;
                let rows = bss.get(2).and_then(StepVal::as_list).ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B_SPLINE_SURFACE missing poles"))
                })?;
                let (um, vm, uk, vk) = if let Some(wk) = ent.component("B_SPLINE_SURFACE_WITH_KNOTS") {
                    (
                        wk.first().and_then(StepVal::as_list),
                        wk.get(1).and_then(StepVal::as_list),
                        wk.get(2).and_then(StepVal::as_list),
                        wk.get(3).and_then(StepVal::as_list),
                    )
                } else {
                    (None, None, None, None)
                };
                let weights = ent
                    .component("RATIONAL_B_SPLINE_SURFACE")
                    .and_then(|r| r.first())
                    .and_then(StepVal::as_list);
                (u_deg, v_deg, rows, um, vm, uk, vk, weights)
            }
            _ => {
                return Err(IoError::UnsupportedEntity(format!(
                    "#{id} unsupported B-spline surface representation"
                )));
            }
        };

        let nb_u = rows_val.len();
        if nb_u < 2 {
            return Err(IoError::ParseError(format!(
                "#{id} B-spline surface has fewer than 2 U rows"
            )));
        }
        let mut nb_v = 0usize;
        let mut poles = Vec::new();
        for (iu, row_val) in rows_val.iter().enumerate() {
            let row = row_val.as_list().ok_or_else(|| {
                IoError::ParseError(format!("#{id} B-spline surface row {iu} is not a list"))
            })?;
            if iu == 0 {
                nb_v = row.len();
            } else if row.len() != nb_v {
                return Err(IoError::ParseError(format!(
                    "#{id} B-spline surface jagged pole grid"
                )));
            }
            for pv in row {
                let pid = pv.as_ref().ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B-spline surface pole is not a ref"))
                })?;
                poles.push(self.point(pid)?);
            }
        }

        let (u_knots, u_mults) = match (uk_opt, um_opt) {
            (Some(kv), Some(mv)) => (
                kv.iter().filter_map(StepVal::as_real).collect(),
                mv.iter().filter_map(StepVal::as_int).map(|m| m as i32).collect(),
            ),
            _ => make_subtype_knots(nb_u, u_deg, ent),
        };
        let (v_knots, v_mults) = match (vk_opt, vm_opt) {
            (Some(kv), Some(mv)) => (
                kv.iter().filter_map(StepVal::as_real).collect(),
                mv.iter().filter_map(StepVal::as_int).map(|m| m as i32).collect(),
            ),
            _ => make_subtype_knots(nb_v, v_deg, ent),
        };

        let u_per = (nb_u as i32) != bsplclib::nb_poles(u_deg, false, &u_mults)
            && (nb_u as i32) == bsplclib::nb_poles(u_deg, true, &u_mults);
        let v_per = (nb_v as i32) != bsplclib::nb_poles(v_deg, false, &v_mults)
            && (nb_v as i32) == bsplclib::nb_poles(v_deg, true, &v_mults);

        if let Some(w_rows) = w_opt {
            let mut weights = Vec::with_capacity(poles.len());
            for row_val in w_rows {
                let row = row_val.as_list().ok_or_else(|| {
                    IoError::ParseError(format!("#{id} B-spline surface weight row is not a list"))
                })?;
                for wv in row {
                    weights.push(wv.as_real().unwrap_or(1.0));
                }
            }
            Ok(BSplineSurface::new_rational(
                &poles, &weights, nb_v, &u_knots, &v_knots, &u_mults, &v_mults, u_deg, v_deg,
                u_per, v_per,
            )?)
        } else {
            Ok(BSplineSurface::new(
                &poles, nb_v_checked(nb_v)?, &u_knots, &v_knots, &u_mults, &v_mults, u_deg, v_deg,
                u_per, v_per,
            )?)
        }
    }

    // ---- Topology ----

    fn build_vertex(&mut self, id: u64) -> Result<Vertex> {
        let cid = self.resolve_vertex_id(id);
        if let Some(v) = self.vertex_cache.get(&cid) {
            return Ok(v.clone());
        }
        let ent = self.get(cid)?;
        let args = ent.component("VERTEX_POINT").ok_or_else(|| {
            IoError::UnsupportedEntity(format!(
                "#{cid} expected VERTEX_POINT, got {}",
                ent.primary_name()
            ))
        })?;
        let pid = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{cid} VERTEX_POINT missing point ref"))
        })?;
        let p = self.point(pid)?;
        let v = Builder.make_vertex(&p, precision::confusion());
        self.vertex_cache.insert(cid, v.clone());
        Ok(v)
    }

    fn build_edge_curve(&mut self, id: u64) -> Result<Edge> {
        if let Some(e) = self.edge_cache.get(&id) {
            return Ok(e.clone());
        }
        let ent = self.get(id)?;
        let args = ent.component("EDGE_CURVE").ok_or_else(|| {
            IoError::UnsupportedEntity(format!(
                "#{id} expected EDGE_CURVE, got {}",
                ent.primary_name()
            ))
        })?;
        let v1_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} EDGE_CURVE missing start vertex"))
        })?;
        let v2_id = args.get(2).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} EDGE_CURVE missing end vertex"))
        })?;
        let curve_id = args.get(3).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} EDGE_CURVE missing curve geometry"))
        })?;
        let same_sense = args.get(4).and_then(StepVal::as_bool).unwrap_or(true);

        let v1 = self.build_vertex(v1_id)?;
        let v2 = self.build_vertex(v2_id)?;
        let mut curve = self.build_curve(curve_id)?;

        // Unwrap trimmed curve to basis for edge parameter computation.
        let trim_range = if let Curve::Trimmed(tc) = &*curve {
            let r = (tc.first_parameter(), tc.last_parameter());
            curve = tc.basis_curve().clone();
            Some(r)
        } else {
            None
        };

        // Respect EDGE_CURVE same_sense flag by reversing the underlying curve when false,
        // so the resulting Edge is always parameterized in increasing order from v1 -> v2.
        if !same_sense {
            curve = Arc::new(curve.reversed());
        }

        let p1_3d = bt::pnt(&v1);
        let p2_3d = bt::pnt(&v2);
        let same_vert = v1_id == v2_id || v1.is_same(v2.as_shape());

        let (u1, u2) = if same_vert {
            if curve.is_periodic() {
                let u = project_point_on_curve(&p1_3d, &curve)?;
                let period = curve.period()?;
                (u, u + period)
            } else if let Some((tf, tl)) = trim_range {
                if same_sense {
                    (tf, tl)
                } else {
                    (curve.reversed_parameter(tl), curve.reversed_parameter(tf))
                }
            } else {
                (curve.first_parameter(), curve.last_parameter())
            }
        } else {
            let mut u1 = project_point_on_curve(&p1_3d, &curve)?;
            let mut u2 = project_point_on_curve(&p2_3d, &curve)?;
            if curve.is_periodic() {
                let period = curve.period()?;
                while u2 <= u1 + 1e-9 {
                    u2 += period;
                }
                while u2 > u1 + period + 1e-9 {
                    u2 -= period;
                }
            } else {
                // On a non-periodic curve whose start and end points coincide in 3D (e.g. a clamped
                // closed B-spline boundary of a non-closed B-spline surface — OCCT #1908),
                // `project_point_on_curve` returns `f` for a point at the coincident seam.
                // Since `same_sense` was already applied so the edge runs in increasing parameter
                // order (`u1 < u2`), resolve start-at-seam to `f` and end-at-seam to `l`!
                let f = curve.first_parameter();
                let l = curve.last_parameter();
                if !precision::is_infinite(f) && !precision::is_infinite(l) {
                    if let (Ok(pf), Ok(pl)) = (curve.d0(f), curve.d0(l)) {
                        if pf.distance(&pl) <= 1e-5 {
                            // A short edge that starts or ends beside the seam has its other end
                            // near the seam too. That end lies on the curve where it projects to,
                            // much closer than it lies to the seam, and must not be moved there: the
                            // edge would become the whole curve.
                            let at_seam = |p: &Pnt, seam: &Pnt, u: f64| {
                                let d = p.distance(seam);
                                d <= precision::confusion()
                                    || d <= 1e-5
                                        && !curve.d0(u).is_ok_and(|q| q.distance(p) < 0.1 * d)
                            };
                            if at_seam(&p1_3d, &pf, u1) {
                                u1 = f;
                            }
                            if at_seam(&p2_3d, &pl, u2) {
                                u2 = l;
                            }
                        }
                    }
                }
                if u2 < u1 - 1e-9 {
                    // Curve parameterization ran opposite to v1->v2; flip curve and re-project.
                    curve = Arc::new(curve.reversed());
                    u1 = project_point_on_curve(&p1_3d, &curve)?;
                    u2 = project_point_on_curve(&p2_3d, &curve)?;
                }
            }
            (u1, u2)
        };

        // Ensure vertex tolerances cover curve endpoints (important for loose external STEP files).
        if let Ok(cp1) = curve.d0(u1) {
            let d1 = cp1.distance(&p1_3d);
            if d1 > bt::tolerance_vertex(&v1) && d1 < 1.0 {
                let _ = Builder.update_vertex_tol(&v1, d1 + 1e-7);
            }
        }
        if let Ok(cp2) = curve.d0(u2) {
            let d2 = cp2.distance(&p2_3d);
            if d2 > bt::tolerance_vertex(&v2) && d2 < 1.0 {
                let _ = Builder.update_vertex_tol(&v2, d2 + 1e-7);
            }
        }

        let me = MakeEdge::curve_vertices_params(&curve, &v1, &v2, u1, u2)?;
        let edge = if me.is_done() {
            me.edge()?.clone()
        } else {
            return Err(IoError::Builder(format!(
                "#{id} EDGE_CURVE MakeEdge failed: {:?}",
                me.error()
            )));
        };

        self.edge_cache.insert(id, edge.clone());
        Ok(edge)
    }

    fn build_oriented_edge(&mut self, id: u64) -> Result<Option<Edge>> {
        let ent = self.get(id)?;
        let args = ent.component("ORIENTED_EDGE").ok_or_else(|| {
            IoError::UnsupportedEntity(format!(
                "#{id} expected ORIENTED_EDGE, got {}",
                ent.primary_name()
            ))
        })?;
        // ORIENTED_EDGE(name, *, *, edge_element, orientation)
        let ec_id = args.get(3).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} ORIENTED_EDGE missing edge_element"))
        })?;
        if self.zero_len_edges.contains(&ec_id) {
            return Ok(None);
        }
        let orient = args.get(4).and_then(StepVal::as_bool).unwrap_or(true);
        let edge = self.build_edge_curve(ec_id)?;
        Ok(Some(if orient { edge } else { edge.reversed() }))
    }

    /// Build a list of oriented edges from an `EDGE_LOOP`, or `Err`/`VertexLoop` if `VERTEX_LOOP`.
    fn build_loop(&mut self, id: u64) -> Result<ParsedLoop> {
        let ent = self.get(id)?;
        if let Some(args) = ent.component("EDGE_LOOP") {
            let list = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
                IoError::ParseError(format!("#{id} EDGE_LOOP missing edge list"))
            })?;
            let mut edges = Vec::with_capacity(list.len());
            for ev in list {
                let oe_id = ev.as_ref().ok_or_else(|| {
                    IoError::ParseError(format!("#{id} EDGE_LOOP entry is not a ref"))
                })?;
                if let Some(edge) = self.build_oriented_edge(oe_id)? {
                    edges.push(edge);
                }
            }
            return Ok(ParsedLoop::Edges(edges));
        }
        if let Some(args) = ent.component("VERTEX_LOOP") {
            let vid = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} VERTEX_LOOP missing vertex ref"))
            })?;
            let v = self.build_vertex(vid)?;
            return Ok(ParsedLoop::Vertex(v));
        }
        Err(IoError::UnsupportedEntity(format!(
            "#{id} unsupported loop entity {}",
            ent.primary_name()
        )))
    }

    fn build_advanced_face(&mut self, id: u64) -> Result<Face> {
        let ent = self.get(id)?;
        let args = ent
            .component("ADVANCED_FACE")
            .or_else(|| ent.component("FACE_SURFACE"))
            .ok_or_else(|| {
                IoError::UnsupportedEntity(format!(
                    "#{id} expected ADVANCED_FACE, got {}",
                    ent.primary_name()
                ))
            })?;
        // ADVANCED_FACE(name, bounds, face_geometry, same_sense)
        let bounds_list = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError(format!("#{id} ADVANCED_FACE missing bounds"))
        })?;
        let surf_id = args.get(2).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} ADVANCED_FACE missing surface"))
        })?;
        let same_sense = args.get(3).and_then(StepVal::as_bool).unwrap_or(true);

        let mut surf = self.build_surface(surf_id)?;

        // Parse bounds (outer first, then inner).
        let mut edge_loops: Vec<(bool, Vec<Edge>)> = Vec::new();
        let mut vertex_loops: Vec<Vertex> = Vec::new();
        for bv in bounds_list {
            let bid = bv.as_ref().ok_or_else(|| {
                IoError::ParseError(format!("#{id} ADVANCED_FACE bound is not a ref"))
            })?;
            let bent = self.get(bid)?;
            let is_outer = bent.has_component("FACE_OUTER_BOUND");
            let bargs = bent
                .component("FACE_OUTER_BOUND")
                .or_else(|| bent.component("FACE_BOUND"))
                .ok_or_else(|| {
                    IoError::UnsupportedEntity(format!(
                        "#{bid} expected FACE_BOUND/FACE_OUTER_BOUND, got {}",
                        bent.primary_name()
                    ))
                })?;
            let loop_id = bargs.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{bid} FACE_BOUND missing loop ref"))
            })?;
            let bound_ori = bargs.get(2).and_then(StepVal::as_bool).unwrap_or(true);

            match self.build_loop(loop_id)? {
                ParsedLoop::Edges(mut edges) => {
                    // STEP loop orientation is relative to the FACE normal (`same_sense ? +N : -N`),
                    // whereas OCCT stores wires on the Forward TFace relative to `+N`.
                    let flip = bound_ori != same_sense;
                    if flip {
                        edges.reverse();
                        for e in &mut edges {
                            e.reverse();
                        }
                    }
                    edge_loops.push((is_outer, edges));
                }
                ParsedLoop::Vertex(v) => {
                    vertex_loops.push(v);
                }
            }
        }

        // Put FACE_OUTER_BOUND first if present.
        edge_loops.sort_by_key(|(is_outer, _)| !*is_outer);

        // Full closed surface (sphere, torus, or closed revolution) with no edge bounds -> natural surface restriction.
        if edge_loops.is_empty()
            && (matches!(&*surf, Surface::Sphere(_) | Surface::Torus(_))
                || (surf.is_u_closed() && surf.is_v_closed()))
        {
            let mf = MakeFace::surface(&surf, precision::confusion())?;
            let mut f = mf.face_result()?.clone();
            if !same_sense {
                f.set_orientation(Orientation::Reversed);
            }
            return Ok(f);
        }

        // Spherical cap / hemisphere bounded by a single circle edge: re-orient the sphere's Ax3
        // so +Z points along the circle's axis into the face interior. That turns any tilted or
        // pole-crossing great circle into an exact iso-V circle enclosing only the north pole +Z.
        if let Surface::Sphere(sph) = &*surf {
            if edge_loops.len() == 1 && edge_loops[0].1.len() == 1 {
                if let Some((new_sph, v_pole)) =
                    reorient_sphere_for_circle_cap(sph, &edge_loops[0].1[0], vertex_loops.first())
                {
                    surf = Arc::new(Surface::Sphere(new_sph));
                    if vertex_loops.is_empty() {
                        vertex_loops.push(v_pole);
                    }
                }
            }
        }

        // Cone tip bounded by a single circular loop without an explicit apex VERTEX_LOOP.
        if let Surface::Cone(cone) = &*surf {
            if edge_loops.len() == 1
                && edge_loops[0].1.len() == 1
                && vertex_loops.is_empty()
                && loop_wraps_period(&surf, &edge_loops[0].1, true).abs() > 0.5
            {
                let v_apex = Builder.make_vertex(&cone.apex(), precision::confusion());
                vertex_loops.push(v_apex);
            }
        }

        let face_fwd = Builder.make_face(Some(surf.clone()), precision::confusion());
        let sing_tol = 1e-6_f64.max((self.file_uncertainty * 2.0).min(1e-3));

        // External STEP seam-less periodic or geometrically closed-ends faces:
        // Case 1: U-closed or V-closed surface with opposite period-wrapping loops -> insert seam edge.
        let u_seam_closed = is_u_seam_closed(&surf);
        let v_seam_closed = is_v_seam_closed(&surf);
        if (u_seam_closed || v_seam_closed) && edge_loops.len() >= 2 {
            edge_loops = merge_wrapping_loops_with_seam(
                &face_fwd,
                &surf,
                edge_loops,
                u_seam_closed,
                v_seam_closed,
            );
        }
        // Case 2: Cone or Sphere with 1 base circular loop + 1 apex/pole VERTEX_LOOP -> insert seam edge.
        if matches!(&*surf, Surface::Cone(_) | Surface::Sphere(_))
            && edge_loops.len() == 1
            && edge_loops[0].1.len() == 1
            && vertex_loops.len() == 1
        {
            if let Some(merged) =
                merge_loop_and_apex_with_seam(&surf, &edge_loops[0].1[0], &vertex_loops[0])
            {
                edge_loops = vec![(true, merged)];
            }
        }

        let mut outer_uv_bounds: Option<(f64, f64, f64, f64)> = None;
        let (surf_uf, surf_ul, surf_vf, surf_vl) = surf.bounds();
        let surf_u_span = if surf.is_u_periodic() && surf_uf.is_finite() && surf_ul.is_finite() {
            surf_ul - surf_uf
        } else {
            0.0
        };
        let surf_v_span = if surf.is_v_periodic() && surf_vf.is_finite() && surf_vl.is_finite() {
            surf_vl - surf_vf
        } else {
            0.0
        };

        for (wi, (_, edges)) in edge_loops.into_iter().enumerate() {
            let wire = build_wire_and_pcurves(&face_fwd, &surf, &edges, sing_tol)?;
            if wi == 0 {
                outer_uv_bounds = wire_uv_bounds(&wire, &face_fwd);
            } else if let (Some((ou0, ou1, ov0, ov1)), Some((wu0, wu1, wv0, wv1))) =
                (outer_uv_bounds, wire_uv_bounds(&wire, &face_fwd))
            {
                let du = if surf_u_span > 1e-9 {
                    let target_u = 0.5 * (ou0 + ou1);
                    let cur_u = 0.5 * (wu0 + wu1);
                    ((target_u - cur_u) / surf_u_span).round() * surf_u_span
                } else {
                    0.0
                };
                let dv = if surf_v_span > 1e-9 {
                    let target_v = 0.5 * (ov0 + ov1);
                    let cur_v = 0.5 * (wv0 + wv1);
                    ((target_v - cur_v) / surf_v_span).round() * surf_v_span
                } else {
                    0.0
                };
                if du.abs() > 1e-9 || dv.abs() > 1e-9 {
                    let mut ex = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
                    let mut shifted = HashSet::new();
                    while ex.more() {
                        let e = Edge::from_shape_unchecked(ex.current().clone());
                        ex.next();
                        if shifted.insert(e.tshape_addr()) {
                            shift_edge_pcurve_on_face(&e, &face_fwd, du, dv);
                        }
                    }
                }
            }
            Builder.add(face_fwd.as_shape(), wire.as_shape())?;
        }

        // For multi-wire faces where two wires share a vertex (e.g. a hole tangent or a hair
        // from breaking through a boundary), STEP carries no per-vertex tolerance, so a grazing
        // line/circle overlap of `eps <= edge_tol` produces a chord of `2*sqrt(2*R*eps)` across
        // the shared vertex. Widen ONLY that shared vertex's tolerance to cover the grazing chord.
        let mut built_wires: Vec<Wire> = Vec::new();
        {
            let mut wex = Explorer::find(face_fwd.as_shape(), ShapeEnum::Wire);
            while wex.more() {
                built_wires.push(Wire::from_shape_unchecked(wex.current().clone()));
                wex.next();
            }
        }
        if built_wires.len() >= 2 {
            let graze_tol = 2.0 * self.file_uncertainty.max(1e-6);
            for i in 0..built_wires.len() {
                for j in (i + 1)..built_wires.len() {
                    let mut e1s = Vec::new();
                    let mut ex1 = Explorer::find(built_wires[i].as_shape(), ShapeEnum::Edge);
                    while ex1.more() {
                        e1s.push(Edge::from_shape_unchecked(ex1.current().clone()));
                        ex1.next();
                    }
                    let mut e2s = Vec::new();
                    let mut ex2 = Explorer::find(built_wires[j].as_shape(), ShapeEnum::Edge);
                    while ex2.more() {
                        e2s.push(Edge::from_shape_unchecked(ex2.current().clone()));
                        ex2.next();
                    }
                    for e1 in &e1s {
                        let (v1a, v1b) = top_exp::vertices(e1, false);
                        for e2 in &e2s {
                            let (v2a, v2b) = top_exp::vertices(e2, false);
                            let shared_v = if v1a.is_same(v2a.as_shape()) || v1a.is_same(v2b.as_shape()) {
                                Some(&v1a)
                            } else if v1b.is_same(v2a.as_shape()) || v1b.is_same(v2b.as_shape()) {
                                Some(&v1b)
                            } else {
                                None
                            };
                            let Some(sv) = shared_v else { continue };
                            let (Some(pc1), _, _, _) = bt::curve_on_surface(e1, &face_fwd) else { continue };
                            let (Some(pc2), _, _, _) = bt::curve_on_surface(e2, &face_fwd) else { continue };
                            let pair = match (&*pc1, &*pc2) {
                                (Curve2d::Line(l), Curve2d::Circle(c)) => Some((l, c)),
                                (Curve2d::Circle(c), Curve2d::Line(l)) => Some((l, c)),
                                _ => None,
                            };
                            if let Some((line, circ)) = pair {
                                let ctr = circ.location();
                                let r = circ.radius();
                                let o = line.location();
                                let d = line.direction();
                                let dx = ctr.x() - o.x();
                                let dy = ctr.y() - o.y();
                                let proj = dx * d.x() + dy * d.y();
                                let perp = (dx * d.y() - dy * d.x()).abs();
                                let overlap = r - perp;
                                if overlap > -1e-9 && overlap <= graze_tol {
                                    let half_chord = if r > perp {
                                        (r * r - perp * perp).sqrt()
                                    } else {
                                        0.0
                                    };
                                    let foot_u = o.x() + proj * d.x();
                                    let foot_v = o.y() + proj * d.y();
                                    let p_a = Pnt2d::new(foot_u + half_chord * d.x(), foot_v + half_chord * d.y());
                                    let p_b = Pnt2d::new(foot_u - half_chord * d.x(), foot_v - half_chord * d.y());
                                    let vp = bt::pnt(sv);
                                    let mut req = 0.0f64;
                                    if let Ok(q) = surf.d0(p_a.x(), p_a.y()) {
                                        req = req.max(q.distance(&vp));
                                    }
                                    if let Ok(q) = surf.d0(p_b.x(), p_b.y()) {
                                        req = req.max(q.distance(&vp));
                                    }
                                    if req > bt::tolerance_vertex(sv) && req < 1e-2 {
                                        let _ = Builder.update_vertex_tol(sv, req + 1e-7);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // Fix face orientation on planar multi-wire faces? Keep STEP orientations exact;
        // if non-planar, ensure pcurves exist on all edges.
        let mut face = face_fwd;
        if !same_sense {
            face.set_orientation(Orientation::Reversed);
        }
        Ok(face)
    }

    fn build_shell(&mut self, id: u64) -> Result<(Shell, bool)> {
        let ent = self.get(id)?;
        let is_closed = ent.has_component("CLOSED_SHELL");
        let args = ent
            .component("CLOSED_SHELL")
            .or_else(|| ent.component("OPEN_SHELL"))
            .or_else(|| ent.component("ORIENTED_CLOSED_SHELL"))
            .ok_or_else(|| {
                IoError::UnsupportedEntity(format!(
                    "#{id} expected CLOSED_SHELL/OPEN_SHELL, got {}",
                    ent.primary_name()
                ))
            })?;

        // ORIENTED_CLOSED_SHELL('', *, #shell_id, orientation)
        if ent.has_component("ORIENTED_CLOSED_SHELL") {
            let sid = args.get(2).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} ORIENTED_CLOSED_SHELL missing shell ref"))
            })?;
            let ori = args.get(3).and_then(StepVal::as_bool).unwrap_or(true);
            let (mut sh, cl) = self.build_shell(sid)?;
            if !ori {
                sh.reverse();
            }
            return Ok((sh, cl));
        }

        let face_refs = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError(format!("#{id} SHELL missing cfs_faces list"))
        })?;
        let shell = Builder.make_shell();
        for fv in face_refs {
            let fid = fv.as_ref().ok_or_else(|| {
                IoError::ParseError(format!("#{id} SHELL face entry is not a ref"))
            })?;
            match self.build_advanced_face(fid) {
                Ok(face) => {
                    Builder.add(shell.as_shape(), face.as_shape())?;
                }
                Err(e) => {
                    self.warn(format!("skipped face #{fid} in shell #{id}: {e}"));
                }
            }
        }
        shell.set_closed(is_closed);
        Ok((shell, is_closed))
    }

    fn build_solid(&mut self, id: u64) -> Result<Shape> {
        let ent = self.get(id)?;
        if let Some(args) = ent.component("MANIFOLD_SOLID_BREP") {
            let outer_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} MANIFOLD_SOLID_BREP missing outer shell"))
            })?;
            let (shell, _) = self.build_shell(outer_id)?;
            return finalize_solid(vec![shell]);
        }
        if let Some(args) = ent.component("BREP_WITH_VOIDS") {
            let outer_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
                IoError::ParseError(format!("#{id} BREP_WITH_VOIDS missing outer shell"))
            })?;
            let (outer, _) = self.build_shell(outer_id)?;
            let mut shells = vec![outer];
            if let Some(voids) = args.get(2).and_then(StepVal::as_list) {
                for vv in voids {
                    if let Some(vid) = vv.as_ref() {
                        if let Ok((vsh, _)) = self.build_shell(vid) {
                            shells.push(vsh);
                        }
                    }
                }
            }
            return finalize_solid(shells);
        }
        Err(IoError::UnsupportedEntity(format!(
            "#{id} expected MANIFOLD_SOLID_BREP or BREP_WITH_VOIDS, got {}",
            ent.primary_name()
        )))
    }

    fn build_coordinates_list(&mut self, id: u64) -> Result<Vec<Pnt>> {
        if let Some(pts) = self.coords_cache.get(&id) {
            return Ok(pts.clone());
        }
        let ent = self.get(id)?;
        let args = ent.component("COORDINATES_LIST").ok_or_else(|| {
            IoError::UnsupportedEntity(format!(
                "#{id} expected COORDINATES_LIST, got {}",
                ent.primary_name()
            ))
        })?;
        // COORDINATES_LIST(name, npoints, position_coords)
        let list = args.get(2).and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError(format!("#{id} COORDINATES_LIST missing position_coords"))
        })?;
        let mut pts = Vec::with_capacity(list.len());
        for pv in list {
            let coords = pv.as_list().ok_or_else(|| {
                IoError::ParseError(format!("#{id} COORDINATES_LIST entry is not a coordinate tuple"))
            })?;
            let x = coords.first().and_then(StepVal::as_real).unwrap_or(0.0) * self.scale;
            let y = coords.get(1).and_then(StepVal::as_real).unwrap_or(0.0) * self.scale;
            let z = coords.get(2).and_then(StepVal::as_real).unwrap_or(0.0) * self.scale;
            pts.push(Pnt::new(x, y, z));
        }
        self.coords_cache.insert(id, pts.clone());
        Ok(pts)
    }

    fn collect_tessellated_item_triangles(
        &mut self,
        id: u64,
        out_tris: &mut Vec<(Pnt, Pnt, Pnt, Option<Vec3>)>,
    ) -> Result<()> {
        let ent = self.get(id)?;
        if let Some(args) = ent.component("TESSELLATED_SHELL") {
            if let Some(items) = args.get(1).and_then(StepVal::as_list) {
                for iv in items {
                    if let Some(iid) = iv.as_ref() {
                        self.collect_tessellated_item_triangles(iid, out_tris)?;
                    }
                }
            }
            return Ok(());
        }

        let is_simple = ent.has_component("TRIANGULATED_FACE")
            || ent.has_component("TRIANGULATED_SURFACE_SET");
        let is_complex = ent.has_component("COMPLEX_TRIANGULATED_FACE")
            || ent.has_component("COMPLEX_TRIANGULATED_SURFACE_SET");
        if !is_simple && !is_complex {
            return Ok(());
        }
        let args = ent
            .component("TRIANGULATED_FACE")
            .or_else(|| ent.component("COMPLEX_TRIANGULATED_FACE"))
            .or_else(|| ent.component("TRIANGULATED_SURFACE_SET"))
            .or_else(|| ent.component("COMPLEX_TRIANGULATED_SURFACE_SET"))
            .ok_or_else(|| {
                IoError::UnsupportedEntity(format!("#{id} unsupported tessellated item"))
            })?;

        // (name, coordinates_ref, pnmax, normals, [geometric_link], pnindex, triangles | (strips, fans))
        let coords_id = args.get(1).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} triangulated item missing coordinates ref"))
        })?;
        let coords = self.build_coordinates_list(coords_id)?;

        // Parse optional normals list for triangle winding verification.
        let normals: Vec<Vec3> = args
            .get(3)
            .and_then(StepVal::as_list)
            .map(|nl| {
                nl.iter()
                    .filter_map(|v| {
                        let c = v.as_list()?;
                        Some(Vec3::new(
                            c.first().and_then(StepVal::as_real)?,
                            c.get(1).and_then(StepVal::as_real)?,
                            c.get(2).and_then(StepVal::as_real)?,
                        ))
                    })
                    .collect()
            })
            .unwrap_or_default();

        // TRIANGULATED_FACE / COMPLEX_TRIANGULATED_FACE have geometric_link at index 4, pnindex at 5.
        // TRIANGULATED_SURFACE_SET / COMPLEX_TRIANGULATED_SURFACE_SET omit geometric_link (pnindex at 4).
        let has_geom_link =
            ent.has_component("TRIANGULATED_FACE") || ent.has_component("COMPLEX_TRIANGULATED_FACE");
        let pnindex_pos = if has_geom_link { 5 } else { 4 };
        let pnindex: Vec<usize> = args
            .get(pnindex_pos)
            .and_then(StepVal::as_list)
            .map(|pl| {
                pl.iter()
                    .filter_map(StepVal::as_int)
                    .filter(|&k| k > 0)
                    .map(|k| k as usize)
                    .collect()
            })
            .unwrap_or_default();

        let resolve_pt = |local_1based: i64| -> Option<Pnt> {
            if local_1based <= 0 {
                return None;
            }
            let li = (local_1based - 1) as usize;
            let global_1based = if pnindex.is_empty() {
                local_1based as usize
            } else {
                *pnindex.get(li)?
            };
            coords.get(global_1based.checked_sub(1)?).copied()
        };
        let resolve_hint_normal = |i0: i64, i1: i64, i2: i64| -> Option<Vec3> {
            if normals.is_empty() {
                return None;
            }
            if normals.len() == 1 {
                return Some(normals[0]);
            }
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            let mut count = 0;
            for k in [i0, i1, i2] {
                if k > 0 {
                    if let Some(&n) = normals.get((k - 1) as usize) {
                        sum = sum.added(&n);
                        count += 1;
                    }
                }
            }
            if count > 0 && sum.magnitude() > 1e-9 {
                Some(sum)
            } else {
                None
            }
        };

        if is_simple {
            if let Some(tris) = args.get(pnindex_pos + 1).and_then(StepVal::as_list) {
                for tv in tris {
                    let Some(tuple) = tv.as_list() else { continue };
                    if tuple.len() < 3 {
                        continue;
                    }
                    let (Some(a), Some(b), Some(c)) = (
                        tuple[0].as_int(),
                        tuple[1].as_int(),
                        tuple[2].as_int(),
                    ) else {
                        continue;
                    };
                    if let (Some(pa), Some(pb), Some(pc)) =
                        (resolve_pt(a), resolve_pt(b), resolve_pt(c))
                    {
                        out_tris.push((pa, pb, pc, resolve_hint_normal(a, b, c)));
                    }
                }
            }
        } else {
            // COMPLEX_TRIANGULATED_FACE: triangle_strips at pnindex_pos + 1, triangle_fans at pnindex_pos + 2.
            if let Some(strips) = args.get(pnindex_pos + 1).and_then(StepVal::as_list) {
                for sv in strips {
                    let Some(strip) = sv.as_list() else { continue };
                    let idxs: Vec<i64> = strip.iter().filter_map(StepVal::as_int).collect();
                    for k in 0..idxs.len().saturating_sub(2) {
                        let (a, b, c) = if k % 2 == 0 {
                            (idxs[k], idxs[k + 1], idxs[k + 2])
                        } else {
                            (idxs[k + 1], idxs[k], idxs[k + 2])
                        };
                        if let (Some(pa), Some(pb), Some(pc)) =
                            (resolve_pt(a), resolve_pt(b), resolve_pt(c))
                        {
                            out_tris.push((pa, pb, pc, resolve_hint_normal(a, b, c)));
                        }
                    }
                }
            }
            if let Some(fans) = args.get(pnindex_pos + 2).and_then(StepVal::as_list) {
                for fv in fans {
                    let Some(fan) = fv.as_list() else { continue };
                    let idxs: Vec<i64> = fan.iter().filter_map(StepVal::as_int).collect();
                    if idxs.len() < 3 {
                        continue;
                    }
                    let center = idxs[0];
                    for k in 1..(idxs.len() - 1) {
                        let (a, b, c) = (center, idxs[k], idxs[k + 1]);
                        if let (Some(pa), Some(pb), Some(pc)) =
                            (resolve_pt(a), resolve_pt(b), resolve_pt(c))
                        {
                            out_tris.push((pa, pb, pc, resolve_hint_normal(a, b, c)));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn build_tessellated_solid(&mut self, id: u64) -> Result<Shape> {
        let ent = self.get(id)?;
        let args = ent
            .component("TESSELLATED_SOLID")
            .or_else(|| ent.component("TESSELLATED_SHELL"))
            .ok_or_else(|| {
                IoError::UnsupportedEntity(format!(
                    "#{id} expected TESSELLATED_SOLID/TESSELLATED_SHELL, got {}",
                    ent.primary_name()
                ))
            })?;
        let items = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError(format!("#{id} TESSELLATED_SOLID missing items list"))
        })?;
        let mut raw_tris: Vec<(Pnt, Pnt, Pnt, Option<Vec3>)> = Vec::new();
        for iv in items {
            if let Some(iid) = iv.as_ref() {
                self.collect_tessellated_item_triangles(iid, &mut raw_tris)?;
            }
        }
        if raw_tris.is_empty() {
            return Err(IoError::EmptyShape("TESSELLATED_SOLID has no triangles"));
        }

        // Deduplicate vertices at tolerance `vtol`.
        let vtol = precision::confusion().max(self.file_uncertainty.min(1e-4));
        let inv_grid = 1.0 / (vtol * 10.0).max(1e-6);
        let mut cell_map: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
        let mut unique_pts: Vec<Pnt> = Vec::new();
        let mut unique_verts: Vec<Vertex> = Vec::new();

        let mut intern_point = |p: Pnt| -> usize {
            let gx = (p.x() * inv_grid).round() as i64;
            let gy = (p.y() * inv_grid).round() as i64;
            let gz = (p.z() * inv_grid).round() as i64;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(cands) = cell_map.get(&(gx + dx, gy + dy, gz + dz)) {
                            for &idx in cands {
                                if unique_pts[idx].distance(&p) <= vtol * 2.0 {
                                    return idx;
                                }
                            }
                        }
                    }
                }
            }
            let idx = unique_pts.len();
            unique_pts.push(p);
            unique_verts.push(Builder.make_vertex(&p, vtol));
            cell_map.entry((gx, gy, gz)).or_default().push(idx);
            idx
        };

        // Filter non-degenerate triangles and align winding with normal hint if present.
        let mut tris: Vec<[usize; 3]> = Vec::with_capacity(raw_tris.len());
        for (pa, pb, pc, hint_n) in raw_tris {
            let ia = intern_point(pa);
            let ib = intern_point(pb);
            let ic = intern_point(pc);
            if ia == ib || ib == ic || ic == ia {
                continue;
            }
            let cross = Vec3::from_points(&pa, &pb).crossed(&Vec3::from_points(&pa, &pc));
            if cross.magnitude() <= 1e-18 {
                continue;
            }
            if let Some(hn) = hint_n {
                if cross.dot(&hn) < 0.0 {
                    tris.push([ia, ic, ib]);
                    continue;
                }
            }
            tris.push([ia, ib, ic]);
        }
        if tris.is_empty() {
            return Err(IoError::EmptyShape(
                "TESSELLATED_SOLID has no non-degenerate triangles",
            ));
        }

        // Propagate consistent orientation across shared manifold edges via BFS.
        let mut edge_to_tris: HashMap<(usize, usize), Vec<(usize, bool)>> = HashMap::new();
        for (ti, &[a, b, c]) in tris.iter().enumerate() {
            for (u, v) in [(a, b), (b, c), (c, a)] {
                let key = if u < v { (u, v) } else { (v, u) };
                edge_to_tris.entry(key).or_default().push((ti, u < v));
            }
        }
        let mut visited = vec![false; tris.len()];
        let mut flip = vec![false; tris.len()];
        let mut queue = VecDeque::new();
        for start in 0..tris.len() {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            queue.push_back(start);
            while let Some(ti) = queue.pop_front() {
                let [a, b, c] = tris[ti];
                for (u, v) in [(a, b), (b, c), (c, a)] {
                    let key = if u < v { (u, v) } else { (v, u) };
                    let dir_cur = (u < v) ^ flip[ti];
                    if let Some(inc) = edge_to_tris.get(&key) {
                        if inc.len() == 2 {
                            for &(tj, dir_j) in inc {
                                if tj != ti && !visited[tj] {
                                    visited[tj] = true;
                                    // Adjacent triangles must traverse their shared edge in opposite directions.
                                    flip[tj] = dir_j == dir_cur;
                                    queue.push_back(tj);
                                }
                            }
                        }
                    }
                }
            }
        }
        for (ti, f) in flip.iter().enumerate() {
            if *f {
                tris[ti].swap(1, 2);
            }
        }

        // Build shared topological edges and planar triangle faces.
        let mut edge_map: HashMap<(usize, usize), Edge> = HashMap::new();
        let shell = Builder.make_shell();
        for &[ia, ib, ic] in &tris {
            let p0 = unique_pts[ia];
            let p1 = unique_pts[ib];
            let p2 = unique_pts[ic];
            let cross = Vec3::from_points(&p0, &p1).crossed(&Vec3::from_points(&p0, &p2));
            let Ok(norm) = Dir::from_vec(cross) else {
                continue;
            };
            let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(p0, norm)));
            let face = Builder.make_face(Some(plane), vtol);
            let wire = Builder.make_wire();
            let mut ok = true;
            for (u, v) in [(ia, ib), (ib, ic), (ic, ia)] {
                let (lo, hi, fwd) = if u < v { (u, v, true) } else { (v, u, false) };
                let edge = if let Some(e) = edge_map.get(&(lo, hi)) {
                    e.clone()
                } else {
                    let pu = unique_pts[lo];
                    let pv = unique_pts[hi];
                    let dvec = Vec3::from_points(&pu, &pv);
                    let len = dvec.magnitude();
                    let Ok(ldir) = Dir::from_vec(dvec) else {
                        ok = false;
                        break;
                    };
                    let line: HCurve = Arc::new(Curve::Line(Line::from_pnt_dir(pu, ldir)));
                    let Ok(me) = MakeEdge::curve_vertices_params(
                        &line,
                        &unique_verts[lo],
                        &unique_verts[hi],
                        0.0,
                        len,
                    ) else {
                        ok = false;
                        break;
                    };
                    let Ok(e) = me.edge() else {
                        ok = false;
                        break;
                    };
                    let e = e.clone();
                    edge_map.insert((lo, hi), e.clone());
                    e
                };
                let oriented = if fwd { edge } else { edge.reversed() };
                Builder.add(wire.as_shape(), oriented.as_shape())?;
            }
            if ok {
                wire.set_closed(true);
                Builder.add(face.as_shape(), wire.as_shape())?;
                Builder.add(shell.as_shape(), face.as_shape())?;
            }
        }
        shell.set_closed(true);
        finalize_solid(vec![shell])
    }

    fn build_surface_model(&mut self, id: u64) -> Result<Vec<Shape>> {
        let ent = self.get(id)?;
        let args = ent.component("SHELL_BASED_SURFACE_MODEL").ok_or_else(|| {
            IoError::UnsupportedEntity(format!(
                "#{id} expected SHELL_BASED_SURFACE_MODEL, got {}",
                ent.primary_name()
            ))
        })?;
        let sbsm_list = args.get(1).and_then(StepVal::as_list).ok_or_else(|| {
            IoError::ParseError(format!("#{id} SHELL_BASED_SURFACE_MODEL missing shells"))
        })?;
        let mut out = Vec::new();
        for sv in sbsm_list {
            if let Some(sid) = sv.as_ref() {
                let (sh, _) = self.build_shell(sid)?;
                out.push(sh.into_shape());
            }
        }
        Ok(out)
    }

    /// Compute rigid displacement transform from `ITEM_DEFINED_TRANSFORMATION` (`ax2_from -> ax2_to`).
    fn item_defined_transform(&self, id: u64) -> Result<Trsf> {
        let ent = self.get(id)?;
        let args = ent.component("ITEM_DEFINED_TRANSFORMATION").ok_or_else(|| {
            IoError::UnsupportedEntity(format!(
                "#{id} expected ITEM_DEFINED_TRANSFORMATION, got {}",
                ent.primary_name()
            ))
        })?;
        // ITEM_DEFINED_TRANSFORMATION(name, desc, transform_item_1, transform_item_2)
        let from_id = args.get(2).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} ITEM_DEFINED_TRANSFORMATION missing item 1"))
        })?;
        let to_id = args.get(3).and_then(StepVal::as_ref).ok_or_else(|| {
            IoError::ParseError(format!("#{id} ITEM_DEFINED_TRANSFORMATION missing item 2"))
        })?;
        let from_ax = Ax3::from_ax2(&self.axis2(from_id)?);
        let to_ax = Ax3::from_ax2(&self.axis2(to_id)?);
        let mut t = Trsf::new();
        t.set_displacement(&from_ax, &to_ax);
        Ok(t)
    }
}

fn nb_v_checked(nb_v: usize) -> Result<usize> {
    if nb_v < 2 {
        Err(IoError::ParseError(
            "B-spline surface has fewer than 2 V columns".into(),
        ))
    } else {
        Ok(nb_v)
    }
}

/// Construct knot and multiplicity vectors for implicit STEP B-spline subtypes
/// (`BEZIER_CURVE`/`BEZIER_SURFACE`, `UNIFORM_CURVE`/`UNIFORM_SURFACE`,
/// `QUASI_UNIFORM_CURVE`/`QUASI_UNIFORM_SURFACE`).
fn make_subtype_knots(n_poles: usize, deg: i32, ent: &StepEntity) -> (Vec<f64>, Vec<i32>) {
    let d = deg.max(1) as usize;
    let is_bezier = ent.has_component("BEZIER_SURFACE") || ent.has_component("BEZIER_CURVE");
    let is_uniform = ent.has_component("UNIFORM_SURFACE") || ent.has_component("UNIFORM_CURVE");
    if is_bezier {
        if n_poles == d + 1 {
            return (vec![0.0, 1.0], vec![deg + 1, deg + 1]);
        }
        if n_poles > d + 1 && (n_poles - 1).is_multiple_of(d) {
            let n_segs = (n_poles - 1) / d;
            let knots: Vec<f64> = (0..=n_segs).map(|k| k as f64).collect();
            let mut mults = vec![deg; n_segs + 1];
            mults[0] = deg + 1;
            mults[n_segs] = deg + 1;
            return (knots, mults);
        }
    }
    if is_uniform && n_poles > d + 1 {
        let n_k = n_poles + d + 1;
        let knots: Vec<f64> = (0..n_k).map(|k| k as f64).collect();
        let mults = vec![1i32; n_k];
        return (knots, mults);
    }
    if n_poles == d + 1 {
        (vec![0.0, 1.0], vec![deg + 1, deg + 1])
    } else {
        let n_k = n_poles - d + 1;
        let knots: Vec<f64> = (0..n_k).map(|k| k as f64).collect();
        let mut mults = vec![1i32; n_k];
        mults[0] = deg + 1;
        mults[n_k - 1] = deg + 1;
        (knots, mults)
    }
}

enum ParsedLoop {
    Edges(Vec<Edge>),
    Vertex(Vertex),
}

// ============================================================================
// Analytical & Fallback Projection + PCurve / Seam / Pole Builders
// ============================================================================

fn project_point_on_curve(p: &Pnt, curve: &HCurve) -> Result<f64> {
    match &**curve {
        Curve::Line(l) => {
            let v = Vec3::from_points(l.position().location(), p);
            Ok(v.dot(&Vec3::from_dir(l.position().direction())))
        }
        Curve::Circle(c) => Ok(elclib::circle_parameter(c.position(), p)),
        Curve::Ellipse(e) => Ok(elclib::ellipse_parameter(
            e.position(),
            e.major_radius(),
            e.minor_radius(),
            p,
        )),
        Curve::Parabola(par) => Ok(elclib::parabola_parameter(par.position(), p)),
        Curve::Hyperbola(hyp) => Ok(elclib::hyperbola_parameter(
            hyp.position(),
            hyp.major_radius(),
            hyp.minor_radius(),
            p,
        )),
        Curve::Trimmed(tc) => project_point_on_curve(p, tc.basis_curve()),
        _ => {
            let f = curve.first_parameter();
            let l = curve.last_parameter();
            // Always include exact finite curve endpoints as candidates so Extrema_ExtPC
            // (which may only return interior stationary points) never loses to a far interior point
            // on large-scale B-splines (e.g. 50 m cylinders).
            let mut best_u = f;
            let mut best_d2 = f64::MAX;
            if !precision::is_infinite(f) && !precision::is_infinite(l) {
                let d_first = curve.d0(f)?.square_distance(p);
                let d_last = curve.d0(l)?.square_distance(p);
                // Only a point at an end is that end's: one a little way along the curve, as where
                // a short edge begins, projects to where it lies.
                let eps2 = precision::confusion() * precision::confusion();
                if d_first <= eps2 && d_first <= d_last {
                    return Ok(f);
                }
                if d_last <= eps2 && d_last < d_first {
                    return Ok(l);
                }
                if d_first <= d_last {
                    best_u = f;
                    best_d2 = d_first;
                } else {
                    best_u = l;
                    best_d2 = d_last;
                }
            }
            let gac = GeomAdaptorCurve::new(curve)?;
            let ext = ExtPC::new(p, &gac, 1e-10)?;
            if ext.is_done() {
                for i in 1..=ext.nb_ext()? {
                    let d2 = ext.square_distance(i)?;
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_u = ext.point(i)?.parameter();
                    }
                }
            }
            if best_d2 < f64::MAX {
                return Ok(best_u);
            }
            // Coarse sampling fallback
            let n = 64;
            let mut best_u = f;
            let mut best_d2 = f64::MAX;
            for i in 0..=n {
                let u = f + (l - f) * (i as f64 / n as f64);
                if let Ok(q) = curve.d0(u) {
                    let d2 = q.square_distance(p);
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_u = u;
                    }
                }
            }
            Ok(best_u)
        }
    }
}

/// Project a 3D point onto a surface to obtain `(u, v)`.
fn project_point_on_surface(surf: &HSurface, p: &Pnt) -> Pnt2d {
    match &**surf {
        Surface::Plane(pl) => {
            let (u, v) = elslib::plane_parameters(pl.position(), p);
            Pnt2d::new(u, v)
        }
        Surface::Cylinder(c) => {
            let (u, v) = elslib::cylinder_parameters(c.position(), c.radius(), p);
            Pnt2d::new(u, v)
        }
        Surface::Cone(c) => {
            let (u, v) = elslib::cone_parameters(c.position(), c.ref_radius(), c.semi_angle(), p);
            Pnt2d::new(u, v)
        }
        Surface::Sphere(s) => {
            let (u, v) = elslib::sphere_parameters(s.position(), s.radius(), p);
            Pnt2d::new(u, v)
        }
        Surface::Torus(t) => {
            let (u, v) = elslib::torus_parameters(t.position(), t.major_radius(), t.minor_radius(), p);
            Pnt2d::new(u, v)
        }
        _ => {
            let mut sas = ShapeAnalysisSurface::new(surf.clone());
            sas.value_of_uv(*p, precision::confusion())
        }
    }
}

/// Returns `true` if `surf` is U-periodic, `is_u_closed()`, or its `u = u_min` and `u = u_max`
/// boundary curves coincide geometrically in 3D (OCCT #1908: non-closed clamped B-spline surface
/// whose two U ends meet in 3D).
fn is_u_seam_closed(surf: &HSurface) -> bool {
    if surf.is_u_periodic() || surf.is_u_closed() {
        return true;
    }
    let (uf, ul, vf, vl) = surf.bounds();
    if !uf.is_finite()
        || !ul.is_finite()
        || !vf.is_finite()
        || !vl.is_finite()
        || (ul - uf).abs() < 1e-9
    {
        return false;
    }
    for i in 0..=8 {
        let v = vf + (vl - vf) * (i as f64 / 8.0);
        let (Ok(p1), Ok(p2)) = (surf.d0(uf, v), surf.d0(ul, v)) else {
            return false;
        };
        if p1.distance(&p2) > 1e-4 {
            return false;
        }
    }
    true
}

/// Returns `true` if `surf` is V-periodic, `is_v_closed()`, or its `v = v_min` and `v = v_max`
/// boundary curves coincide geometrically in 3D.
fn is_v_seam_closed(surf: &HSurface) -> bool {
    if surf.is_v_periodic() || surf.is_v_closed() {
        return true;
    }
    let (uf, ul, vf, vl) = surf.bounds();
    if !uf.is_finite()
        || !ul.is_finite()
        || !vf.is_finite()
        || !vl.is_finite()
        || (vl - vf).abs() < 1e-9
    {
        return false;
    }
    for i in 0..=8 {
        let u = uf + (ul - uf) * (i as f64 / 8.0);
        let (Ok(p1), Ok(p2)) = (surf.d0(u, vf), surf.d0(u, vl)) else {
            return false;
        };
        if p1.distance(&p2) > 1e-4 {
            return false;
        }
    }
    true
}

/// Unwrap angle difference `delta` into `[-period/2, period/2]`.
fn unwrap_periodic_delta(delta: f64, period: f64) -> f64 {
    let mut d = delta;
    while d > 0.5 * period {
        d -= period;
    }
    while d < -0.5 * period {
        d += period;
    }
    d
}

/// Project a 3D point onto a surface, reusing a `ShapeAnalysisSurface` for non-elementary surfaces
/// and tracking from `prev_uv` when available.
fn project_point_on_surface_tracked(
    surf: &HSurface,
    sas: &mut Option<ShapeAnalysisSurface>,
    prev_uv: Option<Pnt2d>,
    p: &Pnt,
) -> Pnt2d {
    match &**surf {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => project_point_on_surface(surf, p),
        _ => {
            let s = sas.get_or_insert_with(|| ShapeAnalysisSurface::new(surf.clone()));
            if let Some(prev) = prev_uv {
                s.next_value_of_uv(prev, *p, precision::confusion(), 1e-4)
            } else {
                s.value_of_uv(*p, precision::confusion())
            }
        }
    }
}

/// Try to build an exact linear 2D pcurve (`Line2d` for unit speed, or degree-1 `BSplineCurve2d`
/// for arbitrary constant speed) for an edge on an elementary/revolved/extruded/B-spline surface
/// when the 3D edge is an iso-U, iso-V, or linear-UV curve.
fn try_analytic_iso_pcurve(
    surf: &HSurface,
    c3d: &HCurve,
    first: f64,
    last: f64,
    u_closed: bool,
    v_closed: bool,
) -> Option<HCurve2d> {
    if matches!(&**surf, Surface::Plane(_)) {
        return None;
    }
    let dt = last - first;
    if dt.abs() < 1e-12 {
        return None;
    }
    let samples = 9usize;
    let u_per = surf.is_u_periodic();
    let v_per = surf.is_v_periodic();
    let (uf, ul, vf, vl) = surf.bounds();
    let u_span = if u_closed && uf.is_finite() && ul.is_finite() {
        ul - uf
    } else {
        0.0
    };
    let v_span = if v_closed && vf.is_finite() && vl.is_finite() {
        vl - vf
    } else {
        0.0
    };

    // Sample interior points (avoiding exact poles at t=first/last where u is indeterminate,
    // and avoiding ambiguous coincident seam endpoints on non-periodic closed B-spline surfaces).
    let mut ts = Vec::with_capacity(samples);
    let mut uvs: Vec<Pnt2d> = Vec::with_capacity(samples);
    let mut sas: Option<ShapeAnalysisSurface> = None;
    for k in 0..samples {
        let frac = (k as f64 + 0.5) / (samples as f64);
        let t = first + frac * dt;
        let p = c3d.d0(t).ok()?;
        let prev_opt = uvs.last().copied();
        let mut uv = project_point_on_surface_tracked(surf, &mut sas, prev_opt, &p);
        if let Some(prev) = prev_opt {
            if u_closed && u_span > 0.0 {
                let du = unwrap_periodic_delta(uv.x() - prev.x(), u_span);
                uv.set_x(prev.x() + du);
            }
            if v_closed && v_span > 0.0 {
                let dv = unwrap_periodic_delta(uv.y() - prev.y(), v_span);
                uv.set_y(prev.y() + dv);
            }
        }
        ts.push(t);
        uvs.push(uv);
    }

    // Fit UV(t) = UV0 + (du/dt, dv/dt) * (t - t0)
    let t0 = ts[0];
    let t_end = *ts.last()?;
    let span_t = t_end - t0;
    if span_t.abs() < 1e-12 {
        return None;
    }
    let du_dt = (uvs.last()?.x() - uvs[0].x()) / span_t;
    let dv_dt = (uvs.last()?.y() - uvs[0].y()) / span_t;
    let speed = (du_dt * du_dt + dv_dt * dv_dt).sqrt();
    if speed < 1e-12 {
        return None;
    }

    let mut u_at_0 = uvs[0].x() - du_dt * t0;
    let mut v_at_0 = uvs[0].y() - dv_dt * t0;

    // For non-periodic closed surfaces (e.g. clamped B-spline tubes), shift UV into [uf, ul] x [vf, vl].
    let mid_t = 0.5 * (first + last);
    if !u_per && u_closed && u_span > 0.0 {
        let mid_u = u_at_0 + du_dt * mid_t;
        if mid_u < uf - 1e-7 || mid_u > ul + 1e-7 {
            let k = ((mid_u - uf) / u_span).floor();
            u_at_0 -= k * u_span;
        }
    }
    if !v_per && v_closed && v_span > 0.0 {
        let mid_v = v_at_0 + dv_dt * mid_t;
        if mid_v < vf - 1e-7 || mid_v > vl + 1e-7 {
            let k = ((mid_v - vf) / v_span).floor();
            v_at_0 -= k * v_span;
        }
    }

    // Verify linearity AND 3D accuracy across all points including endpoints.
    for k in 0..=8 {
        let t = first + (k as f64 / 8.0) * dt;
        let p3 = c3d.d0(t).ok()?;
        let mut u = u_at_0 + du_dt * t;
        let mut v = v_at_0 + dv_dt * t;
        if !u_per && uf.is_finite() && ul.is_finite() {
            if u < uf - 1e-5 || u > ul + 1e-5 {
                return None;
            }
            u = u.clamp(uf, ul);
        }
        if !v_per && vf.is_finite() && vl.is_finite() {
            if v < vf - 1e-5 || v > vl + 1e-5 {
                return None;
            }
            v = v.clamp(vf, vl);
        }
        let ps = surf.d0(u, v).ok()?;
        if p3.distance(&ps) > 1e-5 {
            return None;
        }
    }

    if (speed - 1.0).abs() <= 1e-6 {
        let dir2d = Dir2d::new(du_dt, dv_dt).ok()?;
        let line = Line2d::new(Ax2d::new(Pnt2d::new(u_at_0, v_at_0), dir2d));
        Some(Arc::new(Curve2d::Line(line)))
    } else {
        let mut u1 = u_at_0 + du_dt * first;
        let mut v1 = v_at_0 + dv_dt * first;
        let mut u2 = u_at_0 + du_dt * last;
        let mut v2 = v_at_0 + dv_dt * last;
        if !u_per && uf.is_finite() && ul.is_finite() {
            u1 = u1.clamp(uf, ul);
            u2 = u2.clamp(uf, ul);
        }
        if !v_per && vf.is_finite() && vl.is_finite() {
            v1 = v1.clamp(vf, vl);
            v2 = v2.clamp(vf, vl);
        }
        let bs = BSplineCurve2d::new(
            vec![Pnt2d::new(u1, v1), Pnt2d::new(u2, v2)],
            vec![first, last],
            vec![2, 2],
            1,
            false,
        )
        .ok()?;
        Some(Arc::new(Curve2d::BSpline(bs)))
    }
}

/// Evaluate the maximum 3D discrepancy `|c3d(t) - surf(pc(t))|` across `[first, last]`
/// to verify `SameParameter` validity of a candidate pcurve.
fn pcurve_max_error_3d(
    surf: &HSurface,
    c3d: &HCurve,
    pc: &HCurve2d,
    first: f64,
    last: f64,
) -> Option<f64> {
    let dt = last - first;
    let (uf, ul, vf, vl) = surf.bounds();
    let u_per = surf.is_u_periodic();
    let v_per = surf.is_v_periodic();
    let mut max_err = 0.0_f64;
    for k in 0..=12 {
        let t = first + (k as f64 / 12.0) * dt;
        let p3 = c3d.d0(t).ok()?;
        let uv = pc.d0(t).ok()?;
        let mut u = uv.x();
        let mut v = uv.y();
        if !u_per && uf.is_finite() && ul.is_finite() {
            if u < uf - 1e-4 || u > ul + 1e-4 {
                return None;
            }
            u = u.clamp(uf, ul);
        }
        if !v_per && vf.is_finite() && vl.is_finite() {
            if v < vf - 1e-4 || v > vl + 1e-4 {
                return None;
            }
            v = v.clamp(vf, vl);
        }
        let ps = surf.d0(u, v).ok()?;
        max_err = max_err.max(p3.distance(&ps));
    }
    Some(max_err)
}

/// Build an exact `SameParameter` cubic `BSplineCurve2d` on `[first, last]` by projecting `c3d`
/// outward from its midpoint (avoiding ambiguous seam/pole endpoints) and unwrapping periodic or
/// geometrically closed-ends jumps (`u_closed` / `v_closed`).
fn project_same_parameter_pcurve(
    surf: &HSurface,
    c3d: &HCurve,
    first: f64,
    last: f64,
    u_closed: bool,
    v_closed: bool,
) -> Option<(HCurve2d, f64)> {
    let dt = last - first;
    if dt.abs() < 1e-12 {
        return None;
    }
    let (uf, ul, vf, vl) = surf.bounds();
    let u_per = surf.is_u_periodic();
    let v_per = surf.is_v_periodic();
    let u_span = if u_closed && uf.is_finite() && ul.is_finite() {
        ul - uf
    } else {
        0.0
    };
    let v_span = if v_closed && vf.is_finite() && vl.is_finite() {
        vl - vf
    } else {
        0.0
    };

    const N_INIT: usize = 65;
    let mut params: Vec<f64> = (0..N_INIT)
        .map(|k| first + dt * (k as f64) / ((N_INIT - 1) as f64))
        .collect();
    let mut uvs = vec![Pnt2d::new(0.0, 0.0); N_INIT];
    let mut sas: Option<ShapeAnalysisSurface> = None;

    // Project midpoint first (guaranteed interior, away from coincident seam endpoints and poles).
    let mid = N_INIT / 2;
    let p_mid = c3d.d0(params[mid]).ok()?;
    uvs[mid] = project_point_on_surface_tracked(surf, &mut sas, None, &p_mid);

    let step_project = |sas: &mut Option<ShapeAnalysisSurface>, prev: Pnt2d, t: f64| -> Option<Pnt2d> {
        let p = c3d.d0(t).ok()?;
        let mut uv = project_point_on_surface_tracked(surf, sas, Some(prev), &p);
        if u_closed && u_span > 0.0 {
            let du = unwrap_periodic_delta(uv.x() - prev.x(), u_span);
            uv.set_x(prev.x() + du);
        }
        if v_closed && v_span > 0.0 {
            let dv = unwrap_periodic_delta(uv.y() - prev.y(), v_span);
            uv.set_y(prev.y() + dv);
        }
        Some(uv)
    };

    for k in (mid + 1)..N_INIT {
        uvs[k] = step_project(&mut sas, uvs[k - 1], params[k])?;
    }
    for k in (0..mid).rev() {
        uvs[k] = step_project(&mut sas, uvs[k + 1], params[k])?;
    }

    // Helper: not-a-knot cubic B-spline interpolation parameterized identically to `params`.
    let build_interp = |params: &[f64], uvs: &[Pnt2d]| -> Option<HCurve2d> {
        let n = params.len();
        if n < 4 {
            return None;
        }
        let mut knots = Vec::with_capacity(n - 2);
        knots.push(params[0]);
        knots.extend_from_slice(&params[2..(n - 2)]);
        knots.push(params[n - 1]);
        let mut mults = vec![1i32; knots.len()];
        mults[0] = 4;
        *mults.last_mut().unwrap() = 4;

        let mut flat_knots = Vec::with_capacity(n + 4);
        for (&k, &m) in knots.iter().zip(mults.iter()) {
            for _ in 0..m {
                flat_knots.push(k);
            }
        }

        let contact_order = vec![0i32; n];
        let mut poles_flat = Vec::with_capacity(2 * n);
        for uv in uvs {
            poles_flat.push(uv.x());
            poles_flat.push(uv.y());
        }
        bsplclib::interpolate(3, &flat_knots, params, &contact_order, 2, &mut poles_flat).ok()?;

        let poles: Vec<Pnt2d> = poles_flat
            .as_chunks::<2>()
            .0
            .iter()
            .map(|c| Pnt2d::new(c[0], c[1]))
            .collect();
        let bs = BSplineCurve2d::new(poles, knots, mults, 3, false).ok()?;
        Some(Arc::new(Curve2d::BSpline(bs)))
    };

    // Adaptively subdivide any span with a large angular UV turn (e.g. passing near a sphere pole)
    // or excessive 3D deviation before/after interpolation, keeping continuous unwrapping.
    let unwrap_all = |uvs: &mut [Pnt2d]| {
        for k in 1..uvs.len() {
            let prev = uvs[k - 1];
            if u_closed && u_span > 0.0 {
                let du = unwrap_periodic_delta(uvs[k].x() - prev.x(), u_span);
                uvs[k].set_x(prev.x() + du);
            }
            if v_closed && v_span > 0.0 {
                let dv = unwrap_periodic_delta(uvs[k].y() - prev.y(), v_span);
                uvs[k].set_y(prev.y() + dv);
            }
        }
    };

    const MAX_SAMPLES: usize = 513;
    let is_spindle_torus = matches!(
        &**surf,
        Surface::Torus(tor) if tor.major_radius() <= tor.minor_radius() + precision::confusion()
    );
    if !is_spindle_torus {
        // First refine sharp UV turns (near sphere poles / cone apices) so unwrapping never crosses PI in one step.
        for _ in 0..10 {
            if params.len() >= MAX_SAMPLES {
                break;
            }
            let mut next_params = Vec::with_capacity(params.len() * 2);
            let mut next_uvs = Vec::with_capacity(uvs.len() * 2);
            let mut inserted = 0usize;
            for i in 0..params.len() - 1 {
                next_params.push(params[i]);
                next_uvs.push(uvs[i]);
                let du = (uvs[i + 1].x() - uvs[i].x()).abs();
                let dv = (uvs[i + 1].y() - uvs[i].y()).abs();
                let span_dt = (params[i + 1] - params[i]).abs();
                let need_split = ((u_closed && du > 0.35) || (v_closed && dv > 0.35))
                    && span_dt > 1e-10 * dt.abs()
                    && params.len() + inserted < MAX_SAMPLES;
                if need_split {
                    let tm = 0.5 * (params[i] + params[i + 1]);
                    if let Ok(pm) = c3d.d0(tm) {
                        let hint = Pnt2d::new(
                            0.5 * (uvs[i].x() + uvs[i + 1].x()),
                            0.5 * (uvs[i].y() + uvs[i + 1].y()),
                        );
                        let uvm = project_point_on_surface_tracked(surf, &mut sas, Some(hint), &pm);
                        next_params.push(tm);
                        next_uvs.push(uvm);
                        inserted += 1;
                    }
                }
            }
            next_params.push(*params.last().unwrap());
            next_uvs.push(*uvs.last().unwrap());
            if inserted == 0 {
                break;
            }
            unwrap_all(&mut next_uvs);
            params = next_params;
            uvs = next_uvs;
        }
    }

    // For non-periodic closed surfaces, shift uniformly into [uf, ul] x [vf, vl] and clamp tiny noise.
    let normalize_non_periodic = |uvs: &mut [Pnt2d]| {
        if !u_per && u_closed && u_span > 0.0 {
            let avg_u = 0.5 * (uvs[0].x() + uvs[uvs.len() - 1].x());
            if avg_u < uf - 1e-7 || avg_u > ul + 1e-7 {
                let shift = -((avg_u - uf) / u_span).floor() * u_span;
                for uv in uvs.iter_mut() {
                    uv.set_x(uv.x() + shift);
                }
            }
            for uv in uvs.iter_mut() {
                uv.set_x(uv.x().clamp(uf, ul));
            }
        }
        if !v_per && v_closed && v_span > 0.0 {
            let avg_v = 0.5 * (uvs[0].y() + uvs[uvs.len() - 1].y());
            if avg_v < vf - 1e-7 || avg_v > vl + 1e-7 {
                let shift = -((avg_v - vf) / v_span).floor() * v_span;
                for uv in uvs.iter_mut() {
                    uv.set_y(uv.y() + shift);
                }
            }
            for uv in uvs.iter_mut() {
                uv.set_y(uv.y().clamp(vf, vl));
            }
        }
    };
    normalize_non_periodic(&mut uvs);

    let mut pc = build_interp(&params, &uvs)?;
    let mut err = pcurve_max_error_3d(surf, c3d, &pc, first, last)?;

    // Adaptive error-driven refinement if the interpolated pcurve still deviates from c3d on surf.
    if !is_spindle_torus && err > 1e-6 {
        for _ in 0..8 {
            if params.len() >= MAX_SAMPLES || err <= 1e-6 {
                break;
            }
            let mut next_params = Vec::with_capacity(params.len() * 2);
            let mut next_uvs = Vec::with_capacity(uvs.len() * 2);
            let mut inserted = 0usize;
            for i in 0..params.len() - 1 {
                next_params.push(params[i]);
                next_uvs.push(uvs[i]);
                let span_dt = (params[i + 1] - params[i]).abs();
                if span_dt <= 1e-10 * dt.abs() || params.len() + inserted >= MAX_SAMPLES {
                    continue;
                }
                let tm = 0.5 * (params[i] + params[i + 1]);
                let span_err = (|| -> Option<f64> {
                    let uv = pc.d0(tm).ok()?;
                    let ps = surf.d0(uv.x(), uv.y()).ok()?;
                    let p3 = c3d.d0(tm).ok()?;
                    Some(ps.distance(&p3))
                })()
                .unwrap_or(0.0);
                if span_err > 1e-6 {
                    if let Ok(pm) = c3d.d0(tm) {
                        let hint = Pnt2d::new(
                            0.5 * (uvs[i].x() + uvs[i + 1].x()),
                            0.5 * (uvs[i].y() + uvs[i + 1].y()),
                        );
                        let uvm = project_point_on_surface_tracked(surf, &mut sas, Some(hint), &pm);
                        next_params.push(tm);
                        next_uvs.push(uvm);
                        inserted += 1;
                    }
                }
            }
            next_params.push(*params.last().unwrap());
            next_uvs.push(*uvs.last().unwrap());
            if inserted == 0 {
                break;
            }
            unwrap_all(&mut next_uvs);
            normalize_non_periodic(&mut next_uvs);
            if let Some(cand_pc) = build_interp(&next_params, &next_uvs) {
                if let Some(cand_err) = pcurve_max_error_3d(surf, c3d, &cand_pc, first, last) {
                    params = next_params;
                    uvs = next_uvs;
                    if cand_err < err {
                        pc = cand_pc;
                        err = cand_err;
                    }
                } else {
                    break;
                }
            } else {
                break;
            }
        }
    }

    if err < 1e-3 {
        Some((pc, err))
    } else {
        None
    }
}

/// Shift a `Curve2d` by `(du, dv)` in UV space.
fn shift_pcurve(pc: &HCurve2d, du: f64, dv: f64) -> HCurve2d {
    let mut c = (**pc).clone();
    let _ = c.translate(&occt_gp::Vec2d::new(du, dv));
    Arc::new(c)
}

/// Check if a surface point at `(u, v)` is at a U-singular pole (`|dS/du| < sing_tol`),
/// such as sphere poles (`v = ±PI/2`) or cone apex (`R + v*sin(ang) = 0`).
fn is_u_singular(surf: &HSurface, u: f64, v: f64, sing_tol: f64) -> bool {
    let eff_tol = if matches!(&**surf, Surface::Sphere(_)) {
        1e-5
    } else {
        sing_tol
    };
    if let Ok(d1) = surf.d1(u, v) {
        d1.d1u.magnitude() < eff_tol
    } else {
        false
    }
}

/// Compute the UV bounding box `(u_min, u_max, v_min, v_max)` of a wire on `face_fwd`.
fn wire_uv_bounds(wire: &Wire, face_fwd: &Face) -> Option<(f64, f64, f64, f64)> {
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    let mut ex = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        let (pc_opt, f, l, _) = bt::curve_on_surface(&e, face_fwd);
        let Some(pc) = pc_opt else { continue };
        for k in 0..=4 {
            let t = f + (l - f) * (k as f64) / 4.0;
            if let Ok(p) = pc.d0(t) {
                u_min = u_min.min(p.x());
                u_max = u_max.max(p.x());
                v_min = v_min.min(p.y());
                v_max = v_max.max(p.y());
            }
        }
    }
    if u_min.is_finite() && v_min.is_finite() {
        Some((u_min, u_max, v_min, v_max))
    } else {
        None
    }
}

/// Build a degenerated horizontal UV edge at `(v_pole, u: u_start -> u_end)` attached to `vertex`.
fn make_degenerated_u_edge(
    face_fwd: &Face,
    vertex: &Vertex,
    u_start: f64,
    u_end: f64,
    v_pole: f64,
) -> Result<Edge> {
    let b = Builder;
    let e = b.make_edge_empty();
    let (u_min, u_max, orient) = if u_start <= u_end {
        (u_start, u_end, Orientation::Forward)
    } else {
        (u_end, u_start, Orientation::Reversed)
    };
    let line2d: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
        Pnt2d::new(0.0, v_pole),
        Dir2d::DX,
    )));
    b.update_edge_pcurve_face(&e, Some(line2d), face_fwd, precision::confusion())?;
    b.degenerated(&e, true)?;
    let mut vf = vertex.clone();
    vf.set_orientation(Orientation::Forward);
    let mut vr = vertex.clone();
    vr.set_orientation(Orientation::Reversed);
    b.add(e.as_shape(), vf.as_shape())?;
    b.add(e.as_shape(), vr.as_shape())?;
    b.range(&e, u_min, u_max, false)?;
    e.set_closed(true);
    Ok(e.oriented(orient))
}

/// Reorder edges of a loop into head-to-tail vertex order (`e[i].end == e[i+1].start`),
/// preferring closed edges (`v -> v`) at the current vertex before leaving it.
fn order_edges_head_to_tail(edges: &[Edge]) -> Vec<Edge> {
    let n = edges.len();
    if n <= 2 {
        return edges.to_vec();
    }
    let endpoints: Vec<(Vertex, Vertex)> = edges
        .iter()
        .map(|e| {
            let (vf, vl) = top_exp::vertices(e, false);
            if e.orientation() == Orientation::Reversed {
                (vl, vf)
            } else {
                (vf, vl)
            }
        })
        .collect();

    // If all edges share a single vertex (e.g. Torus 2-seam loop), preserve input order.
    let v0 = &endpoints[0].0;
    if !v0.is_null() && endpoints.iter().all(|(a, b)| a.is_same(v0) && b.is_same(v0)) {
        return edges.to_vec();
    }

    // Check if already head-to-tail.
    let already_ordered = (0..n).all(|i| {
        let end_i = &endpoints[i].1;
        let start_next = &endpoints[(i + 1) % n].0;
        !end_i.is_null() && !start_next.is_null() && end_i.is_same(start_next)
    });
    if already_ordered {
        return edges.to_vec();
    }

    let mut used = vec![false; n];
    let mut out = Vec::with_capacity(n);
    // Start at the first edge (preferring a closed edge or edge 0).
    let start_idx = 0usize;
    used[start_idx] = true;
    out.push(edges[start_idx].clone());
    let mut cur_v = endpoints[start_idx].1.clone();

    for _ in 1..n {
        // First look for an unused closed edge starting at cur_v.
        let mut next_idx = None;
        if !cur_v.is_null() {
            for j in 0..n {
                if !used[j]
                    && !endpoints[j].0.is_null()
                    && endpoints[j].0.is_same(&cur_v)
                    && endpoints[j].1.is_same(&cur_v)
                {
                    next_idx = Some(j);
                    break;
                }
            }
            // Otherwise look for any unused edge starting at cur_v (exact vertex identity).
            if next_idx.is_none() {
                for j in 0..n {
                    if !used[j] && !endpoints[j].0.is_null() && endpoints[j].0.is_same(&cur_v) {
                        next_idx = Some(j);
                        break;
                    }
                }
            }
            // Fallback: geometric proximity match if vertices weren't shared by TShape.
            if next_idx.is_none() {
                let p_cur = bt::pnt(&cur_v);
                let mut best_d = 1e-3;
                for j in 0..n {
                    if !used[j] && !endpoints[j].0.is_null() {
                        let d = p_cur.distance(&bt::pnt(&endpoints[j].0));
                        if d < best_d {
                            best_d = d;
                            next_idx = Some(j);
                        }
                    }
                }
            }
        }
        let chosen = next_idx.unwrap_or_else(|| (0..n).find(|&j| !used[j]).unwrap());
        used[chosen] = true;
        out.push(edges[chosen].clone());
        cur_v = endpoints[chosen].1.clone();
    }
    out
}

/// Return the oriented UV `(start, end)` of `edge` on `face_fwd`.
fn oriented_edge_uv_endpoints(edge: &Edge, face_fwd: &Face) -> Option<(Pnt2d, Pnt2d)> {
    let (pc, f, l, _) = bt::curve_on_surface(edge, face_fwd);
    let c = pc?;
    let p_f = c.d0(f).ok()?;
    let p_l = c.d0(l).ok()?;
    if edge.orientation() == Orientation::Reversed {
        Some((p_l, p_f))
    } else {
        Some((p_f, p_l))
    }
}

/// Return a UV point slightly inside `edge` (at `frac` from the oriented start toward the oriented end).
fn oriented_edge_uv_at(edge: &Edge, face_fwd: &Face, frac: f64) -> Option<Pnt2d> {
    let (pc, f, l, _) = bt::curve_on_surface(edge, face_fwd);
    let c = pc?;
    let t = if edge.orientation() == Orientation::Reversed {
        l - frac * (l - f)
    } else {
        f + frac * (l - f)
    };
    c.d0(t).ok()
}

/// Shift a non-seam edge's pcurve on `face_fwd` by `(du, dv)`.
fn shift_edge_pcurve_on_face(edge: &Edge, face_fwd: &Face, du: f64, dv: f64) {
    if du.abs() < 1e-12 && dv.abs() < 1e-12 {
        return;
    }
    let e_fwd = edge.oriented(Orientation::Forward);
    if bt::is_closed_on_face(&e_fwd, face_fwd) {
        let e_rev = edge.oriented(Orientation::Reversed);
        let (pc1, f, l, _) = bt::curve_on_surface(&e_fwd, face_fwd);
        let (pc2, _, _, _) = bt::curve_on_surface(&e_rev, face_fwd);
        if let (Some(c1), Some(c2)) = (pc1, pc2) {
            let s1 = shift_pcurve(&c1, du, dv);
            let s2 = shift_pcurve(&c2, du, dv);
            let tol = bt::tolerance_edge(&e_fwd).max(precision::confusion());
            let _ = Builder.update_edge_pcurves_face(&e_fwd, Some(s1), Some(s2), face_fwd, tol);
            let _ = Builder.range_face(&e_fwd, face_fwd, f, l);
        }
        return;
    }
    let (pc, f, l, _) = bt::curve_on_surface(&e_fwd, face_fwd);
    if let Some(c) = pc {
        let shifted = shift_pcurve(&c, du, dv);
        let tol = bt::tolerance_edge(&e_fwd).max(precision::confusion());
        let _ = Builder.update_edge_pcurve_face(&e_fwd, Some(shifted), face_fwd, tol);
        let _ = Builder.range_face(&e_fwd, face_fwd, f, l);
    }
}

/// Insert degenerated horizontal UV edges where consecutive edges in `edges` meet at a U-singular
/// pole/apex (`|dS/du| < sing_tol`) with a non-zero jump `du` in `(1e-6, u_span + 1e-3]`.
fn insert_degenerated_pole_edges(
    face_fwd: &Face,
    surf: &HSurface,
    edges: &[Edge],
    u_closed: bool,
    u_span: f64,
    sing_tol: f64,
) -> Result<Vec<Edge>> {
    let mut final_edges: Vec<Edge> = Vec::with_capacity(edges.len() + 2);
    if u_closed && u_span > 0.0 && !edges.is_empty() {
        let n = edges.len();
        for i in 0..n {
            let e_cur = &edges[i];
            let e_nxt = &edges[(i + 1) % n];
            final_edges.push(e_cur.clone());

            if let (Some((_, p1)), Some((p2, _))) = (
                oriented_edge_uv_endpoints(e_cur, face_fwd),
                oriented_edge_uv_endpoints(e_nxt, face_fwd),
            ) {
                let du = (p2.x() - p1.x()).abs();
                let dv = (p2.y() - p1.y()).abs();
                if du > 1e-6
                    && du <= u_span + 1e-3
                    && dv < 1e-3
                    && is_u_singular(surf, p1.x(), p1.y(), sing_tol)
                {
                    let shared_v = if e_cur.orientation() == Orientation::Reversed {
                        top_exp::first_vertex(e_cur, false)
                    } else {
                        top_exp::last_vertex(e_cur, false)
                    };
                    if !shared_v.is_null() {
                        let degen = make_degenerated_u_edge(
                            face_fwd,
                            &shared_v,
                            p1.x(),
                            p2.x(),
                            0.5 * (p1.y() + p2.y()),
                        )?;
                        final_edges.push(degen);
                    }
                }
            }
        }
    } else {
        final_edges.extend(edges.iter().cloned());
    }
    Ok(final_edges)
}

/// Build a wire on `face_fwd` from `edges`, attaching exact 2D pcurves (including seam pcurves
/// with proper Forward/Reversed pairing, wire-level periodic / closed-end alignment, and
/// degenerated pole/apex edges where needed to close the UV loop).
fn build_wire_and_pcurves(
    face_fwd: &Face,
    surf: &HSurface,
    raw_edges: &[Edge],
    sing_tol: f64,
) -> Result<Wire> {
    let ordered = order_edges_head_to_tail(raw_edges);
    let edges = ordered.as_slice();
    let is_plane = matches!(&**surf, Surface::Plane(_));
    let (uf, ul, vf, vl) = surf.bounds();
    let u_per = surf.is_u_periodic();
    let v_per = surf.is_v_periodic();
    let u_closed = is_u_seam_closed(surf);
    let v_closed = is_v_seam_closed(surf);
    let u_span = if u_closed && uf.is_finite() && ul.is_finite() {
        ul - uf
    } else {
        0.0
    };
    let v_span = if v_closed && vf.is_finite() && vl.is_finite() {
        vl - vf
    } else {
        0.0
    };

    // Count occurrences of each edge TShape in this wire to detect seam and hairpin/slit edges.
    // A hairpin/slit edge has two adjacent opposite-orientation occurrences of the same open edge
    // (`v1 != v2`, turning vertex not at a U-singular pole) in a wire with >2 edges: it goes out
    // and retracts along the SAME UV curve (stored as a closed pcurve pair `(pc, pc)` with zero
    // period shift, rather than shifted by `2*PI`).
    let mut counts: HashMap<usize, usize> = HashMap::new();
    for e in edges {
        *counts.entry(e.tshape_addr()).or_insert(0) += 1;
    }
    let mut hairpin_addrs: HashSet<usize> = HashSet::new();
    if edges.len() > 2 {
        let n_e = edges.len();
        for i in 0..n_e {
            let e1 = &edges[i];
            let e2 = &edges[(i + 1) % n_e];
            if e1.tshape_addr() == e2.tshape_addr()
                && e1.orientation() != e2.orientation()
                && counts.get(&e1.tshape_addr()).copied().unwrap_or(0) == 2
            {
                let (v1, v2) = top_exp::vertices(e1, false);
                let v_turn = top_exp::last_vertex(e1, true);
                if !v1.is_null() && !v2.is_null() && !v1.is_same(v2.as_shape()) {
                    let turn_is_singular = if !v_turn.is_null() && u_closed {
                        let p_turn = bt::pnt(&v_turn);
                        let mut sas_tmp = None;
                        let uv_t = project_point_on_surface_tracked(surf, &mut sas_tmp, None, &p_turn);
                        is_u_singular(surf, uv_t.x(), uv_t.y(), sing_tol)
                    } else {
                        false
                    };
                    if !turn_is_singular {
                        hairpin_addrs.insert(e1.tshape_addr());
                    }
                }
            }
        }
    }
    let has_seams = counts
        .iter()
        .any(|(addr, &c)| c >= 2 && !hairpin_addrs.contains(addr));

    if !is_plane {
        let mut sfe = ShapeFixEdge::new();

        // Pass 1: attach pcurves to all non-seam edges first.
        for e in edges {
            let addr = e.tshape_addr();
            if counts.get(&addr).copied().unwrap_or(0) >= 2 {
                continue;
            }
            let e_fwd = e.oriented(Orientation::Forward);
            let has_stored = bt::curve_on_surface(&e_fwd, face_fwd).3;
            if !has_stored {
                let (c3d_opt, _, first, last) = bt::curve(&e_fwd);
                if let Some(c3d) = c3d_opt {
                    if let Some(mut pc) =
                        try_analytic_iso_pcurve(surf, &c3d, first, last, u_closed, v_closed)
                    {
                        let mid = pc.d0(0.5 * (first + last)).unwrap_or(Pnt2d::new(0.0, 0.0));
                        // Normalize strictly outside [uf, ul] using floor() (not round() at 0.5,
                        // which erroneously shifted u=0 to 2*PI — OCCT #1841 / #1861).
                        if u_per && u_span > 0.0 && (mid.x() < uf - 1e-9 || mid.x() > ul + 1e-9) {
                            let k = ((mid.x() - uf) / u_span).floor();
                            if k != 0.0 {
                                pc = shift_pcurve(&pc, -k * u_span, 0.0);
                            }
                        }
                        if v_per && v_span > 0.0 && (mid.y() < vf - 1e-9 || mid.y() > vl + 1e-9) {
                            let k = ((mid.y() - vf) / v_span).floor();
                            if k != 0.0 {
                                pc = shift_pcurve(&pc, 0.0, -k * v_span);
                            }
                        }
                        let _ = Builder.update_edge_pcurve_face(
                            &e_fwd,
                            Some(pc),
                            face_fwd,
                            precision::confusion(),
                        );
                        let _ = Builder.range_face(&e_fwd, face_fwd, first, last);
                    } else {
                        sfe.fix_add_pcurve_face(&e_fwd, face_fwd, false, precision::confusion());
                        let existing_err = {
                            let (pc_opt, pf, pl, _) = bt::curve_on_surface(&e_fwd, face_fwd);
                            pc_opt.and_then(|pc| {
                                if (pf - first).abs() < 1e-6 && (pl - last).abs() < 1e-6 {
                                    pcurve_max_error_3d(surf, &c3d, &pc, first, last)
                                } else {
                                    None
                                }
                            })
                        };
                        let cur_tol = bt::tolerance_edge(&e_fwd).max(precision::confusion());
                        if existing_err.is_none_or(|err| err > cur_tol) {
                            if let Some((pc, err)) = project_same_parameter_pcurve(
                                surf, &c3d, first, last, u_closed, v_closed,
                            ) {
                                if existing_err.is_none_or(|e0| err < e0) {
                                    let tol = cur_tol.max(err * 1.1 + 1e-7);
                                    let _ = Builder.update_edge_pcurve_face(
                                        &e_fwd,
                                        Some(pc),
                                        face_fwd,
                                        tol,
                                    );
                                    let _ = Builder.range_face(&e_fwd, face_fwd, first, last);
                                }
                            }
                            sfe.fix_same_parameter_face(&e_fwd, face_fwd, 0.0);
                        }
                    }
                }
            }
        }

        // Pass 2: attach paired seam pcurves (supporting BOTH periodic surfaces and non-periodic
        // B-spline surfaces whose boundary curves coincide in 3D — OCCT #1908).
        let mut handled_seams: HashSet<usize> = HashSet::new();
        let n_edges = edges.len();
        for (idx, e) in edges.iter().enumerate() {
            let addr = e.tshape_addr();
            if counts.get(&addr).copied().unwrap_or(0) < 2 || !handled_seams.insert(addr) {
                continue;
            }
            let e_fwd = e.oriented(Orientation::Forward);
            // If exact paired seam pcurves were already attached (e.g. diagonal seam edge),
            // preserve them directly.
            let (pc_f_opt, _, _, is_closed_pcurve) = bt::curve_on_surface(&e_fwd, face_fwd);
            if is_closed_pcurve && pc_f_opt.is_some() {
                continue;
            }
            let (c3d_opt, _, first, last) = bt::curve(&e_fwd);
            let Some(c3d) = c3d_opt else { continue };
            let base_pc = try_analytic_iso_pcurve(surf, &c3d, first, last, u_closed, v_closed)
                .or_else(|| {
                    sfe.projector_mut()
                        .init_surface(surf.clone(), precision::confusion());
                    sfe.projector_mut().perform(&c3d, first, last, -1.0, -1.0)
                });
            let Some(mut pc_low) = base_pc else { continue };

            let p_mid = pc_low
                .d0(0.5 * (first + last))
                .unwrap_or(Pnt2d::new(0.0, 0.0));
            let p_a = pc_low.d0(first).unwrap_or(p_mid);
            let p_b = pc_low.d0(last).unwrap_or(p_mid);
            let du = (p_b.x() - p_a.x()).abs();
            let dv = (p_b.y() - p_a.y()).abs();
            let shift_in_u = u_closed && u_span > 0.0 && (!v_closed || v_span <= 0.0 || dv >= du);

            let (mut pc1, mut pc2) = if hairpin_addrs.contains(&addr) {
                (pc_low.clone(), pc_low)
            } else if shift_in_u {
                let k = ((uf - p_mid.x()) / u_span).round();
                if k != 0.0 {
                    pc_low = shift_pcurve(&pc_low, k * u_span, 0.0);
                }
                let cur_u = pc_low.d0(0.5 * (first + last)).map_or(uf, |p| p.x());
                if cur_u > uf + 0.5 * u_span {
                    pc_low = shift_pcurve(&pc_low, -u_span, 0.0);
                }
                let pc_high = shift_pcurve(&pc_low, u_span, 0.0);
                if p_b.y() >= p_a.y() {
                    (pc_high, pc_low)
                } else {
                    (pc_low, pc_high)
                }
            } else if v_closed && v_span > 0.0 {
                let k = ((vf - p_mid.y()) / v_span).round();
                if k != 0.0 {
                    pc_low = shift_pcurve(&pc_low, 0.0, k * v_span);
                }
                let cur_v = pc_low.d0(0.5 * (first + last)).map_or(vf, |p| p.y());
                if cur_v > vf + 0.5 * v_span {
                    pc_low = shift_pcurve(&pc_low, 0.0, -v_span);
                }
                let pc_high = shift_pcurve(&pc_low, 0.0, v_span);
                if p_b.x() >= p_a.x() {
                    (pc_low, pc_high)
                } else {
                    (pc_high, pc_low)
                }
            } else {
                (pc_low.clone(), pc_low)
            };

            // Check continuity with neighboring non-seam edges (previous or next in the wire).
            let prev_e = &edges[(idx + n_edges - 1) % n_edges];
            let next_e = &edges[(idx + 1) % n_edges];
            let desired_match_error = |c_fwd: &HCurve2d, c_rev: &HCurve2d| -> Option<f64> {
                let c_this = if e.orientation() == Orientation::Reversed {
                    c_rev
                } else {
                    c_fwd
                };
                let (this_start, this_end) = if e.orientation() == Orientation::Reversed {
                    (c_this.d0(last).ok()?, c_this.d0(first).ok()?)
                } else {
                    (c_this.d0(first).ok()?, c_this.d0(last).ok()?)
                };
                let mut err = 0.0;
                let mut matched = false;
                if counts.get(&prev_e.tshape_addr()).copied().unwrap_or(0) == 1 {
                    if let Some((_, prev_end)) = oriented_edge_uv_endpoints(prev_e, face_fwd) {
                        err += prev_end.distance(&this_start);
                        matched = true;
                    }
                }
                if counts.get(&next_e.tshape_addr()).copied().unwrap_or(0) == 1 {
                    if let Some((next_start, _)) = oriented_edge_uv_endpoints(next_e, face_fwd) {
                        err += this_end.distance(&next_start);
                        matched = true;
                    }
                }
                if matched { Some(err) } else { None }
            };
            if let (Some(e_keep), Some(e_swap)) =
                (desired_match_error(&pc1, &pc2), desired_match_error(&pc2, &pc1))
            {
                if e_swap + 1e-6 < e_keep {
                    std::mem::swap(&mut pc1, &mut pc2);
                }
            }

            let _ = Builder.update_edge_pcurves_face(
                &e_fwd,
                Some(pc1),
                Some(pc2),
                face_fwd,
                precision::confusion(),
            );
            let _ = Builder.range_face(&e_fwd, face_fwd, first, last);
        }

        // Pass 3A: For non-periodic surfaces whose boundary ends coincide in 3D (OCCT #1908),
        // snap any non-seam edge lying along u=uf / u=ul (or v=vf / v=vl) to the end that
        // matches its neighboring edges in UV space.
        let n_edges = edges.len();
        if n_edges >= 2 && ((!u_per && u_closed && u_span > 0.0) || (!v_per && v_closed && v_span > 0.0))
        {
            for i in 0..n_edges {
                let e = &edges[i];
                if counts.get(&e.tshape_addr()).copied().unwrap_or(0) >= 2 {
                    continue;
                }
                let Some((s_uv, e_uv)) = oriented_edge_uv_endpoints(e, face_fwd) else {
                    continue;
                };
                let m_uv = oriented_edge_uv_at(e, face_fwd, 0.5).unwrap_or(s_uv);
                let prev_e = &edges[(i + n_edges - 1) % n_edges];
                let next_e = &edges[(i + 1) % n_edges];
                let prev_end = oriented_edge_uv_endpoints(prev_e, face_fwd).map(|(_, p)| p);
                let next_start = oriented_edge_uv_endpoints(next_e, face_fwd).map(|(p, _)| p);

                let neighbor_gap = |du: f64, dv: f64| -> f64 {
                    let s2 = Pnt2d::new(s_uv.x() + du, s_uv.y() + dv);
                    let e2 = Pnt2d::new(e_uv.x() + du, e_uv.y() + dv);
                    let mut g = 0.0;
                    if let Some(pe) = prev_end {
                        g += pe.distance(&s2);
                    }
                    if let Some(ns) = next_start {
                        g += e2.distance(&ns);
                    }
                    g
                };

                if !u_per && u_closed && u_span > 0.0 {
                    let tol_u = 1e-3 * u_span;
                    let on_uf = (s_uv.x() - uf).abs() < tol_u
                        && (m_uv.x() - uf).abs() < tol_u
                        && (e_uv.x() - uf).abs() < tol_u;
                    let on_ul = (s_uv.x() - ul).abs() < tol_u
                        && (m_uv.x() - ul).abs() < tol_u
                        && (e_uv.x() - ul).abs() < tol_u;
                    let cand_du = if on_uf {
                        Some(u_span)
                    } else if on_ul {
                        Some(-u_span)
                    } else {
                        None
                    };
                    if let Some(du) = cand_du {
                        let g0 = neighbor_gap(0.0, 0.0);
                        let g1 = neighbor_gap(du, 0.0);
                        if g1 + 0.25 * u_span < g0 {
                            shift_edge_pcurve_on_face(e, face_fwd, du, 0.0);
                        }
                    }
                }
                if !v_per && v_closed && v_span > 0.0 {
                    let tol_v = 1e-3 * v_span;
                    let on_vf = (s_uv.y() - vf).abs() < tol_v
                        && (m_uv.y() - vf).abs() < tol_v
                        && (e_uv.y() - vf).abs() < tol_v;
                    let on_vl = (s_uv.y() - vl).abs() < tol_v
                        && (m_uv.y() - vl).abs() < tol_v
                        && (e_uv.y() - vl).abs() < tol_v;
                    let cand_dv = if on_vf {
                        Some(v_span)
                    } else if on_vl {
                        Some(-v_span)
                    } else {
                        None
                    };
                    if let Some(dv) = cand_dv {
                        let g0 = neighbor_gap(0.0, 0.0);
                        let g1 = neighbor_gap(0.0, dv);
                        if g1 + 0.25 * v_span < g0 {
                            shift_edge_pcurve_on_face(e, face_fwd, 0.0, dv);
                        }
                    }
                }
            }
        }

        // Pass 3B: Chain non-seam edges continuously around periodic surfaces (OCCT #1841 & #1861),
        // including exact CCW orientation resolution across U-singular poles (spheres / cones).
        let chain_periodic = || {
            if n_edges >= 2 && (u_per || v_per) {
                // Anchor at a seam edge if present; otherwise at edge 0.
                let anchor = edges
                    .iter()
                    .position(|e| counts.get(&e.tshape_addr()).copied().unwrap_or(0) >= 2)
                    .unwrap_or(0);

                // On doubly-periodic surfaces (tori) with BOTH U-seams and V-seams, allow shifting
                // a seam edge's paired pcurves together by full periods in U/V so all seams and
                // non-seam chains meet continuously in UV space.
                let mut shifted_seams: HashSet<usize> = HashSet::new();
                if counts.get(&edges[anchor].tshape_addr()).copied().unwrap_or(0) >= 2 {
                    shifted_seams.insert(edges[anchor].tshape_addr());
                }

                for step in 0..(n_edges - 1) {
                    let prev_idx = (anchor + step) % n_edges;
                    let cur_idx = (anchor + step + 1) % n_edges;
                    let prev_e = &edges[prev_idx];
                    let cur_e = &edges[cur_idx];
                    let cur_is_seam = counts.get(&cur_e.tshape_addr()).copied().unwrap_or(0) >= 2
                        && !hairpin_addrs.contains(&cur_e.tshape_addr());
                    if cur_is_seam {
                        if !(u_per && v_per) || !shifted_seams.insert(cur_e.tshape_addr()) {
                            continue;
                        }
                        if let (Some((_, prev_end)), Some((cur_start, _))) = (
                            oriented_edge_uv_endpoints(prev_e, face_fwd),
                            oriented_edge_uv_endpoints(cur_e, face_fwd),
                        ) {
                            let shift_u = if u_span > 0.0 {
                                ((prev_end.x() - cur_start.x()) / u_span).round() * u_span
                            } else {
                                0.0
                            };
                            let shift_v = if v_span > 0.0 {
                                ((prev_end.y() - cur_start.y()) / v_span).round() * v_span
                            } else {
                                0.0
                            };
                            shift_edge_pcurve_on_face(cur_e, face_fwd, shift_u, shift_v);
                        }
                        continue;
                    }
                    let (Some((_, prev_end)), Some((cur_start, _))) = (
                        oriented_edge_uv_endpoints(prev_e, face_fwd),
                        oriented_edge_uv_endpoints(cur_e, face_fwd),
                    ) else {
                        continue;
                    };

                    let shift_u = if u_per && u_span > 0.0 {
                        if is_u_singular(surf, prev_end.x(), prev_end.y(), sing_tol) {
                            // At a U-singular pole (e.g. sphere north/south pole, cone apex),
                            // CCW boundary traversal moves LEFT (decreasing U) when approaching the
                            // pole from below (v increasing), and RIGHT (increasing U) when approaching
                            // from above (v decreasing). However, if `cur_e` itself already traverses
                            // the pole iso-curve (v == v_pole, e.g. a degenerate torus fillet corner),
                            // simply snap cur_start.x() to prev_end.x() without inserting a 2*PI jump!
                            let prev_in =
                                oriented_edge_uv_at(prev_e, face_fwd, 0.9).unwrap_or(prev_end);
                            let cur_in =
                                oriented_edge_uv_at(cur_e, face_fwd, 0.1).unwrap_or(cur_start);
                            let v_pole = prev_end.y();
                            let cur_stays_on_pole = (cur_in.y() - v_pole).abs() < 1e-5;
                            let du_mod = unwrap_periodic_delta(cur_start.x() - prev_end.x(), u_span);
                            if cur_stays_on_pole {
                                ((prev_end.x() - cur_start.x()) / u_span).round() * u_span
                            } else if prev_in.y() < v_pole - 1e-7 {
                                // Approaching pole from below -> move LEFT: target du in (-u_span, 0).
                                if du_mod.abs() < 1e-5 {
                                    let du_in =
                                        unwrap_periodic_delta(cur_in.x() - prev_in.x(), u_span);
                                    if du_in.abs() < 1e-3 {
                                        ((prev_end.x() - cur_start.x()) / u_span).round() * u_span
                                    } else {
                                        let mut du = cur_start.x() - prev_end.x();
                                        while du >= -1e-9 {
                                            du -= u_span;
                                        }
                                        while du < -u_span - 1e-9 {
                                            du += u_span;
                                        }
                                        (prev_end.x() + du) - cur_start.x()
                                    }
                                } else {
                                    let mut du = cur_start.x() - prev_end.x();
                                    while du >= -1e-9 {
                                        du -= u_span;
                                    }
                                    while du < -u_span - 1e-9 {
                                        du += u_span;
                                    }
                                    (prev_end.x() + du) - cur_start.x()
                                }
                            } else if prev_in.y() > v_pole + 1e-7 {
                                // Approaching pole from above -> move RIGHT: target du in (0, u_span).
                                if du_mod.abs() < 1e-5 {
                                    let du_in =
                                        unwrap_periodic_delta(cur_in.x() - prev_in.x(), u_span);
                                    if du_in.abs() < 1e-3 {
                                        ((prev_end.x() - cur_start.x()) / u_span).round() * u_span
                                    } else {
                                        let mut du = cur_start.x() - prev_end.x();
                                        while du <= 1e-9 {
                                            du += u_span;
                                        }
                                        while du > u_span + 1e-9 {
                                            du -= u_span;
                                        }
                                        (prev_end.x() + du) - cur_start.x()
                                    }
                                } else {
                                    let mut du = cur_start.x() - prev_end.x();
                                    while du <= 1e-9 {
                                        du += u_span;
                                    }
                                    while du > u_span + 1e-9 {
                                        du -= u_span;
                                    }
                                    (prev_end.x() + du) - cur_start.x()
                                }
                            } else {
                                ((prev_end.x() - cur_start.x()) / u_span).round() * u_span
                            }
                        } else {
                            ((prev_end.x() - cur_start.x()) / u_span).round() * u_span
                        }
                    } else {
                        0.0
                    };

                    let shift_v = if v_per && v_span > 0.0 {
                        ((prev_end.y() - cur_start.y()) / v_span).round() * v_span
                    } else {
                        0.0
                    };

                    shift_edge_pcurve_on_face(cur_e, face_fwd, shift_u, shift_v);
                }
            }
        };

        chain_periodic();

        // If the wire has no seam edges, normalize the entire closed UV loop uniformly into
        // the principal domain [uf, ul] x [vf, vl] when its midpoint falls outside.
        if n_edges >= 2 && (u_per || v_per) && !has_seams {
            let mut u_min = f64::INFINITY;
            let mut u_max = f64::NEG_INFINITY;
            let mut v_min = f64::INFINITY;
            let mut v_max = f64::NEG_INFINITY;
            for e in edges {
                if let Some((s, t)) = oriented_edge_uv_endpoints(e, face_fwd) {
                    u_min = u_min.min(s.x()).min(t.x());
                    u_max = u_max.max(s.x()).max(t.x());
                    v_min = v_min.min(s.y()).min(t.y());
                    v_max = v_max.max(s.y()).max(t.y());
                }
            }
            if u_min.is_finite() && v_min.is_finite() {
                let u_mid = 0.5 * (u_min + u_max);
                let v_mid = 0.5 * (v_min + v_max);
                let du_all = if u_per && u_span > 0.0 && (u_mid < uf - 1e-9 || u_mid > ul + 1e-9) {
                    -((u_mid - uf) / u_span).floor() * u_span
                } else {
                    0.0
                };
                let dv_all = if v_per && v_span > 0.0 && (v_mid < vf - 1e-9 || v_mid > vl + 1e-9) {
                    -((v_mid - vf) / v_span).floor() * v_span
                } else {
                    0.0
                };
                if du_all.abs() > 1e-9 || dv_all.abs() > 1e-9 {
                    for e in edges {
                        shift_edge_pcurve_on_face(e, face_fwd, du_all, dv_all);
                    }
                }
            }
        }
    }

    // Insert degenerated pole/apex edges where two consecutive edges meet at a U-singular point
    // with a non-zero jump in U (sphere north/south poles, partial lunes, cone apex).
    let mut final_edges = if !is_plane {
        insert_degenerated_pole_edges(face_fwd, surf, edges, u_closed, u_span, sing_tol)?
    } else {
        edges.to_vec()
    };

    let mut wire = Builder.make_wire();
    for e in &final_edges {
        Builder.add(wire.as_shape(), e.as_shape())?;
    }
    wire.set_closed(true);

    // Sanity-check seam pcurve pairing: if a wire with seams has negative TotCross2D or a periodic
    // UV jump at a seam, swap seam pcurve1/pcurve2, re-chain periodic non-seam edges to match the
    // swapped seam, and rebuild degenerated pole edges so the UV loop is closed and CCW.
    if !is_plane && has_seams {
        let max_uv_gap = |es: &[Edge]| -> f64 {
            let mut g = 0.0f64;
            let n = es.len();
            for i in 0..n {
                if let (Some((_, p1)), Some((p2, _))) = (
                    oriented_edge_uv_endpoints(&es[i], face_fwd),
                    oriented_edge_uv_endpoints(&es[(i + 1) % n], face_fwd),
                ) {
                    g = g.max(p1.distance(&p2));
                }
            }
            g
        };
        let (wd, _) = WireData::from_wire(&wire, true, true);
        let cross = tot_cross_2d(&wd, face_fwd);
        let gap_before = max_uv_gap(&final_edges);
        let periodic_jump = (u_per && u_span > 0.0 && gap_before > 0.5 * u_span)
            || (v_per && v_span > 0.0 && gap_before > 0.5 * v_span);
        if (cross < -1e-6 && gap_before > 1e-2) || periodic_jump {
            let swap_seams = || {
                let mut swapped = HashSet::new();
                for e in edges {
                    let addr = e.tshape_addr();
                    if counts.get(&addr).copied().unwrap_or(0) >= 2 && swapped.insert(addr) {
                        let e_fwd = e.oriented(Orientation::Forward);
                        let e_rev = e.oriented(Orientation::Reversed);
                        let (pc1, f, l, _) = bt::curve_on_surface(&e_fwd, face_fwd);
                        let (pc2, _, _, _) = bt::curve_on_surface(&e_rev, face_fwd);
                        if let (Some(c1), Some(c2)) = (pc1, pc2) {
                            let _ = Builder.update_edge_pcurves_face(
                                &e_fwd,
                                Some(c2),
                                Some(c1),
                                face_fwd,
                                precision::confusion(),
                            );
                            let _ = Builder.range_face(&e_fwd, face_fwd, f, l);
                        }
                    }
                }
            };
            swap_seams();
            if edges.len() >= 2 && (u_per || v_per) {
                let anchor = edges
                    .iter()
                    .position(|e| counts.get(&e.tshape_addr()).copied().unwrap_or(0) >= 2)
                    .unwrap_or(0);
                for step in 0..(edges.len() - 1) {
                    let prev_e = &edges[(anchor + step) % edges.len()];
                    let cur_e = &edges[(anchor + step + 1) % edges.len()];
                    if counts.get(&cur_e.tshape_addr()).copied().unwrap_or(0) >= 2 {
                        continue;
                    }
                    if let (Some((_, prev_end)), Some((cur_start, _))) = (
                        oriented_edge_uv_endpoints(prev_e, face_fwd),
                        oriented_edge_uv_endpoints(cur_e, face_fwd),
                    ) {
                        let su = if u_per && u_span > 0.0 {
                            ((prev_end.x() - cur_start.x()) / u_span).round() * u_span
                        } else {
                            0.0
                        };
                        let sv = if v_per && v_span > 0.0 {
                            ((prev_end.y() - cur_start.y()) / v_span).round() * v_span
                        } else {
                            0.0
                        };
                        shift_edge_pcurve_on_face(cur_e, face_fwd, su, sv);
                    }
                }
            }
            final_edges =
                insert_degenerated_pole_edges(face_fwd, surf, edges, u_closed, u_span, sing_tol)?;
            wire = Builder.make_wire();
            for e in &final_edges {
                Builder.add(wire.as_shape(), e.as_shape())?;
            }
            wire.set_closed(true);
        }
    }

    // Insert degenerated edges where a non-planar patch boundary collapses to a single 3D point
    // (covers both U- and V-singular sides of open B-spline patches, not just U-closed surfaces).
    if !is_plane {
        let mut sfw = occt_shapefix::wire::ShapeFixWire::from_wire_face(
            &wire,
            face_fwd,
            precision::confusion(),
        );
        if sfw.fix_degenerated() {
            wire = sfw.wire();
            wire.set_closed(true);
        }
    }

    // Sync vertex tolerances with 2D pcurve endpoints on `surf` (matching ShapeFix_Edge::FixVertexTolerance):
    // small UV projection mismatches at consecutive edges on curved surfaces (e.g. a 6e-7 rad gap on a
    // torus) must be covered by the shared vertex's tolerance so BRepCheck_Wire::closed2d passes.
    if !is_plane {
        let mut w_edges = Vec::new();
        let mut ex = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            w_edges.push(Edge::from_shape_unchecked(ex.current().clone()));
            ex.next();
        }
        let m = w_edges.len();
        for i in 0..m {
            let e_cur = &w_edges[i];
            let e_nxt = &w_edges[(i + 1) % m];
            let v_shared = top_exp::last_vertex(e_cur, true);
            if v_shared.is_null() {
                continue;
            }
            let vp = bt::pnt(&v_shared);
            let mut max_d = 0.0f64;
            if let Some((_, p_end)) = oriented_edge_uv_endpoints(e_cur, face_fwd) {
                if let Ok(q1) = surf.d0(p_end.x(), p_end.y()) {
                    max_d = max_d.max(q1.distance(&vp));
                    if let Some((p_start, _)) = oriented_edge_uv_endpoints(e_nxt, face_fwd) {
                        if let Ok(q2) = surf.d0(p_start.x(), p_start.y()) {
                            max_d = max_d.max(q2.distance(&vp));
                            max_d = max_d.max(q1.distance(&q2));
                        }
                    }
                }
            }
            if max_d > bt::tolerance_vertex(&v_shared) && max_d < 1e-2 {
                let _ = Builder.update_vertex_tol(&v_shared, max_d * 1.1 + 1e-7);
            }
        }
    }

    Ok(wire)
}

/// Re-orient a `SphericalSurface` bounded by a single circle edge so that its `+Z` axis aligns
/// with the circle's axis pointing into the face interior. This eliminates pole crossings (e.g.
/// a great circle through both poles) and turns the rim into an exact iso-V circle enclosing
/// only the north pole `+Z`.
fn reorient_sphere_for_circle_cap(
    sph: &SphericalSurface,
    edge: &Edge,
    existing_pole: Option<&Vertex>,
) -> Option<(SphericalSurface, Vertex)> {
    let (c3d_opt, _, first, last) = bt::curve(edge);
    let c3d = c3d_opt?;
    let Curve::Circle(circ) = c3d.as_ref() else {
        return None;
    };
    if (last - first).abs() < 2.0 * PI - 1e-4 {
        return None;
    }
    let center = *sph.location();
    let radius = sph.radius();
    let d1 = c3d.d1(first).ok()?;
    let p0 = d1.p;
    let mut tang = d1.d1;
    if edge.orientation() == Orientation::Reversed {
        tang = tang.reversed();
    }
    let radial = Vec3::from_points(&center, &p0);
    let inward = radial.crossed(&tang);
    let circ_axis = Vec3::from_dir(circ.axis().direction());
    let z_dir = if let Some(vp) = existing_pole {
        let vp_vec = Vec3::from_points(&center, &bt::pnt(vp));
        if vp_vec.dot(&circ_axis) >= 0.0 {
            *circ.axis().direction()
        } else {
            circ.axis().direction().reversed()
        }
    } else if inward.dot(&circ_axis) >= 0.0 {
        *circ.axis().direction()
    } else {
        circ.axis().direction().reversed()
    };

    // Only re-orient if the current Z axis is not already aligned with z_dir (or if circle crosses a pole).
    let cur_z = sph.position().direction();
    let aligned = cur_z.dot(&z_dir) > 1.0 - 1e-9;
    let new_sph = if aligned {
        sph.clone()
    } else {
        let mut x_vec = Vec3::from_points(&circ.location(), &p0);
        if x_vec.magnitude() < 1e-9 {
            x_vec = Vec3::from_dir(circ.position().x_direction());
        }
        let x_dir = Dir::from_vec(x_vec).ok()?;
        let ax3 = Ax3::new(center, z_dir, x_dir).ok()?;
        SphericalSurface::new(ax3, radius).ok()?
    };
    let pole_pnt = Pnt::new(
        center.x() + radius * z_dir.x(),
        center.y() + radius * z_dir.y(),
        center.z() + radius * z_dir.z(),
    );
    let v_pole = existing_pole
        .cloned()
        .unwrap_or_else(|| Builder.make_vertex(&pole_pnt, precision::confusion()));
    Some((new_sph, v_pole))
}

/// Estimate how many full periods (`+1`, `-1`, or `0`) a closed 3D edge loop wraps around the
/// U (`in_u == true`) or V (`in_u == false`) periodic parameter of `surf`.
fn loop_wraps_period(surf: &HSurface, raw_edges: &[Edge], in_u: bool) -> f64 {
    let (uf, ul, vf, vl) = surf.bounds();
    let span = if in_u { ul - uf } else { vl - vf };
    if !span.is_finite() || span <= 1e-9 {
        return 0.0;
    }
    let edges = order_edges_head_to_tail(raw_edges);
    let mut total_delta = 0.0;
    for e in &edges {
        let (c3d_opt, _, first, last) = bt::curve(e);
        let Some(c3d) = c3d_opt else { continue };
        let rev = e.orientation() == Orientation::Reversed;
        let samples = 16usize;
        let mut prev_p: Option<f64> = None;
        for k in 0..=samples {
            let frac = k as f64 / samples as f64;
            let t = if rev {
                last - frac * (last - first)
            } else {
                first + frac * (last - first)
            };
            let Ok(pt) = c3d.d0(t) else { continue };
            let uv = project_point_on_surface(surf, &pt);
            let cur = if in_u { uv.x() } else { uv.y() };
            if let Some(p) = prev_p {
                total_delta += unwrap_periodic_delta(cur - p, span);
            }
            prev_p = Some(cur);
        }
    }
    total_delta / span
}

/// Build a seam edge from `v1` at `(u1, v1_uv)` to `v2` at `(u2, v2_uv)` on `surf`, attaching
/// paired seam pcurves `(pc_fwd, pc_rev)` on `face_fwd` separated by `period_shift` in U or V.
#[allow(clippy::too_many_arguments)]
fn make_seam_edge_between(
    face_fwd: &Face,
    surf: &HSurface,
    v1: &Vertex,
    v2: &Vertex,
    uv1: Pnt2d,
    uv2: Pnt2d,
    shift_in_u: bool,
    span: f64,
    pos_wire_uv_end_is_high: bool,
) -> Option<Edge> {
    let du = uv2.x() - uv1.x();
    let dv = uv2.y() - uv1.y();
    let len2d = du.hypot(dv);
    if len2d <= 1e-9 {
        return None;
    }

    let p1 = bt::pnt(v1);
    let p2 = bt::pnt(v2);

    // Fast exact analytic iso-curve path when the seam runs straight along U or V.
    if shift_in_u && du.abs() <= 1e-3 {
        let iso: HCurve = Arc::new(surf.u_iso(uv1.x()).ok()?);
        let (p_start, p_end) = if surf.is_v_periodic() {
            (uv1.y(), uv2.y())
        } else {
            (
                project_point_on_curve(&p1, &iso).ok()?,
                project_point_on_curve(&p2, &iso).ok()?,
            )
        };
        let (seam_curve, t0, t1, pc_dir) = if p_end >= p_start {
            (iso, p_start, p_end, Dir2d::DY)
        } else {
            let rev: HCurve = Arc::new(iso.reversed());
            let rs = rev.reversed_parameter(p_start);
            let re = rev.reversed_parameter(p_end);
            (rev, rs, re, Dir2d::DY.reversed())
        };
        let me = MakeEdge::curve_vertices_params(&seam_curve, v1, v2, t0, t1).ok()?;
        if me.is_done() {
            let edge = me.edge().ok()?.clone();
            // Attach exact paired seam pcurves anchored at uv1 -> uv2.
            let origin_y = if p_end >= p_start {
                uv1.y() - t0
            } else {
                uv1.y() + t0
            };
            let pc_low: HCurve2d =
                Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(uv1.x(), origin_y), pc_dir)));
            let pc_high = shift_pcurve(&pc_low, span, 0.0);
            let (pc1, pc2) = if pos_wire_uv_end_is_high {
                (pc_high, pc_low)
            } else {
                (pc_low, pc_high)
            };
            let _ = Builder.update_edge_pcurves_face(
                &edge,
                Some(pc1),
                Some(pc2),
                face_fwd,
                precision::confusion(),
            );
            let _ = Builder.range_face(&edge, face_fwd, t0, t1);
            return Some(edge);
        }
    } else if !shift_in_u && dv.abs() <= 1e-3 {
        let iso: HCurve = Arc::new(surf.v_iso(uv1.y()).ok()?);
        let (p_start, p_end) = if surf.is_u_periodic() {
            (uv1.x(), uv2.x())
        } else {
            (
                project_point_on_curve(&p1, &iso).ok()?,
                project_point_on_curve(&p2, &iso).ok()?,
            )
        };
        let (seam_curve, t0, t1, pc_dir) = if p_end >= p_start {
            (iso, p_start, p_end, Dir2d::DX)
        } else {
            let rev: HCurve = Arc::new(iso.reversed());
            let rs = rev.reversed_parameter(p_start);
            let re = rev.reversed_parameter(p_end);
            (rev, rs, re, Dir2d::DX.reversed())
        };
        let me = MakeEdge::curve_vertices_params(&seam_curve, v1, v2, t0, t1).ok()?;
        if me.is_done() {
            let edge = me.edge().ok()?.clone();
            let origin_x = if p_end >= p_start {
                uv1.x() - t0
            } else {
                uv1.x() + t0
            };
            let pc_low: HCurve2d =
                Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(origin_x, uv1.y()), pc_dir)));
            let pc_high = shift_pcurve(&pc_low, 0.0, span);
            let (pc1, pc2) = if pos_wire_uv_end_is_high {
                (pc_high, pc_low)
            } else {
                (pc_low, pc_high)
            };
            let _ = Builder.update_edge_pcurves_face(
                &edge,
                Some(pc1),
                Some(pc2),
                face_fwd,
                precision::confusion(),
            );
            let _ = Builder.range_face(&edge, face_fwd, t0, t1);
            return Some(edge);
        }
    }

    // General diagonal UV seam: straight line in UV space from uv1 to uv2, with a smooth cubic
    // 3D B-spline curve interpolated from S(uv(t)) parameterized identically on [0, len2d].
    const N: usize = 33;
    let params: Vec<f64> = (0..N).map(|k| len2d * (k as f64) / ((N - 1) as f64)).collect();
    let mut poles_flat = Vec::with_capacity(3 * N);
    for k in 0..N {
        let f = k as f64 / ((N - 1) as f64);
        let u = uv1.x() + f * du;
        let v = uv1.y() + f * dv;
        let pt = if k == 0 {
            p1
        } else if k == N - 1 {
            p2
        } else {
            surf.d0(u, v).ok()?
        };
        poles_flat.push(pt.x());
        poles_flat.push(pt.y());
        poles_flat.push(pt.z());
    }
    let mut knots = Vec::with_capacity(N - 2);
    knots.push(params[0]);
    knots.extend_from_slice(&params[2..(N - 2)]);
    knots.push(params[N - 1]);
    let mut mults = vec![1i32; knots.len()];
    mults[0] = 4;
    *mults.last_mut().unwrap() = 4;
    let mut flat_knots = Vec::with_capacity(N + 4);
    for (&k, &m) in knots.iter().zip(mults.iter()) {
        for _ in 0..m {
            flat_knots.push(k);
        }
    }
    let contact_order = vec![0i32; N];
    bsplclib::interpolate(3, &flat_knots, &params, &contact_order, 3, &mut poles_flat).ok()?;
    let poles: Vec<Pnt> = poles_flat
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| Pnt::new(c[0], c[1], c[2]))
        .collect();
    let bs = BSplineCurve::new(poles, knots, mults, 3, false).ok()?;
    let c3d: HCurve = Arc::new(Curve::BSpline(bs));

    let me = MakeEdge::curve_vertices_params(&c3d, v1, v2, 0.0, len2d).ok()?;
    if !me.is_done() {
        return None;
    }
    let edge = me.edge().ok()?.clone();
    let dir2d = Dir2d::new(du / len2d, dv / len2d).ok()?;
    let pc_low: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(uv1, dir2d)));
    let pc_high = if shift_in_u {
        shift_pcurve(&pc_low, span, 0.0)
    } else {
        shift_pcurve(&pc_low, 0.0, span)
    };
    let err = pcurve_max_error_3d(surf, &c3d, &pc_low, 0.0, len2d).unwrap_or(1e-7);
    let tol = precision::confusion().max(err * 1.1 + 1e-7);
    let (pc1, pc2) = if pos_wire_uv_end_is_high {
        (pc_high, pc_low)
    } else {
        (pc_low, pc_high)
    };
    let _ = Builder.update_edge_pcurves_face(&edge, Some(pc1), Some(pc2), face_fwd, tol);
    let _ = Builder.range_face(&edge, face_fwd, 0.0, len2d);
    Some(edge)
}

/// Merge pairs of opposite period-wrapping loops on a U-closed or V-closed surface by inserting
/// a seam edge (analytic iso-curve when vertices share a meridian, or diagonal UV seam curve
/// otherwise), leaving any non-wrapping inner loops (holes) intact.
fn merge_wrapping_loops_with_seam(
    face_fwd: &Face,
    surf: &HSurface,
    edge_loops: Vec<(bool, Vec<Edge>)>,
    u_closed: bool,
    v_closed: bool,
) -> Vec<(bool, Vec<Edge>)> {
    let (uf, ul, vf, vl) = surf.bounds();
    let u_span = if u_closed && uf.is_finite() && ul.is_finite() {
        ul - uf
    } else {
        0.0
    };
    let v_span = if v_closed && vf.is_finite() && vl.is_finite() {
        vl - vf
    } else {
        0.0
    };

    // Determine whether loops wrap in U or in V.
    let mut wrap_dir: Option<bool> = None; // Some(true) = U, Some(false) = V
    let mut wraps: Vec<i32> = Vec::with_capacity(edge_loops.len());
    if u_span > 1e-9 {
        let uw: Vec<i32> = edge_loops
            .iter()
            .map(|(_, es)| {
                let w = loop_wraps_period(surf, es, true);
                if w > 0.5 {
                    1
                } else if w < -0.5 {
                    -1
                } else {
                    0
                }
            })
            .collect();
        if uw.contains(&1) && uw.contains(&-1) {
            wrap_dir = Some(true);
            wraps = uw;
        }
    }
    if wrap_dir.is_none() && v_span > 1e-9 {
        let vw: Vec<i32> = edge_loops
            .iter()
            .map(|(_, es)| {
                let w = loop_wraps_period(surf, es, false);
                if w > 0.5 {
                    1
                } else if w < -0.5 {
                    -1
                } else {
                    0
                }
            })
            .collect();
        if vw.contains(&1) && vw.contains(&-1) {
            wrap_dir = Some(false);
            wraps = vw;
        }
    }

    let Some(shift_in_u) = wrap_dir else {
        return edge_loops;
    };
    let span = if shift_in_u { u_span } else { v_span };

    let Some(pos_idx) = wraps.iter().position(|&w| w == 1) else {
        return edge_loops;
    };
    let Some(neg_idx) = wraps.iter().position(|&w| w == -1) else {
        return edge_loops;
    };

    let mut pos_edges = order_edges_head_to_tail(&edge_loops[pos_idx].1);
    let mut neg_edges = order_edges_head_to_tail(&edge_loops[neg_idx].1);
    if pos_edges.is_empty() || neg_edges.is_empty() {
        return edge_loops;
    }

    let start_vertex_of = |e: &Edge| -> Vertex {
        let (vf, vl) = top_exp::vertices(e, false);
        if e.orientation() == Orientation::Reversed {
            vl
        } else {
            vf
        }
    };

    // Pick vertex pair (i1 in pos_edges, i2 in neg_edges) minimizing periodic separation.
    let mut best: Option<(f64, usize, usize, Vertex, Vertex, Pnt2d, Pnt2d)> = None;
    for (i1, e1) in pos_edges.iter().enumerate() {
        let v1 = start_vertex_of(e1);
        if v1.is_null() {
            continue;
        }
        let uv1 = project_point_on_surface(surf, &bt::pnt(&v1));
        for (i2, e2) in neg_edges.iter().enumerate() {
            let v2 = start_vertex_of(e2);
            if v2.is_null() {
                continue;
            }
            let uv2 = project_point_on_surface(surf, &bt::pnt(&v2));
            let sep = if shift_in_u {
                unwrap_periodic_delta(uv2.x() - uv1.x(), span).abs()
            } else {
                unwrap_periodic_delta(uv2.y() - uv1.y(), span).abs()
            };
            if best.as_ref().is_none_or(|b| sep < b.0) {
                best = Some((sep, i1, i2, v1.clone(), v2, uv1, uv2));
            }
        }
    }

    let Some((_, i1, i2, v1, v2, mut uv1, mut uv2)) = best else {
        return edge_loops;
    };
    pos_edges.rotate_left(i1);
    neg_edges.rotate_left(i2);

    // Align uv1 into principal period and uv2 within [-span/2, +span/2] of uv1.
    // On a doubly periodic surface (e.g. Torus), ensure the seam runs in the positive direction
    // along the transverse periodic parameter so the merged UV strip is CCW.
    if shift_in_u {
        let k = ((uv1.x() - uf) / span).floor();
        if k != 0.0 {
            uv1.set_x(uv1.x() - k * span);
        }
        if uv1.x() > uf + 0.5 * span {
            uv1.set_x(uv1.x() - span);
        }
        let du = unwrap_periodic_delta(uv2.x() - uv1.x(), span);
        uv2.set_x(uv1.x() + du);
        if surf.is_v_periodic() && v_span > 1e-9 {
            while uv2.y() <= uv1.y() + 1e-9 {
                uv2.set_y(uv2.y() + v_span);
            }
            while uv2.y() > uv1.y() + v_span + 1e-9 {
                uv2.set_y(uv2.y() - v_span);
            }
        }
    } else {
        let k = ((uv1.y() - vf) / span).floor();
        if k != 0.0 {
            uv1.set_y(uv1.y() - k * span);
        }
        if uv1.y() > vf + 0.5 * span {
            uv1.set_y(uv1.y() - span);
        }
        let dv = unwrap_periodic_delta(uv2.y() - uv1.y(), span);
        uv2.set_y(uv1.y() + dv);
        if surf.is_u_periodic() && u_span > 1e-9 {
            while uv2.x() >= uv1.x() - 1e-9 {
                uv2.set_x(uv2.x() - u_span);
            }
            while uv2.x() < uv1.x() - u_span - 1e-9 {
                uv2.set_x(uv2.x() + u_span);
            }
        }
    }

    // pos_edges runs from uv1 to uv1 + span, then seam(+) runs from uv1 + span to uv2 + span,
    // then neg_edges runs from uv2 + span to uv2, then seam(-) runs from uv2 to uv1.
    let Some(seam) = make_seam_edge_between(
        face_fwd, surf, &v1, &v2, uv1, uv2, shift_in_u, span, true,
    ) else {
        return edge_loops;
    };

    let mut merged = Vec::with_capacity(pos_edges.len() + neg_edges.len() + 2);
    merged.extend(pos_edges);
    merged.push(seam.clone());
    merged.extend(neg_edges);
    merged.push(seam.reversed());

    let mut out = Vec::with_capacity(edge_loops.len() - 1);
    out.push((true, merged));
    for (idx, lp) in edge_loops.into_iter().enumerate() {
        if idx != pos_idx && idx != neg_idx {
            out.push(lp);
        }
    }
    out
}

/// Merge 1 base circular loop + 1 apex vertex on a seam-less STEP cone into `[e1, seam(+), seam(-)]`.
fn merge_loop_and_apex_with_seam(surf: &HSurface, e1: &Edge, v_apex: &Vertex) -> Option<Vec<Edge>> {
    let v1 = top_exp::first_vertex(e1, false);
    if v1.is_null() {
        return None;
    }
    let p1 = bt::pnt(&v1);
    let p_apex = bt::pnt(v_apex);
    let uv1 = project_point_on_surface(surf, &p1);
    let iso: HCurve = Arc::new(surf.u_iso(uv1.x()).ok()?);
    let u_s = project_point_on_curve(&p1, &iso).ok()?;
    let u_e = project_point_on_curve(&p_apex, &iso).ok()?;
    let (seam_curve, p_start, p_end) = if u_e >= u_s {
        (iso, u_s, u_e)
    } else {
        let rev: HCurve = Arc::new(iso.reversed());
        let rs = project_point_on_curve(&p1, &rev).ok()?;
        let re = project_point_on_curve(&p_apex, &rev).ok()?;
        (rev, rs, re)
    };
    let me = MakeEdge::curve_vertices_params(&seam_curve, &v1, v_apex, p_start, p_end).ok()?;
    if !me.is_done() {
        return None;
    }
    let seam = me.edge().ok()?.clone();
    Some(vec![e1.clone(), seam.clone(), seam.reversed()])
}

/// Assemble shells into a `Solid` and validate outward orientation via `occt-gprop`.
fn finalize_solid(shells: Vec<Shell>) -> Result<Shape> {
    if shells.is_empty() {
        return Err(IoError::EmptyShape("solid has no shells"));
    }
    let ms = MakeSolid::from_shells(&shells)?;
    let mut solid_shape = ms.shape().clone();

    // Validate positive volume via occt-gprop; flip outer shell if inverted.
    if let Ok(props) = volume_properties(&solid_shape, false, false) {
        if props.mass() < -1e-9 {
            let flipped: Vec<Shell> = shells.iter().map(Shell::reversed).collect();
            let ms_rev = MakeSolid::from_shells(&flipped)?;
            solid_shape = ms_rev.shape().clone();
        }
    }

    Ok(solid_shape)
}

// ============================================================================
// Assembly & Representation Graph Traversal
// ============================================================================

struct RepEdge {
    child_rep: u64,
    trsf: Trsf,
}

struct RepGraph {
    items: HashMap<u64, Vec<u64>>,
    children: HashMap<u64, Vec<RepEdge>>,
    is_child: HashSet<u64>,
}

fn collect_representation_graph(ctx: &mut StepContext<'_>) -> RepGraph {
    let mut rep_items: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut rep_children: HashMap<u64, Vec<RepEdge>> = HashMap::new();
    let mut is_child: HashSet<u64> = HashSet::new();

    // Map PRODUCT_DEFINITION -> SHAPE_REPRESENTATION via SHAPE_DEFINITION_REPRESENTATION + PRODUCT_DEFINITION_SHAPE.
    let mut pds_to_pd: HashMap<u64, u64> = HashMap::new();
    let mut pd_to_reps: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut rep_to_pd: HashMap<u64, u64> = HashMap::new();

    let mut ids: Vec<u64> = ctx.entities.keys().copied().collect();
    ids.sort_unstable();

    for &id in &ids {
        let ent = &ctx.entities[&id];
        if let Some(args) = ent.component("PRODUCT_DEFINITION_SHAPE") {
            if let Some(def_id) = args.get(2).and_then(StepVal::as_ref) {
                pds_to_pd.insert(id, def_id);
            }
        }
    }
    for &id in &ids {
        let ent = &ctx.entities[&id];
        if let Some(args) = ent.component("SHAPE_DEFINITION_REPRESENTATION") {
            if let (Some(pds_id), Some(rep_id)) = (
                args.first().and_then(StepVal::as_ref),
                args.get(1).and_then(StepVal::as_ref),
            ) {
                if let Some(&pd_id) = pds_to_pd.get(&pds_id) {
                    pd_to_reps.entry(pd_id).or_default().push(rep_id);
                    rep_to_pd.insert(rep_id, pd_id);
                }
            }
        }
    }

    // Collect all SHAPE_REPRESENTATION variants and their items.
    for &id in &ids {
        let ent = &ctx.entities[&id];
        let items_opt = ent
            .component("ADVANCED_BREP_SHAPE_REPRESENTATION")
            .or_else(|| ent.component("MANIFOLD_SURFACE_SHAPE_REPRESENTATION"))
            .or_else(|| ent.component("FACETED_BREP_SHAPE_REPRESENTATION"))
            .or_else(|| ent.component("TESSELLATED_SHAPE_REPRESENTATION"))
            .or_else(|| ent.component("SHAPE_REPRESENTATION"));
        if let Some(args) = items_opt {
            if let Some(list) = args.get(1).and_then(StepVal::as_list) {
                let mut item_ids = Vec::new();
                for iv in list {
                    if let Some(iid) = iv.as_ref() {
                        item_ids.push(iid);
                        // Check MAPPED_ITEM -> REPRESENTATION_MAP
                        if let Some(ient) = ctx.entities.get(&iid) {
                            if let Some(margs) = ient.component("MAPPED_ITEM") {
                                if let (Some(map_id), Some(tgt_id)) = (
                                    margs.get(1).and_then(StepVal::as_ref),
                                    margs.get(2).and_then(StepVal::as_ref),
                                ) {
                                    if let Some(map_ent) = ctx.entities.get(&map_id) {
                                        if let Some(rm_args) = map_ent.component("REPRESENTATION_MAP") {
                                            if let (Some(orig_id), Some(child_rep)) = (
                                                rm_args.first().and_then(StepVal::as_ref),
                                                rm_args.get(1).and_then(StepVal::as_ref),
                                            ) {
                                                if let (Ok(from_ax), Ok(to_ax)) =
                                                    (ctx.axis2(orig_id), ctx.axis2(tgt_id))
                                                {
                                                    let mut trsf = Trsf::new();
                                                    trsf.set_displacement(
                                                        &Ax3::from_ax2(&from_ax),
                                                        &Ax3::from_ax2(&to_ax),
                                                    );
                                                    rep_children
                                                        .entry(id)
                                                        .or_default()
                                                        .push(RepEdge { child_rep, trsf });
                                                    is_child.insert(child_rep);
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                rep_items.insert(id, item_ids);
            }
        }
    }

    // Collect NEXT_ASSEMBLY_USAGE_OCCURRENCE relationships: (relating_pd = parent, related_pd = child).
    let mut nauo_map: HashMap<u64, (u64, u64)> = HashMap::new();
    for &id in &ids {
        let ent = &ctx.entities[&id];
        if let Some(args) = ent.component("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
            // (id, name, desc, relating_pd, related_pd, ref_designator)
            if let (Some(parent_pd), Some(child_pd)) = (
                args.get(3).and_then(StepVal::as_ref),
                args.get(4).and_then(StepVal::as_ref),
            ) {
                nauo_map.insert(id, (parent_pd, child_pd));
            }
        }
    }

    // Collect CONTEXT_DEPENDENT_SHAPE_REPRESENTATION and standalone REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION.
    let mut handled_rr: HashSet<u64> = HashSet::new();
    for &id in &ids {
        let ent = &ctx.entities[&id];
        if let Some(args) = ent.component("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            let Some(rr_id) = args.first().and_then(StepVal::as_ref) else {
                continue;
            };
            let pds_id = args.get(1).and_then(StepVal::as_ref);
            let nauo_pair = pds_id
                .and_then(|pid| pds_to_pd.get(&pid))
                .and_then(|nid| nauo_map.get(nid))
                .copied();
            if let Some((parent_pd, child_pd)) = nauo_pair {
                if !ctx.entities.contains_key(&parent_pd) || !ctx.entities.contains_key(&child_pd) {
                    handled_rr.insert(rr_id);
                    ctx.warn(format!(
                        "skipping CONTEXT_DEPENDENT_SHAPE_REPRESENTATION #{id} referencing missing part"
                    ));
                    continue;
                }
            }
            if let Some((parent_rep, child_rep, trsf)) =
                extract_rep_rel_with_trsf(ctx, rr_id, nauo_pair, &rep_to_pd)
            {
                handled_rr.insert(rr_id);
                rep_children
                    .entry(parent_rep)
                    .or_default()
                    .push(RepEdge { child_rep, trsf });
                is_child.insert(child_rep);
            }
        }
    }

    for &id in &ids {
        if handled_rr.contains(&id) {
            continue;
        }
        let ent = &ctx.entities[&id];
        if ent.has_component("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
            if let Some((parent_rep, child_rep, trsf)) =
                extract_rep_rel_with_trsf(ctx, id, None, &rep_to_pd)
            {
                rep_children
                    .entry(parent_rep)
                    .or_default()
                    .push(RepEdge { child_rep, trsf });
                is_child.insert(child_rep);
            }
        }
    }

    // Handle SHAPE_REPRESENTATION_RELATIONSHIP (no transformation, e.g., empty SHAPE_REPRESENTATION linking to ADVANCED_BREP_SHAPE_REPRESENTATION).
    for &id in &ids {
        if handled_rr.contains(&id) {
            continue;
        }
        let ent = &ctx.entities[&id];
        if ent.has_component("SHAPE_REPRESENTATION_RELATIONSHIP")
            && !ent.has_component("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
        {
            if let Some(args) = ent
                .component("REPRESENTATION_RELATIONSHIP")
                .or_else(|| ent.component("SHAPE_REPRESENTATION_RELATIONSHIP"))
            {
                if let (Some(r1), Some(r2)) = (
                    args.get(2).and_then(StepVal::as_ref),
                    args.get(3).and_then(StepVal::as_ref),
                ) {
                    if rep_items.contains_key(&r1) && rep_items.contains_key(&r2) {
                        // Link the wrapper representation to the geometry representation.
                        let r1_has_geom = rep_has_direct_geom(ctx.entities, &rep_items[&r1]);
                        let r2_has_geom = rep_has_direct_geom(ctx.entities, &rep_items[&r2]);
                        let (parent, child) = if !r1_has_geom && r2_has_geom {
                            (r1, r2)
                        } else if r1_has_geom && !r2_has_geom {
                            (r2, r1)
                        } else {
                            (r1, r2)
                        };
                        rep_children.entry(parent).or_default().push(RepEdge {
                            child_rep: child,
                            trsf: Trsf::new(),
                        });
                        is_child.insert(child);
                    }
                }
            }
        }
    }

    RepGraph {
        items: rep_items,
        children: rep_children,
        is_child,
    }
}

fn rep_has_direct_geom(entities: &HashMap<u64, StepEntity>, items: &[u64]) -> bool {
    items.iter().any(|iid| {
        entities.get(iid).is_some_and(|e| {
            e.has_component("MANIFOLD_SOLID_BREP")
                || e.has_component("BREP_WITH_VOIDS")
                || e.has_component("SHELL_BASED_SURFACE_MODEL")
                || e.has_component("TESSELLATED_SOLID")
        })
    })
}

fn extract_rep_rel_with_trsf(
    ctx: &StepContext<'_>,
    rr_id: u64,
    nauo_pair: Option<(u64, u64)>,
    rep_to_pd: &HashMap<u64, u64>,
) -> Option<(u64, u64, Trsf)> {
    let ent = ctx.entities.get(&rr_id)?;
    let rr_args = ent.component("REPRESENTATION_RELATIONSHIP")?;
    let r1 = rr_args.get(2).and_then(StepVal::as_ref)?;
    let r2 = rr_args.get(3).and_then(StepVal::as_ref)?;
    let trsf_id = ent
        .component("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")?
        .first()
        .and_then(StepVal::as_ref)?;
    let trsf = ctx.item_defined_transform(trsf_id).ok()?;

    // Determine which of (r1, r2) is parent and which is child using NAUO if available.
    // Standard AP214: rep_1 = child (related), rep_2 = parent (relating), transform maps item1(child) -> item2(parent).
    let (parent_rep, child_rep) = if let Some((parent_pd, child_pd)) = nauo_pair {
        if rep_to_pd.get(&r1) == Some(&parent_pd) && rep_to_pd.get(&r2) == Some(&child_pd) {
            (r1, r2)
        } else {
            (r2, r1)
        }
    } else {
        // Default AP214 order: rep_1 = child, rep_2 = parent.
        (r2, r1)
    };
    Some((parent_rep, child_rep, trsf))
}

#[allow(clippy::too_many_arguments)]
fn traverse_rep(
    ctx: &mut StepContext<'_>,
    rep_id: u64,
    loc: &Location,
    rep_items: &HashMap<u64, Vec<u64>>,
    rep_children: &HashMap<u64, Vec<RepEdge>>,
    visited: &mut HashSet<u64>,
    all_shapes: &mut Vec<Shape>,
    solids: &mut Vec<Shape>,
) {
    if !visited.insert(rep_id) {
        return;
    }

    if let Some(items) = rep_items.get(&rep_id) {
        for &iid in items {
            let Some(ent) = ctx.entities.get(&iid) else {
                continue;
            };
            if ent.has_component("MANIFOLD_SOLID_BREP") || ent.has_component("BREP_WITH_VOIDS") {
                match ctx.build_solid(iid) {
                    Ok(mut s) => {
                        if !loc.is_identity() {
                            s.move_(loc);
                        }
                        solids.push(s.clone());
                        all_shapes.push(s);
                    }
                    Err(e) => ctx.warn(format!("failed to build solid #{iid}: {e}")),
                }
            } else if ent.has_component("TESSELLATED_SOLID") {
                match ctx.build_tessellated_solid(iid) {
                    Ok(mut s) => {
                        if !loc.is_identity() {
                            s.move_(loc);
                        }
                        solids.push(s.clone());
                        all_shapes.push(s);
                    }
                    Err(e) => ctx.warn(format!("failed to build tessellated solid #{iid}: {e}")),
                }
            } else if ent.has_component("SHELL_BASED_SURFACE_MODEL") {
                match ctx.build_surface_model(iid) {
                    Ok(shells) => {
                        for mut sh in shells {
                            if !loc.is_identity() {
                                sh.move_(loc);
                            }
                            all_shapes.push(sh);
                        }
                    }
                    Err(e) => ctx.warn(format!("failed to build surface model #{iid}: {e}")),
                }
            }
        }
    }

    if let Some(children) = rep_children.get(&rep_id) {
        for edge in children {
            let child_loc = if edge.trsf.form() == occt_gp::TrsfForm::Identity {
                loc.clone()
            } else {
                loc.multiplied(&Location::new(&edge.trsf))
            };
            traverse_rep(
                ctx,
                edge.child_rep,
                &child_loc,
                rep_items,
                rep_children,
                visited,
                all_shapes,
                solids,
            );
        }
    }

    visited.remove(&rep_id);
}

// ============================================================================
// Public Entry Point
// ============================================================================

/// Read an ISO 10303-21 STEP AP214/AP242 file from raw bytes and reconstruct its B-Rep `Shape`.
///
/// Automatically detects length units (`SI_UNIT` / `CONVERSION_BASED_UNIT` such as inches) and
/// scales all imported geometry into millimeters.
pub fn read_step(bytes: &[u8]) -> Result<StepImport> {
    let text = std::str::from_utf8(bytes)?;
    let toks = tokenize_data(text)?;
    let mut parser = Parser { toks: &toks, pos: 0 };
    let entities = parser.parse_data_section()?;
    let entity_count = entities.len();

    if entities.is_empty() {
        return Err(IoError::EmptyShape("STEP DATA section contains no entities"));
    }

    let (unit_scale_mm, angle_scale_rad) = detect_units(&entities);
    let uncertainty = file_uncertainty_mm(&entities);
    let mut ctx = StepContext::new(&entities, unit_scale_mm, angle_scale_rad, uncertainty);

    let RepGraph {
        items: rep_items,
        children: rep_children,
        is_child,
    } = collect_representation_graph(&mut ctx);

    let mut all_shapes: Vec<Shape> = Vec::new();
    let mut solids: Vec<Shape> = Vec::new();

    if !rep_items.is_empty() {
        let mut root_reps: Vec<u64> = rep_items
            .keys()
            .copied()
            .filter(|id| !is_child.contains(id))
            .collect();
        root_reps.sort_unstable();

        // Fallback if cyclic or all reps were marked as children
        if root_reps.is_empty() {
            root_reps = rep_items.keys().copied().collect();
            root_reps.sort_unstable();
        }

        let mut visited = HashSet::new();
        let identity = Location::default();
        for rid in root_reps {
            traverse_rep(
                &mut ctx,
                rid,
                &identity,
                &rep_items,
                &rep_children,
                &mut visited,
                &mut all_shapes,
                &mut solids,
            );
        }
    }

    // Fallback for minimal STEP snippets without SHAPE_REPRESENTATION wrappers:
    // directly import all MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS, SHELL_BASED_SURFACE_MODEL, or standalone shells.
    if all_shapes.is_empty() {
        let mut ids: Vec<u64> = entities.keys().copied().collect();
        ids.sort_unstable();
        let mut used_shells: HashSet<u64> = HashSet::new();
        for &id in &ids {
            let ent = &entities[&id];
            if ent.has_component("MANIFOLD_SOLID_BREP") || ent.has_component("BREP_WITH_VOIDS") {
                if let Some(sid) = ent
                    .component("MANIFOLD_SOLID_BREP")
                    .or_else(|| ent.component("BREP_WITH_VOIDS"))
                    .and_then(|a| a.get(1))
                    .and_then(StepVal::as_ref)
                {
                    used_shells.insert(sid);
                }
                match ctx.build_solid(id) {
                    Ok(s) => {
                        solids.push(s.clone());
                        all_shapes.push(s);
                    }
                    Err(e) => ctx.warn(format!("failed to build solid #{id}: {e}")),
                }
            } else if ent.has_component("TESSELLATED_SOLID") {
                match ctx.build_tessellated_solid(id) {
                    Ok(s) => {
                        solids.push(s.clone());
                        all_shapes.push(s);
                    }
                    Err(e) => ctx.warn(format!("failed to build tessellated solid #{id}: {e}")),
                }
            } else if ent.has_component("SHELL_BASED_SURFACE_MODEL") {
                match ctx.build_surface_model(id) {
                    Ok(shs) => all_shapes.extend(shs),
                    Err(e) => ctx.warn(format!("failed to build surface model #{id}: {e}")),
                }
            }
        }
        if all_shapes.is_empty() {
            for &id in &ids {
                if used_shells.contains(&id) {
                    continue;
                }
                let ent = &entities[&id];
                if ent.has_component("CLOSED_SHELL") || ent.has_component("OPEN_SHELL") {
                    match ctx.build_shell(id) {
                        Ok((sh, _)) => all_shapes.push(sh.into_shape()),
                        Err(e) => ctx.warn(format!("failed to build shell #{id}: {e}")),
                    }
                }
            }
        }
    }

    if all_shapes.is_empty() {
        return Err(IoError::EmptyShape(
            "no solids or shells could be reconstructed from STEP file",
        ));
    }

    let shape = if all_shapes.len() == 1 {
        all_shapes.pop().unwrap()
    } else {
        let comp = Builder.make_compound();
        for s in &all_shapes {
            Builder.add(comp.as_shape(), s)?;
        }
        comp.into_shape()
    };

    // The file's global uncertainty is the precision its geometry was written to (STEP carries no
    // tolerance per vertex or edge): vertices and edges start from it, as OCCT's reader does, so
    // that two curves the writer knew to meet within it are read as meeting.
    if uncertainty > precision::confusion() && uncertainty < 1.0 {
        let mut vx = Explorer::find(&shape, ShapeEnum::Vertex);
        while vx.more() {
            let v = Vertex::from_shape_unchecked(vx.current().clone());
            vx.next();
            if bt::tolerance_vertex(&v) < uncertainty {
                let _ = Builder.update_vertex_tol(&v, uncertainty);
            }
        }
        let mut ex = Explorer::find(&shape, ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if bt::tolerance_edge(&e) < uncertainty {
                let _ = Builder.update_edge_tol(&e, uncertainty);
            }
        }
    }

    Ok(StepImport {
        shape,
        solids,
        unit_scale_mm,
        entity_count,
        warnings: ctx.warnings,
    })
}
