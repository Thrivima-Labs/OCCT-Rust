//! BRepCheck_Status, BRepCheck::Add and BRepCheck::Print.
//!
//! Port of BRepCheck_Status.hxx and of BRepCheck.cxx (Add, Print; PrecCurve / PrecSurface live in
//! `validate_edge.rs`, SelfIntersection in `wire.rs`).

/// BRepCheck_Status: the discriminants are OCCT's enum values (the goldens store them as integers).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
#[derive(Default)]
pub enum Status {
    #[default]
    NoError = 0,
    InvalidPointOnCurve,
    InvalidPointOnCurveOnSurface,
    InvalidPointOnSurface,
    No3DCurve,
    Multiple3DCurve,
    Invalid3DCurve,
    NoCurveOnSurface,
    InvalidCurveOnSurface,
    InvalidCurveOnClosedSurface,
    InvalidSameRangeFlag,
    InvalidSameParameterFlag,
    InvalidDegeneratedFlag,
    FreeEdge,
    InvalidMultiConnexity,
    InvalidRange,
    EmptyWire,
    RedundantEdge,
    SelfIntersectingWire,
    NoSurface,
    InvalidWire,
    RedundantWire,
    IntersectingWires,
    InvalidImbricationOfWires,
    EmptyShell,
    RedundantFace,
    InvalidImbricationOfShells,
    UnorientableShape,
    NotClosed,
    NotConnected,
    SubshapeNotInShape,
    BadOrientation,
    BadOrientationOfSubshape,
    InvalidPolygonOnTriangulation,
    InvalidToleranceValue,
    EnclosedRegion,
    CheckFail,
}

/// Every status, in enum order.
pub const ALL: [Status; 37] = [
    Status::NoError,
    Status::InvalidPointOnCurve,
    Status::InvalidPointOnCurveOnSurface,
    Status::InvalidPointOnSurface,
    Status::No3DCurve,
    Status::Multiple3DCurve,
    Status::Invalid3DCurve,
    Status::NoCurveOnSurface,
    Status::InvalidCurveOnSurface,
    Status::InvalidCurveOnClosedSurface,
    Status::InvalidSameRangeFlag,
    Status::InvalidSameParameterFlag,
    Status::InvalidDegeneratedFlag,
    Status::FreeEdge,
    Status::InvalidMultiConnexity,
    Status::InvalidRange,
    Status::EmptyWire,
    Status::RedundantEdge,
    Status::SelfIntersectingWire,
    Status::NoSurface,
    Status::InvalidWire,
    Status::RedundantWire,
    Status::IntersectingWires,
    Status::InvalidImbricationOfWires,
    Status::EmptyShell,
    Status::RedundantFace,
    Status::InvalidImbricationOfShells,
    Status::UnorientableShape,
    Status::NotClosed,
    Status::NotConnected,
    Status::SubshapeNotInShape,
    Status::BadOrientation,
    Status::BadOrientationOfSubshape,
    Status::InvalidPolygonOnTriangulation,
    Status::InvalidToleranceValue,
    Status::EnclosedRegion,
    Status::CheckFail,
];

impl Status {
    /// The status with OCCT's enum value `v`.
    pub fn from_i32(v: i32) -> Option<Status> {
        ALL.get(usize::try_from(v).ok()?).copied()
    }

    /// The name BRepCheck::Print writes (without the newline).
    pub fn name(self) -> &'static str {
        match self {
            Status::NoError => "BRepCheck_NoError",
            Status::InvalidPointOnCurve => "BRepCheck_InvalidPointOnCurve",
            Status::InvalidPointOnCurveOnSurface => "BRepCheck_InvalidPointOnCurveOnSurface",
            Status::InvalidPointOnSurface => "BRepCheck_InvalidPointOnSurface",
            Status::No3DCurve => "BRepCheck_No3DCurve",
            Status::Multiple3DCurve => "BRepCheck_Multiple3DCurve",
            Status::Invalid3DCurve => "BRepCheck_Invalid3DCurve",
            Status::NoCurveOnSurface => "BRepCheck_NoCurveOnSurface",
            Status::InvalidCurveOnSurface => "BRepCheck_InvalidCurveOnSurface",
            Status::InvalidCurveOnClosedSurface => "BRepCheck_InvalidCurveOnClosedSurface",
            Status::InvalidSameRangeFlag => "BRepCheck_InvalidSameRangeFlag",
            Status::InvalidSameParameterFlag => "BRepCheck_InvalidSameParameterFlag",
            Status::InvalidDegeneratedFlag => "BRepCheck_InvalidDegeneratedFlag",
            Status::FreeEdge => "BRepCheck_FreeEdge",
            Status::InvalidMultiConnexity => "BRepCheck_InvalidMultiConnexity",
            Status::InvalidRange => "BRepCheck_InvalidRange",
            Status::EmptyWire => "BRepCheck_EmptyWire",
            Status::RedundantEdge => "BRepCheck_RedundantEdge",
            Status::SelfIntersectingWire => "BRepCheck_SelfIntersectingWire",
            Status::NoSurface => "BRepCheck_NoSurface",
            Status::InvalidWire => "BRepCheck_InvalidWire",
            Status::RedundantWire => "BRepCheck_RedundantWire",
            Status::IntersectingWires => "BRepCheck_IntersectingWires",
            Status::InvalidImbricationOfWires => "BRepCheck_InvalidImbricationOfWires",
            Status::EmptyShell => "BRepCheck_EmptyShell",
            Status::RedundantFace => "BRepCheck_RedundantFace",
            Status::InvalidImbricationOfShells => "BRepCheck_InvalidImbricationOfShells",
            Status::UnorientableShape => "BRepCheck_UnorientableShape",
            Status::NotClosed => "BRepCheck_NotClosed",
            Status::NotConnected => "BRepCheck_NotConnected",
            Status::SubshapeNotInShape => "BRepCheck_SubshapeNotInShape",
            Status::BadOrientation => "BRepCheck_BadOrientation",
            Status::BadOrientationOfSubshape => "BRepCheck_BadOrientationOfSubshape",
            Status::InvalidPolygonOnTriangulation => "BRepCheck_InvalidPolygonOnTriangulation",
            Status::InvalidToleranceValue => "BRepCheck_InvalidToleranceValue",
            Status::EnclosedRegion => "BRepCheck_EnclosedRegion",
            Status::CheckFail => "BRepCheck_CheckFail",
        }
    }
}

impl std::fmt::Display for Status {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// BRepCheck::Add: a NoError in the list is removed when another status comes; a status already there is not added
/// again.
pub fn add(lst: &mut Vec<Status>, stat: Status) {
    let mut i = 0;
    while i < lst.len() {
        if lst[i] == Status::NoError && stat != Status::NoError {
            lst.remove(i);
        } else {
            if lst[i] == stat {
                return;
            }
            i += 1;
        }
    }
    lst.push(stat);
}

/// BRepCheck::Print: the status name and a newline (OCCT's switch has a case for every value).
pub fn print(stat: Status, os: &mut impl std::fmt::Write) -> std::fmt::Result {
    writeln!(os, "{}", stat.name())
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn add_rules() {
        let mut l = vec![Status::NoError];
        add(&mut l, Status::NoError);
        assert_eq!(l, vec![Status::NoError]);
        add(&mut l, Status::FreeEdge);
        assert_eq!(l, vec![Status::FreeEdge]);
        add(&mut l, Status::FreeEdge);
        add(&mut l, Status::NoError);
        assert_eq!(l, vec![Status::FreeEdge, Status::NoError]);
        add(&mut l, Status::NotClosed);
        assert_eq!(l, vec![Status::FreeEdge, Status::NotClosed]);
        for (i, s) in ALL.iter().enumerate() {
            assert_eq!(*s as i32, i as i32);
            assert_eq!(Status::from_i32(i as i32), Some(*s));
        }
    }
}
