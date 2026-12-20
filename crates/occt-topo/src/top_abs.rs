//! TopAbs (ModelingData/TKG3d/TopAbs: TopAbs.hxx/.cxx, TopAbs_ShapeEnum, TopAbs_Orientation, TopAbs_State).

/// TopAbs_ShapeEnum. The order matters: OCCT compares types with `<`/`>` (a compound is "more complex" than all).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum ShapeEnum {
    Compound = 0,
    CompSolid = 1,
    Solid = 2,
    Shell = 3,
    Face = 4,
    Wire = 5,
    Edge = 6,
    Vertex = 7,
    Shape = 8,
}

/// TopAbs_Orientation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Orientation {
    Forward = 0,
    Reversed = 1,
    Internal = 2,
    External = 3,
}

/// TopAbs_State.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum State {
    In = 0,
    Out = 1,
    On = 2,
    Unknown = 3,
}

const SHAPE_NAMES: [&str; 9] = ["COMPOUND", "COMPSOLID", "SOLID", "SHELL", "FACE", "WIRE", "EDGE", "VERTEX", "SHAPE"];
const ORIENTATION_NAMES: [&str; 4] = ["FORWARD", "REVERSED", "INTERNAL", "EXTERNAL"];

impl ShapeEnum {
    pub const ALL: [ShapeEnum; 9] = [
        ShapeEnum::Compound,
        ShapeEnum::CompSolid,
        ShapeEnum::Solid,
        ShapeEnum::Shell,
        ShapeEnum::Face,
        ShapeEnum::Wire,
        ShapeEnum::Edge,
        ShapeEnum::Vertex,
        ShapeEnum::Shape,
    ];
    #[inline]
    pub fn from_i32(i: i32) -> Option<ShapeEnum> {
        ShapeEnum::ALL.get(usize::try_from(i).ok()?).copied()
    }
    /// TopAbs::ShapeTypeToString
    pub fn to_str(self) -> &'static str {
        SHAPE_NAMES[self as usize]
    }
    /// TopAbs::ShapeTypeFromString (case-insensitive).
    pub fn from_str_opt(s: &str) -> Option<ShapeEnum> {
        let u = s.to_ascii_uppercase();
        SHAPE_NAMES.iter().position(|n| *n == u).map(|i| ShapeEnum::ALL[i])
    }
}

impl Orientation {
    pub const ALL: [Orientation; 4] =
        [Orientation::Forward, Orientation::Reversed, Orientation::Internal, Orientation::External];
    #[inline]
    pub fn from_i32(i: i32) -> Option<Orientation> {
        Orientation::ALL.get(usize::try_from(i).ok()?).copied()
    }
    /// TopAbs::Compose(self, other): the orientation of a sub-shape oriented `other` in a shape oriented `self`.
    #[inline]
    pub fn compose(self, other: Orientation) -> Orientation {
        use Orientation::*;
        // aTable[Or2][Or1]
        const T: [[Orientation; 4]; 4] = [
            [Forward, Reversed, Internal, External],
            [Reversed, Forward, Internal, External],
            [Internal, Internal, Internal, Internal],
            [External, External, External, External],
        ];
        T[other as usize][self as usize]
    }
    /// TopAbs::Reverse: swaps FORWARD and REVERSED, keeps INTERNAL and EXTERNAL.
    #[inline]
    pub fn reverse(self) -> Orientation {
        use Orientation::*;
        const T: [Orientation; 4] = [Reversed, Forward, Internal, External];
        T[self as usize]
    }
    /// TopAbs::Complement: also swaps INTERNAL and EXTERNAL.
    #[inline]
    pub fn complement(self) -> Orientation {
        use Orientation::*;
        const T: [Orientation; 4] = [Reversed, Forward, External, Internal];
        T[self as usize]
    }
    /// TopAbs::ShapeOrientationToString
    pub fn to_str(self) -> &'static str {
        ORIENTATION_NAMES[self as usize]
    }
    /// TopAbs::ShapeOrientationFromString (case-insensitive).
    pub fn from_str_opt(s: &str) -> Option<Orientation> {
        let u = s.to_ascii_uppercase();
        ORIENTATION_NAMES.iter().position(|n| *n == u).map(|i| Orientation::ALL[i])
    }
}

impl State {
    /// TopAbs::Print(TopAbs_State): OCCT's table is {"ON","IN","OUT","UNKNOWN"} indexed by the enum
    /// {IN, OUT, ON, UNKNOWN}, so IN prints "ON", OUT prints "IN" and ON prints "OUT". Kept as OCCT prints it.
    pub fn print_str(self) -> &'static str {
        const T: [&str; 4] = ["ON", "IN", "OUT", "UNKNOWN"];
        T[self as usize]
    }
}
