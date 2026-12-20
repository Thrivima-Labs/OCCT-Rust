//! Port of `ShapeExtend.cxx`, `ShapeExtend_Status.hxx`, `ShapeExtend_Parametrisation.hxx`,
//! and `ShapeExtend_BasicMsgRegistrator.{hxx,cxx}`.

use occt_topo::Shape;

pub mod complex_curve;
pub mod composite_surface;
pub mod wire_data;

pub use complex_curve::ComplexCurve;
pub use composite_surface::CompositeSurface;
pub use wire_data::WireData;

/// `ShapeExtend_Status`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum Status {
    Ok = 0,
    Done1 = 1,
    Done2 = 2,
    Done3 = 3,
    Done4 = 4,
    Done5 = 5,
    Done6 = 6,
    Done7 = 7,
    Done8 = 8,
    Done = 9,
    Fail1 = 10,
    Fail2 = 11,
    Fail3 = 12,
    Fail4 = 13,
    Fail5 = 14,
    Fail6 = 15,
    Fail7 = 16,
    Fail8 = 17,
    Fail = 18,
}

/// `ShapeExtend::EncodeStatus`.
#[inline]
pub fn encode_status(status: Status) -> i32 {
    match status {
        Status::Ok => 0x0000,
        Status::Done1 => 0x0001,
        Status::Done2 => 0x0002,
        Status::Done3 => 0x0004,
        Status::Done4 => 0x0008,
        Status::Done5 => 0x0010,
        Status::Done6 => 0x0020,
        Status::Done7 => 0x0040,
        Status::Done8 => 0x0080,
        Status::Done => 0x00ff,
        Status::Fail1 => 0x0100,
        Status::Fail2 => 0x0200,
        Status::Fail3 => 0x0400,
        Status::Fail4 => 0x0800,
        Status::Fail5 => 0x1000,
        Status::Fail6 => 0x2000,
        Status::Fail7 => 0x4000,
        Status::Fail8 => 0x8000,
        Status::Fail => 0xff00,
    }
}

/// `ShapeExtend::DecodeStatus`.
#[inline]
pub fn decode_status(flag: i32, status: Status) -> bool {
    if status == Status::Ok {
        return flag == 0;
    }
    (flag & encode_status(status)) != 0
}

/// `ShapeExtend_Parametrisation`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Parametrisation {
    Natural,
    Uniform,
    Unitary,
}

/// `Message_Gravity` subset used by `ShapeExtend_BasicMsgRegistrator`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MsgGravity {
    Trace,
    Info,
    Warning,
    Alarm,
    Fail,
}

/// `ShapeExtend_BasicMsgRegistrator`: abstract receiver for diagnostic messages attached to shapes
/// or objects during shape analysis/healing. Default methods are no-ops matching OCCT.
pub trait BasicMsgRegistrator {
    fn send_shape(&mut self, _shape: &Shape, _message: &str, _gravity: MsgGravity) {}
    fn send(&mut self, _message: &str, _gravity: MsgGravity) {}
}

/// Default no-op implementation of `ShapeExtend_BasicMsgRegistrator`.
#[derive(Clone, Copy, Debug, Default)]
pub struct NoopMsgRegistrator;

impl BasicMsgRegistrator for NoopMsgRegistrator {}
