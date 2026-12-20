//! The 2D part of gp (gp_XY ... gp_Parab2d), one module per OCCT class, plus the gp 2D constants from gp.cxx.

mod ax22d;
mod ax2d;
mod circ2d;
mod dir2d;
mod elips2d;
mod gtrsf2d;
mod hypr2d;
mod lin2d;
mod mat2d;
mod parab2d;
mod pnt2d;
mod trsf2d;
mod vec2d;
mod xy;

pub use ax22d::Ax22d;
pub use ax2d::Ax2d;
pub use circ2d::Circ2d;
pub use dir2d::{D2d, Dir2d};
pub use elips2d::Elips2d;
pub use gtrsf2d::GTrsf2d;
pub use hypr2d::Hypr2d;
pub use lin2d::Lin2d;
pub use mat2d::Mat2d;
pub use parab2d::Parab2d;
pub use pnt2d::Pnt2d;
pub use trsf2d::Trsf2d;
pub use vec2d::Vec2d;
pub use xy::XY;

/// gp::Origin2d
pub const ORIGIN2D: Pnt2d = Pnt2d::new(0.0, 0.0);
/// gp::DX2d
pub const DX2D: Dir2d = Dir2d::from_d(D2d::X);
/// gp::DY2d
pub const DY2D: Dir2d = Dir2d::from_d(D2d::Y);
/// gp::OX2d
pub const OX2D: Ax2d = Ax2d::new(ORIGIN2D, DX2D);
/// gp::OY2d
pub const OY2D: Ax2d = Ax2d::new(ORIGIN2D, DY2D);
