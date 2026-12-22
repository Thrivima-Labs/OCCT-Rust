//! sin, cos, sincos, sinh, cosh and tanh in Rust, so that a result does not depend on the machine's maths library.
//!
//! glibc picks its code by processor and version, and the variants differ in the last bit. These functions follow the
//! variants OCCT's reference values were made with: `sin` and `cos` round once per multiply-add (FMA), the others twice.
//! The algorithms are those of glibc (LGPL-2.1-or-later): `s_sin.c`, `branred.c`, `s_expm1.c`, `e_sinh.c`, `e_cosh.c`
//! and `s_tanh.c`.

mod hyperbolic;
mod tables;
mod trig;

pub use hyperbolic::{cosh, expm1, sinh, tanh};
pub use trig::{cos, sin, sin_cos};
