//! The clock the `BOP_PROFILE` timings read.
//!
//! `std::time::Instant::now()` panics on `wasm32-unknown-unknown` ("time not
//! implemented on this platform"), and the timings take one unconditionally
//! on every run: only the printing waits for `BOP_PROFILE`. So they read
//! [`Instant`] instead: the `std` clock wherever `std` has one, and a clock
//! that stands still where it does not, so that every span measures zero and
//! nothing is printed.

#[cfg(not(all(target_family = "wasm", target_os = "unknown")))]
pub(crate) use std::time::Instant;

#[cfg(all(target_family = "wasm", target_os = "unknown"))]
pub(crate) use still::Instant;

#[cfg(all(target_family = "wasm", target_os = "unknown"))]
mod still {
    use core::ops::Sub;
    use core::time::Duration;

    /// A clock that stands still: every reading is the same instant.
    #[derive(Clone, Copy)]
    pub(crate) struct Instant;

    impl Instant {
        pub(crate) fn now() -> Self {
            Self
        }

        pub(crate) fn elapsed(&self) -> Duration {
            Duration::ZERO
        }
    }

    impl Sub for Instant {
        type Output = Duration;

        fn sub(self, _rhs: Instant) -> Duration {
            Duration::ZERO
        }
    }
}
