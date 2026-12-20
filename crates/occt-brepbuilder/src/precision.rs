//! BRepLib::Precision: the process-wide tolerance of new vertices and edges (Precision::Confusion by default).

use std::sync::atomic::{AtomicU64, Ordering};

static PRECISION: AtomicU64 = AtomicU64::new(0x3E7A_D7F2_9ABC_AF48); // 1e-7

/// BRepLib::Precision().
pub fn precision() -> f64 {
    f64::from_bits(PRECISION.load(Ordering::Relaxed))
}
/// BRepLib::Precision(P).
pub fn set_precision(p: f64) {
    PRECISION.store(p.to_bits(), Ordering::Relaxed)
}

#[cfg(test)]
mod tests {
    #[test]
    fn default_is_confusion() {
        assert_eq!(super::precision(), occt_gp::precision::confusion());
    }
}
