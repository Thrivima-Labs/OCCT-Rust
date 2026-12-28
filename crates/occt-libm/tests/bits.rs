//! The exact bits of every function, so that a processor, compiler or C library that changes one of them is noticed.
//!
//! The sums were checked against glibc 2.43: `sin` and `cos` against its FMA variants, the others against its variants
//! without FMA (100 million arguments per function, no difference).

/// Adds up the bits of f at 200,000 arguments spread evenly over [-range, range].
fn sum(range: f64, f: impl Fn(f64) -> f64) -> u64 {
    const N: i32 = 200_000;
    (0..=N).fold(0, |h: u64, i| {
        let x = range * (f64::from(2 * i - N) / f64::from(N));
        h.rotate_left(5).wrapping_add(f(x).to_bits()).wrapping_mul(0x517c_c1b7_2722_0a95)
    })
}

#[test]
fn trigonometric() {
    for (range, sin, cos, sin_of_pair, cos_of_pair) in TRIGONOMETRIC {
        assert_eq!(sum(range, occt_libm::sin), sin, "sin up to {range}");
        assert_eq!(sum(range, occt_libm::cos), cos, "cos up to {range}");
        assert_eq!(sum(range, |x| occt_libm::sin_cos(x).0), sin_of_pair, "sin_cos().0 up to {range}");
        assert_eq!(sum(range, |x| occt_libm::sin_cos(x).1), cos_of_pair, "sin_cos().1 up to {range}");
    }
}

/// cosh only as far as it does not use the exponential function of the system.
#[test]
fn hyperbolic() {
    assert_eq!(sum(21.0, occt_libm::sinh), SINH);
    assert_eq!(sum(0.34, occt_libm::cosh), COSH);
    assert_eq!(sum(30.0, occt_libm::tanh), TANH);
}

#[test]
fn special_values() {
    for f in [occt_libm::sin, occt_libm::cos, |x| occt_libm::sin_cos(x).0, |x| occt_libm::sin_cos(x).1] {
        assert!(f(f64::INFINITY).is_nan() && f(f64::NEG_INFINITY).is_nan() && f(f64::NAN).is_nan());
    }
    assert_eq!(occt_libm::sin(-0.0).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(occt_libm::cos(0.0), 1.0);
    assert_eq!(occt_libm::sin_cos(0.0), (0.0, 1.0));
    assert_eq!(occt_libm::sinh(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(occt_libm::cosh(f64::NEG_INFINITY), f64::INFINITY);
    assert_eq!(occt_libm::sinh(-711.0), f64::NEG_INFINITY);
    assert_eq!(occt_libm::tanh(-40.0), -1.0);
    assert_eq!(occt_libm::expm1(f64::NEG_INFINITY), -1.0);
}

const TRIGONOMETRIC: [(f64, u64, u64, u64, u64); 4] = [
    (0.9, 0xa0be04488b29eb5a, 0xa85bdc42782ad563, 0x3d2f0d4030b56e07, 0x75cdae0d032cb3ae),
    (7.0, 0xbb856cbc5fdbbbc7, 0x2776e396bc850215, 0x084c53ddcb3ddd4e, 0x6c34ed8273c4b6dd),
    (1e4, 0x5b7a66283748f2e8, 0x288e54dcd09876ea, 0x1f3f60f6be69bf8c, 0xf6dcd96b89b51efe),
    (1e15, 0xe1926422090d2148, 0xc9750b16681fbed4, 0x416341d903ed5391, 0x4a6e157b0fc6e888),
];
const SINH: u64 = 0x3605fd8d2d6950ee;
const COSH: u64 = 0x514548c7acf7fd28;
const TANH: u64 = 0x21dff70b24285827;
