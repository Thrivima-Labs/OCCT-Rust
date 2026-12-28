//! `s_expm1.c`, `e_sinh.c`, `e_cosh.c` and `s_tanh.c`.

const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);
const INV_LN2: f64 = f64::from_bits(0x3ff7_1547_652b_82fe);
const Q1: f64 = f64::from_bits(0xbfa1_1111_1111_10f4);
const Q2: f64 = f64::from_bits(0x3f5a_01a0_19fe_5585);
const Q3: f64 = f64::from_bits(0xbf14_ce19_9eaa_dbb7);
const Q4: f64 = f64::from_bits(0x3ed0_cfca_86e6_5239);
const Q5: f64 = f64::from_bits(0xbe8a_fdb7_6e09_c32d);
/// ln of the largest `f64`, and the largest x of which sinh and cosh are finite.
const LN_MAX: f64 = f64::from_bits(0x4086_2e42_fefa_39ef);
const HYPERBOLIC_MAX: f64 = f64::from_bits(0x4086_33ce_8fb9_f87d);

fn high(x: f64) -> u32 {
    (x.to_bits() >> 32) as u32 & 0x7fff_ffff
}

/// Adds k to the exponent of y.
fn scale(y: f64, k: i32) -> f64 {
    f64::from_bits(y.to_bits().wrapping_add((k as i64 as u64) << 52))
}

/// e^x - 1, precise near 0.
pub fn expm1(x: f64) -> f64 {
    let hx = high(x);
    let negative = x.is_sign_negative();
    if hx >= 0x4043_687a {
        if x.is_nan() {
            return x + x;
        }
        if x > LN_MAX {
            return f64::INFINITY;
        }
        if negative {
            return -1.0;
        }
    }
    let (x, c, k) = if hx > 0x3fd6_2e42 {
        let (hi, lo, k) = if hx < 0x3ff0_a2b2 {
            if negative { (x + LN2_HI, -LN2_LO, -1) } else { (x - LN2_HI, LN2_LO, 1) }
        } else {
            let k = (INV_LN2 * x + if negative { -0.5 } else { 0.5 }) as i32;
            let t = f64::from(k);
            (x - t * LN2_HI, t * LN2_LO, k)
        };
        let r = hi - lo;
        (r, (hi - r) - lo, k)
    } else if hx < 0x3c90_0000 {
        return x;
    } else {
        (x, 0.0, 0)
    };
    let hfx = 0.5 * x;
    let hxs = x * hfx;
    let h2 = hxs * hxs;
    let h4 = h2 * h2;
    let r1 = (1.0 + hxs * Q1) + h2 * (Q2 + hxs * Q3) + h4 * (Q4 + hxs * Q5);
    let t = 3.0 - r1 * hfx;
    let e = hxs * ((r1 - t) / (6.0 - x * t));
    if k == 0 {
        return x - (x * e - hxs);
    }
    let e = (x * (e - c) - c) - hxs;
    match k {
        -1 => 0.5 * (x - e) - 0.5,
        1 if x < -0.25 => -2.0 * (e - (x + 0.5)),
        1 => 1.0 + 2.0 * (x - e),
        _ if k <= -2 || k > 56 => scale(1.0 - (e - x), k) - 1.0,
        _ if k < 20 => scale((1.0 - f64::from_bits(((0x3ff - k as i64) as u64) << 52)) - (e - x), k),
        _ => scale((x - (e + f64::from_bits(((0x3ff - k as i64) as u64) << 52))) + 1.0, k),
    }
}

/// The hyperbolic sine.
pub fn sinh(x: f64) -> f64 {
    let a = x.abs();
    let ix = high(x);
    if ix >= 0x7ff0_0000 {
        return x + x;
    }
    let h = 0.5_f64.copysign(x);
    if ix < 0x4036_0000 {
        if ix < 0x3e30_0000 {
            return x;
        }
        let t = expm1(a);
        if ix < 0x3ff0_0000 {
            return h * (2.0 * t - t * t / (t + 1.0));
        }
        return h * (t + t / (t + 1.0));
    }
    large(a, ix, h, x * f64::MAX)
}

/// The hyperbolic cosine.
pub fn cosh(x: f64) -> f64 {
    let a = x.abs();
    let ix = high(x);
    if ix < 0x4036_0000 {
        if ix < 0x3fd6_2e43 {
            if ix < 0x3c80_0000 {
                return 1.0;
            }
            let t = expm1(a);
            let w = 1.0 + t;
            return 1.0 + (t * t) / (w + w);
        }
        let t = a.exp();
        return 0.5 * t + 0.5 / t;
    }
    if ix >= 0x7ff0_0000 {
        return x * x;
    }
    large(a, ix, 0.5, f64::INFINITY)
}

/// h e^a for a of at least 22, without overflowing before the result does.
fn large(a: f64, ix: u32, h: f64, overflow: f64) -> f64 {
    if ix < 0x4086_2e42 {
        return h * a.exp();
    }
    if a <= HYPERBOLIC_MAX {
        let w = (0.5 * a).exp();
        return (h * w) * w;
    }
    overflow
}

/// The hyperbolic tangent.
pub fn tanh(x: f64) -> f64 {
    let ix = high(x);
    if ix >= 0x7ff0_0000 {
        return if x.is_sign_negative() { 1.0 / x - 1.0 } else { 1.0 / x + 1.0 };
    }
    let z = if ix < 0x4036_0000 {
        if ix < 0x3c80_0000 {
            return x;
        }
        if ix >= 0x3ff0_0000 {
            1.0 - 2.0 / (expm1(2.0 * x.abs()) + 2.0)
        } else {
            let t = expm1(-2.0 * x.abs());
            -t / (t + 2.0)
        }
    } else {
        1.0
    };
    if x.is_sign_negative() { -z } else { z }
}
