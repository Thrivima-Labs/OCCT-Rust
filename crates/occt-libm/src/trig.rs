//! `s_sin.c`, `s_sincos.c` and `branred.c`.

use crate::tables::{SINCOS, TWO_OVER_PI};

/// How `a * b + c` is rounded.
trait MulAdd {
    fn mul_add(a: f64, b: f64, c: f64) -> f64;
}

/// Once, as the FMA instruction does.
struct Fused;

/// After the product and again after the sum.
struct Split;

impl MulAdd for Fused {
    #[inline(always)]
    fn mul_add(a: f64, b: f64, c: f64) -> f64 {
        a.mul_add(b, c)
    }
}

impl MulAdd for Split {
    #[inline(always)]
    fn mul_add(a: f64, b: f64, c: f64) -> f64 {
        a * b + c
    }
}

const S1: f64 = f64::from_bits(0xbfc5_5555_5555_5555);
const S2: f64 = f64::from_bits(0x3f81_1111_1111_0ece);
const S3: f64 = f64::from_bits(0xbf2a_01a0_19db_08b8);
const S4: f64 = f64::from_bits(0x3ec7_1de2_7b9a_7ed9);
const S5: f64 = f64::from_bits(0xbe5a_ddff_c2fc_df59);
const SN3: f64 = f64::from_bits(0xbfc5_5555_5555_5515);
const SN5: f64 = f64::from_bits(0x3f81_1110_e829_872f);
const CS2: f64 = 0.5;
const CS4: f64 = f64::from_bits(0xbfa5_5555_5555_5535);
const CS6: f64 = f64::from_bits(0x3f56_c16b_edd9_e239);
/// Adding this rounds to a multiple of 1/128 and leaves the multiple in the low bits.
const BIG: f64 = f64::from_bits(0x42c8_0000_0000_0000);
/// Adding this rounds to an integer.
const TO_INT: f64 = f64::from_bits(0x4338_0000_0000_0000);
const BIG1: f64 = f64::from_bits(0x4358_0000_0000_0000);
/// 2/pi.
const HP_INV: f64 = f64::from_bits(0x3fe4_5f30_6dc9_c883);
/// pi/2 = HP0 + HP1, and pi/2 = MP1 + MP2 + PP3 + PP4 in shorter pieces.
const HP0: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
const HP1: f64 = f64::from_bits(0x3c91_a626_3314_5c07);
const MP1: f64 = f64::from_bits(0x3ff9_21fb_5800_0000);
const MP2: f64 = f64::from_bits(0xbe4d_de97_3c00_0000);
const PP3: f64 = f64::from_bits(0xbc8c_b3b3_9800_0000);
const PP4: f64 = f64::from_bits(0xbacd_747f_23e3_2ed7);
/// The second piece of pi/2 in `branred.c`, one bit longer than [`MP2`].
const BRANRED_MP2: f64 = f64::from_bits(0xbe4d_de97_4000_0000);
const SPLIT: f64 = 134_217_729.0;

/// The upper half of `|x|`, by which the ranges are told apart.
#[inline(always)]
fn high(x: f64) -> u32 {
    (x.to_bits() >> 32) as u32 & 0x7fff_ffff
}

/// (sin high, sin low, cos high, cos low) at the multiple of 1/128 held by `u`.
#[inline(always)]
fn table(u: f64) -> (f64, f64, f64, f64) {
    let k = (u.to_bits() as u32 as usize) * 4;
    let t = &SINCOS[k..k + 4];
    (f64::from_bits(t[0]), f64::from_bits(t[1]), f64::from_bits(t[2]), f64::from_bits(t[3]))
}

/// cos(x + dx) for |x| < 0.86.
#[inline(always)]
fn do_cos<M: MulAdd>(x: f64, dx: f64) -> f64 {
    let dx = if x < 0.0 { -dx } else { dx };
    let u = BIG + x.abs();
    let x = x.abs() - (u - BIG) + dx;
    let xx = x * x;
    let s = M::mul_add(x * xx, M::mul_add(xx, SN5, SN3), x);
    let c = xx * M::mul_add(xx, M::mul_add(xx, CS6, CS4), CS2);
    let (sn, ssn, cs, ccs) = table(u);
    let cor = M::mul_add(-s, ssn, ccs);
    let cor = M::mul_add(-cs, c, cor);
    let cor = M::mul_add(-sn, s, cor);
    cs + cor
}

/// sin(x + dx) for |x| < 0.86.
#[inline(always)]
fn do_sin<M: MulAdd>(x: f64, dx: f64) -> f64 {
    if x.abs() < 0.126 {
        let xx = x * x;
        let p = M::mul_add(S5, xx, S4);
        let p = M::mul_add(p, xx, S3);
        let p = M::mul_add(p, xx, S2);
        let p = M::mul_add(p, xx, S1);
        return x + M::mul_add(M::mul_add(p, x, -(0.5 * dx)), xx, dx);
    }
    let dx = if x <= 0.0 { -dx } else { dx };
    let u = BIG + x.abs();
    let r = x.abs() - (u - BIG);
    let xx = r * r;
    let s = r + M::mul_add(r * xx, M::mul_add(xx, SN5, SN3), dx);
    let c = M::mul_add(r, dx, xx * M::mul_add(xx, M::mul_add(xx, CS6, CS4), CS2));
    let (sn, ssn, cs, ccs) = table(u);
    let cor = M::mul_add(s, ccs, ssn);
    let cor = M::mul_add(-sn, c, cor);
    let cor = M::mul_add(cs, s, cor);
    (sn + cor).copysign(x)
}

/// x = n pi/2 + a + da for |x| < 105414350; gives (n, a, da).
#[inline(always)]
fn reduce<M: MulAdd>(x: f64) -> (u32, f64, f64) {
    let t = M::mul_add(x, HP_INV, TO_INT);
    let xn = t - TO_INT;
    let y = M::mul_add(-xn, MP2, M::mul_add(-xn, MP1, x));
    let t2 = M::mul_add(-xn, PP3, y);
    let da = M::mul_add(-xn, PP3, y - t2);
    let a = M::mul_add(-xn, PP4, t2);
    (t.to_bits() as u32 & 3, a, da + M::mul_add(-xn, PP4, t2 - a))
}

/// One half of [`reduce_large`]: 2/pi times a number of 26 bits, as an integer part and two fractions.
fn times_two_over_pi(x: f64) -> (f64, f64, f64) {
    let k = (((x.to_bits() >> 52) as i32 & 2047) - 450) / 24;
    let k = k.max(0) as usize;
    let mut scale = f64::from_bits(((1023 + 576 - k as u64 * 24) << 52) as u64);
    let mut r = [0.0; 6];
    for (i, r) in r.iter_mut().enumerate() {
        *r = x * f64::from_bits(TWO_OVER_PI[k + i]) * scale;
        scale *= f64::from_bits(0x3e70_0000_0000_0000);
    }
    let mut sum = 0.0;
    for r in &mut r[..3] {
        let s = (*r + TO_INT) - TO_INT;
        sum += s;
        *r -= s;
    }
    let mut t = r.iter().rev().fold(0.0, |t, r| t + r);
    let bb = r[1..].iter().fold(r[0] - t, |b, r| b + r);
    let s = (t + TO_INT) - TO_INT;
    sum += s;
    t -= s;
    let b = t + bb;
    let bb = (t - b) + bb;
    sum -= (sum + BIG1) - BIG1;
    (sum, b, bb)
}

/// `__branred`: x = n pi/2 + a + da for any finite x of at least 105414350.
#[cold]
fn reduce_large(x: f64) -> (u32, f64, f64) {
    let x = x * f64::from_bits(0x1a70_0000_0000_0000);
    let t = x * SPLIT;
    let x1 = t - (t - x);
    let (sum1, b1, bb1) = times_two_over_pi(x1);
    let (sum2, b2, bb2) = times_two_over_pi(x - x1);
    let mut sum = sum1 + sum2;
    let mut b = b1 + b2;
    let bb = if b1.abs() > b2.abs() { (b1 - b) + b2 } else { (b2 - b) + b1 };
    if b > 0.5 {
        b -= 1.0;
        sum += 1.0;
    } else if b < -0.5 {
        b += 1.0;
        sum -= 1.0;
    }
    let s = b + (bb + bb1 + bb2);
    let t = ((b - s) + bb) + (bb1 + bb2);
    let b = s * SPLIT;
    let t1 = b - (b - s);
    let t2 = s - t1;
    let b = s * HP0;
    let bb = (((t1 * MP1 - b) + t1 * BRANRED_MP2) + t2 * MP1) + (t2 * BRANRED_MP2 + s * HP1 + t * HP0);
    let s = b + bb;
    (sum as i32 as u32 & 3, s, (b - s) + bb)
}

/// sin(a + da + n pi/2).
#[inline(always)]
fn do_sincos<M: MulAdd>(a: f64, da: f64, n: u32) -> f64 {
    let r = if n & 1 != 0 { do_cos::<M>(a, da) } else { do_sin::<M>(a, da) };
    if n & 2 != 0 { -r } else { r }
}

#[inline(always)]
fn reduce_any<M: MulAdd>(x: f64, k: u32) -> (u32, f64, f64) {
    if k < 0x4199_21fb { reduce::<M>(x) } else { reduce_large(x) }
}

/// The sine alone, as `sin()` of the C library.
pub fn sin(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("fma") {
        // SAFETY: the processor has the FMA instructions, as just checked.
        return unsafe { sin_with_fma(x) };
    }
    sin_any(x)
}

/// [`sin_any`] compiled with FMA instructions: the same result, without a library call per multiply-add.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
fn sin_with_fma(x: f64) -> f64 {
    sin_any(x)
}

#[inline(always)]
fn sin_any(x: f64) -> f64 {
    let k = high(x);
    if k < 0x3e50_0000 {
        x
    } else if k < 0x3feb_6000 {
        do_sin::<Fused>(x, 0.0)
    } else if k < 0x4003_68fd {
        do_cos::<Fused>(HP0 - x.abs(), HP1).copysign(x)
    } else if k < 0x7ff0_0000 {
        let (n, a, da) = reduce_any::<Fused>(x, k);
        do_sincos::<Fused>(a, da, n)
    } else {
        x / x
    }
}

/// The cosine alone, as `cos()` of the C library.
pub fn cos(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("fma") {
        // SAFETY: the processor has the FMA instructions, as just checked.
        return unsafe { cos_with_fma(x) };
    }
    cos_any(x)
}

/// [`cos_any`] compiled with FMA instructions: the same result, without a library call per multiply-add.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
fn cos_with_fma(x: f64) -> f64 {
    cos_any(x)
}

#[inline(always)]
fn cos_any(x: f64) -> f64 {
    let k = high(x);
    if k < 0x3e40_0000 {
        1.0
    } else if k < 0x3feb_6000 {
        do_cos::<Fused>(x, 0.0)
    } else if k < 0x4003_68fd {
        let y = HP0 - x.abs();
        let a = y + HP1;
        do_sin::<Fused>(a, (y - a) + HP1)
    } else if k < 0x7ff0_0000 {
        let (n, a, da) = reduce_any::<Fused>(x, k);
        do_sincos::<Fused>(a, da, n + 1)
    } else {
        x / x
    }
}

/// Sine and cosine together, as `sincos()` of the C library. Not always equal to [`sin`] and [`cos`] to the last bit.
pub fn sin_cos(x: f64) -> (f64, f64) {
    let k = high(x);
    if k < 0x3e40_0000 {
        (x, 1.0)
    } else if k < 0x3feb_6000 {
        (do_sin::<Split>(x, 0.0), do_cos::<Split>(x, 0.0))
    } else if k < 0x4003_68fd {
        let y = HP0 - x.abs();
        let a = y + HP1;
        let da = (y - a) + HP1;
        (do_cos::<Split>(a, da).copysign(x), do_sin::<Split>(a, da))
    } else if k < 0x7ff0_0000 {
        let (n, a, da) = reduce_any::<Split>(x, k);
        (do_sincos::<Split>(a, da, n), do_sincos::<Split>(a, da, n + 1))
    } else {
        (x / x, x / x)
    }
}
