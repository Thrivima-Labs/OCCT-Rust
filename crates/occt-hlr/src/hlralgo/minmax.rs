//! Port of `HLRAlgo.{hxx,cxx}` and `HLRAlgo_EdgesBlock::MinMaxIndices`.

use std::f64::consts::PI;

/// `HLRAlgo_EdgesBlock::MinMaxIndices`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MinMaxIndices {
    pub min: [i32; 8],
    pub max: [i32; 8],
}

impl MinMaxIndices {
    pub fn minimize(&mut self, other: &MinMaxIndices) -> &mut Self {
        for i in 0..8 {
            if self.min[i] > other.min[i] {
                self.min[i] = other.min[i];
            }
            if self.max[i] > other.max[i] {
                self.max[i] = other.max[i];
            }
        }
        self
    }

    pub fn maximize(&mut self, other: &MinMaxIndices) -> &mut Self {
        for i in 0..8 {
            if self.min[i] < other.min[i] {
                self.min[i] = other.min[i];
            }
            if self.max[i] < other.max[i] {
                self.max[i] = other.max[i];
            }
        }
        self
    }
}

/// `HLRAlgo::UpdateMinMax`.
pub fn update_min_max(x: f64, y: f64, z: f64, min: &mut [f64; 16], max: &mut [f64; 16]) {
    let cosu0 = (0.0 * PI / 14.0).cos();
    let sinu0 = (0.0 * PI / 14.0).sin();
    let cosu1 = (1.0 * PI / 14.0).cos();
    let sinu1 = (1.0 * PI / 14.0).sin();
    let cosu2 = (2.0 * PI / 14.0).cos();
    let sinu2 = (2.0 * PI / 14.0).sin();
    let cosu3 = (3.0 * PI / 14.0).cos();
    let sinu3 = (3.0 * PI / 14.0).sin();
    let cosu4 = (4.0 * PI / 14.0).cos();
    let sinu4 = (4.0 * PI / 14.0).sin();
    let cosu5 = (5.0 * PI / 14.0).cos();
    let sinu5 = (5.0 * PI / 14.0).sin();
    let cosu6 = (6.0 * PI / 14.0).cos();
    let sinu6 = (6.0 * PI / 14.0).sin();

    let d = [
        cosu0 * x + sinu0 * y,
        sinu0 * x - cosu0 * y,
        cosu1 * x + sinu1 * y,
        sinu1 * x - cosu1 * y,
        cosu2 * x + sinu2 * y,
        sinu2 * x - cosu2 * y,
        cosu3 * x + sinu3 * y,
        sinu3 * x - cosu3 * y,
        cosu4 * x + sinu4 * y,
        sinu4 * x - cosu4 * y,
        cosu5 * x + sinu5 * y,
        sinu5 * x - cosu5 * y,
        cosu6 * x + sinu6 * y,
        sinu6 * x - cosu6 * y,
        z,
        z,
    ];

    for i in 0..16 {
        if min[i] > d[i] {
            min[i] = d[i];
        }
        if max[i] < d[i] {
            max[i] = d[i];
        }
    }
}

/// `HLRAlgo::EnlargeMinMax`.
pub fn enlarge_min_max(tol: f64, min: &mut [f64; 16], max: &mut [f64; 16]) {
    for i in 0..16 {
        min[i] -= tol;
        max[i] += tol;
    }
}

/// `HLRAlgo::InitMinMax`.
pub fn init_min_max(big: f64, min: &mut [f64; 16], max: &mut [f64; 16]) {
    for i in 0..16 {
        min[i] = big;
        max[i] = -big;
    }
}

/// `HLRAlgo::EncodeMinMax`.
pub fn encode_min_max(min: &MinMaxIndices, max: &MinMaxIndices, mm: &mut MinMaxIndices) {
    mm.min[0] = (min.min[1] & 0x00007fff) + ((min.min[0] & 0x00007fff) << 16);
    mm.max[0] = (max.min[1] & 0x00007fff) + ((max.min[0] & 0x00007fff) << 16);
    mm.min[1] = (min.min[3] & 0x00007fff) + ((min.min[2] & 0x00007fff) << 16);
    mm.max[1] = (max.min[3] & 0x00007fff) + ((max.min[2] & 0x00007fff) << 16);
    mm.min[2] = (min.min[5] & 0x00007fff) + ((min.min[4] & 0x00007fff) << 16);
    mm.max[2] = (max.min[5] & 0x00007fff) + ((max.min[4] & 0x00007fff) << 16);
    mm.min[3] = (min.min[7] & 0x00007fff) + ((min.min[6] & 0x00007fff) << 16);
    mm.max[3] = (max.min[7] & 0x00007fff) + ((max.min[6] & 0x00007fff) << 16);
    mm.min[4] = (min.max[1] & 0x00007fff) + ((min.max[0] & 0x00007fff) << 16);
    mm.max[4] = (max.max[1] & 0x00007fff) + ((max.max[0] & 0x00007fff) << 16);
    mm.min[5] = (min.max[3] & 0x00007fff) + ((min.max[2] & 0x00007fff) << 16);
    mm.max[5] = (max.max[3] & 0x00007fff) + ((max.max[2] & 0x00007fff) << 16);
    mm.min[6] = (min.max[5] & 0x00007fff) + ((min.max[4] & 0x00007fff) << 16);
    mm.max[6] = (max.max[5] & 0x00007fff) + ((max.max[4] & 0x00007fff) << 16);
    mm.min[7] = (min.max[7] & 0x00007fff) + ((min.max[6] & 0x00007fff) << 16);
    mm.max[7] = (max.max[7] & 0x00007fff) + ((max.max[6] & 0x00007fff) << 16);
}

/// `HLRAlgo::SizeBox`.
pub fn size_box(min: &MinMaxIndices, max: &MinMaxIndices) -> f64 {
    let mut s = (max.min[0] - min.min[0]) as f64;
    for i in 1..8 {
        s *= (max.min[i] - min.min[i]) as f64;
    }
    for i in 0..6 {
        s *= (max.max[i] - min.max[i]) as f64;
    }
    s
}

/// `HLRAlgo::DecodeMinMax`.
pub fn decode_min_max(mm: &MinMaxIndices, min: &mut MinMaxIndices, max: &mut MinMaxIndices) {
    min.min[0] = (mm.min[0] & 0x7fff0000) >> 16;
    max.min[0] = (mm.max[0] & 0x7fff0000) >> 16;
    min.min[1] = mm.min[0] & 0x00007fff;
    max.min[1] = mm.max[0] & 0x00007fff;
    min.min[2] = (mm.min[1] & 0x7fff0000) >> 16;
    max.min[2] = (mm.max[1] & 0x7fff0000) >> 16;
    min.min[3] = mm.min[1] & 0x00007fff;
    max.min[3] = mm.max[1] & 0x00007fff;
    min.min[4] = (mm.min[2] & 0x7fff0000) >> 16;
    max.min[4] = (mm.max[2] & 0x7fff0000) >> 16;
    min.min[5] = mm.min[2] & 0x00007fff;
    max.min[5] = mm.max[2] & 0x00007fff;
    min.min[6] = (mm.min[3] & 0x7fff0000) >> 16;
    max.min[6] = (mm.max[3] & 0x7fff0000) >> 16;
    min.min[7] = mm.min[3] & 0x00007fff;
    max.min[7] = mm.max[3] & 0x00007fff;
    min.max[0] = (mm.min[4] & 0x7fff0000) >> 16;
    max.max[0] = (mm.max[4] & 0x7fff0000) >> 16;
    min.max[1] = mm.min[4] & 0x00007fff;
    max.max[1] = mm.max[4] & 0x00007fff;
    min.max[2] = (mm.min[5] & 0x7fff0000) >> 16;
    max.max[2] = (mm.max[5] & 0x7fff0000) >> 16;
    min.max[3] = mm.min[5] & 0x00007fff;
    max.max[3] = mm.max[5] & 0x00007fff;
    min.max[4] = (mm.min[6] & 0x7fff0000) >> 16;
    max.max[4] = (mm.max[6] & 0x7fff0000) >> 16;
    min.max[5] = mm.min[6] & 0x00007fff;
    max.max[5] = mm.max[6] & 0x00007fff;
    min.max[6] = (mm.min[7] & 0x7fff0000) >> 16;
    max.max[6] = (mm.max[7] & 0x7fff0000) >> 16;
    min.max[7] = mm.min[7] & 0x00007fff;
    max.max[7] = mm.max[7] & 0x00007fff;
}

/// `HLRAlgo::AddMinMax`.
pub fn add_min_max(
    imin: &MinMaxIndices,
    imax: &MinMaxIndices,
    omin: &mut MinMaxIndices,
    omax: &mut MinMaxIndices,
) {
    omin.minimize(imin);
    omax.maximize(imax);
}
