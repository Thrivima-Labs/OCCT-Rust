// Copyright (c) 1996-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/BlendFunc_Tensor.{hxx,lxx,cxx}`.

use occt_math::{Matrix, Vector};

use crate::error::{Error, Result};

/// Used to store the "gradient of gradient" (1-based indexing matching OCCT).
#[derive(Clone, Debug, PartialEq)]
pub struct BlendFuncTensor {
    tab: Vec<f64>,
    nbrow: usize,
    nbcol: usize,
    nbmat: usize,
    nbmtcl: usize,
}

impl BlendFuncTensor {
    /// `BlendFunc_Tensor::BlendFunc_Tensor(NbRow, NbCol, NbMat)`.
    pub fn new(nb_row: i32, nb_col: i32, nb_mat: i32) -> Self {
        let nr = nb_row.max(0) as usize;
        let nc = nb_col.max(0) as usize;
        let nm = nb_mat.max(0) as usize;
        Self {
            tab: vec![0.0; nr * nc * nm],
            nbrow: nr,
            nbcol: nc,
            nbmat: nm,
            nbmtcl: nm * nc,
        }
    }

    /// `BlendFunc_Tensor::Init(InitialValue)`.
    pub fn init(&mut self, initial_value: f64) {
        self.tab.fill(initial_value);
    }

    #[inline]
    fn idx(&self, row: i32, col: i32, mat: i32) -> usize {
        ((mat - 1) + (self.nbmat as i32) * (col - 1) + (self.nbmtcl as i32) * (row - 1)) as usize
    }

    /// `BlendFunc_Tensor::Value(Row, Col, Mat)` (1-based).
    #[inline]
    pub fn value(&self, row: i32, col: i32, mat: i32) -> Result<f64> {
        if row < 1
            || row > self.nbrow as i32
            || col < 1
            || col > self.nbcol as i32
            || mat < 1
            || mat > self.nbmat as i32
        {
            return Err(Error::OutOfRange("BlendFunc_Tensor::Value"));
        }
        Ok(self.tab[self.idx(row, col, mat)])
    }

    /// Unchecked read matching `BlendFunc_Tensor.lxx` inline accessor.
    #[inline]
    pub fn value_unchecked(&self, row: i32, col: i32, mat: i32) -> f64 {
        self.tab[self.idx(row, col, mat)]
    }

    /// `BlendFunc_Tensor::ChangeValue(Row, Col, Mat)` (1-based).
    #[inline]
    pub fn change_value(&mut self, row: i32, col: i32, mat: i32) -> Result<&mut f64> {
        if row < 1
            || row > self.nbrow as i32
            || col < 1
            || col > self.nbcol as i32
            || mat < 1
            || mat > self.nbmat as i32
        {
            return Err(Error::OutOfRange("BlendFunc_Tensor::ChangeValue"));
        }
        let i = self.idx(row, col, mat);
        Ok(&mut self.tab[i])
    }

    /// Set value at 1-based `(row, col, mat)`.
    #[inline]
    pub fn set_value(&mut self, row: i32, col: i32, mat: i32, val: f64) {
        let i = self.idx(row, col, mat);
        self.tab[i] = val;
    }

    /// `BlendFunc_Tensor::Multiply(Right, Product)`.
    pub fn multiply(&self, right: &Vector, product: &mut Matrix) {
        for i in 1..=(self.nbrow as i32) {
            for j in 1..=(self.nbcol as i32) {
                let mut somme = 0.0;
                for k in 1..=(self.nbmat as i32) {
                    somme += self.value_unchecked(i, j, k) * right.value(k);
                }
                *product.value_mut(i, j) = somme;
            }
        }
    }

    pub fn nb_rows(&self) -> usize {
        self.nbrow
    }
    pub fn nb_cols(&self) -> usize {
        self.nbcol
    }
    pub fn nb_mats(&self) -> usize {
        self.nbmat
    }
}
