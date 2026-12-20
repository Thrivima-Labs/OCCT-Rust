//! IntAna_Int3Pln (IntAna_Int3Pln.hxx/.lxx/.cxx): the point common to three planes (math_Gauss on their
//! coefficients).

use crate::error::{Error, Result};
use occt_gp::precision::REAL_SMALL;
use occt_gp::{Pln, Pnt};
use occt_math::{Gauss, Matrix, Vector};

/// IntAna_Int3Pln
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Int3Pln {
    done: bool,
    empt: bool,
    pnt: Pnt,
}

impl Default for Int3Pln {
    fn default() -> Self {
        Int3Pln { done: false, empt: true, pnt: Pnt::default() }
    }
}

impl Int3Pln {
    /// IntAna_Int3Pln(P1, P2, P3)
    pub fn new(p1: &Pln, p2: &Pln, p3: &Pln) -> Int3Pln {
        let mut s = Int3Pln::default();
        s.perform(p1, p2, p3);
        s
    }
    /// Perform(P1, P2, P3)
    pub fn perform(&mut self, p1: &Pln, p2: &Pln, p3: &Pln) {
        self.done = false;
        let mut m = Matrix::new(1, 3, 1, 3);
        let mut v = Vector::new(1, 3);
        for (i, p) in [p1, p2, p3].into_iter().enumerate() {
            let r = i as i32 + 1;
            let (a, b, c, d) = p.coefficients();
            *m.value_mut(r, 1) = a;
            *m.value_mut(r, 2) = b;
            *m.value_mut(r, 3) = c;
            *v.value_mut(r) = d;
        }
        // math_Gauss only fails on a non-square matrix, which this is not.
        match Gauss::new(&m, REAL_SMALL) {
            Ok(g) if g.is_done() => {
                self.empt = false;
                let mut x = -&v;
                let _ = g.solve_in_place(&mut x);
                self.pnt = Pnt::new(x.value(1), x.value(2), x.value(3));
            }
            _ => self.empt = true,
        }
        self.done = true;
    }
    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IsEmpty(): StdFail_NotDone when not done.
    #[inline]
    pub fn is_empty(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.empt)
    }
    /// Value(): StdFail_NotDone / Standard_DomainError when empty.
    #[inline]
    pub fn value(&self) -> Result<&Pnt> {
        if !self.done {
            return Err(Error::NotDone);
        }
        if self.empt {
            return Err(Error::Domain);
        }
        Ok(&self.pnt)
    }
}
