//! The Mirror/Rotate/Scale/Transform/Translate family shared by gp's curves and surfaces: each one moves the
//! positioning axis (`pos`) and scales its lengths by |S| (OCCT: `r *= S; if (r < 0) r = -r;`, which gives the same
//! bits as `r * |S|`).

macro_rules! impl_moves {
    ($T:ty, [$($len:ident),*]) => {
        impl $T {
            /// Mirror about a point.
            #[inline]
            pub fn mirror(&mut self, p: &$crate::Pnt) {
                self.pos.mirror(p);
            }
            #[inline]
            pub fn mirrored(&self, p: &$crate::Pnt) -> Self {
                let mut c = *self;
                c.mirror(p);
                c
            }
            /// Mirror about an axis.
            #[inline]
            pub fn mirror_ax1(&mut self, a1: &$crate::Ax1) {
                self.pos.mirror_ax1(a1);
            }
            #[inline]
            pub fn mirrored_ax1(&self, a1: &$crate::Ax1) -> Self {
                let mut c = *self;
                c.mirror_ax1(a1);
                c
            }
            /// Mirror about a plane.
            #[inline]
            pub fn mirror_ax2(&mut self, a2: &$crate::Ax2) {
                self.pos.mirror_ax2(a2);
            }
            #[inline]
            pub fn mirrored_ax2(&self, a2: &$crate::Ax2) -> Self {
                let mut c = *self;
                c.mirror_ax2(a2);
                c
            }
            #[inline]
            pub fn rotate(&mut self, a1: &$crate::Ax1, ang: f64) {
                self.pos.rotate(a1, ang);
            }
            #[inline]
            pub fn rotated(&self, a1: &$crate::Ax1, ang: f64) -> Self {
                let mut c = *self;
                c.rotate(a1, ang);
                c
            }
            #[inline]
            pub fn scale(&mut self, p: &$crate::Pnt, s: f64) {
                $( self.$len *= s; if self.$len < 0.0 { self.$len = -self.$len; } )*
                self.pos.scale(p, s);
            }
            #[inline]
            pub fn scaled(&self, p: &$crate::Pnt, s: f64) -> Self {
                let mut c = *self;
                c.scale(p, s);
                c
            }
            #[inline]
            pub fn transform(&mut self, t: &$crate::Trsf) {
                $( self.$len *= t.scale_factor(); if self.$len < 0.0 { self.$len = -self.$len; } )*
                self.pos.transform(t);
            }
            #[inline]
            pub fn transformed(&self, t: &$crate::Trsf) -> Self {
                let mut c = *self;
                c.transform(t);
                c
            }
            #[inline]
            pub fn translate(&mut self, v: &$crate::Vec3) {
                self.pos.translate(v);
            }
            #[inline]
            pub fn translated(&self, v: &$crate::Vec3) -> Self {
                let mut c = *self;
                c.translate(v);
                c
            }
            #[inline]
            pub fn translate_2p(&mut self, p1: &$crate::Pnt, p2: &$crate::Pnt) {
                self.pos.translate_2p(p1, p2);
            }
            #[inline]
            pub fn translated_2p(&self, p1: &$crate::Pnt, p2: &$crate::Pnt) -> Self {
                let mut c = *self;
                c.translate_2p(p1, p2);
                c
            }
        }
    };
}
