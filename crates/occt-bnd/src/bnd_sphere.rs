//! Bnd_Sphere (FoundationClasses/TKMath/Bnd/Bnd_Sphere.hxx/.cxx).

use occt_gp::XYZ;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BndSphere {
    pub center: XYZ,
    pub radius: f64,
    pub is_valid: bool,
    pub u: i32,
    pub v: i32,
}

impl Default for BndSphere {
    fn default() -> Self {
        Self { center: XYZ::new(0.0, 0.0, 0.0), radius: 0.0, is_valid: false, u: 0, v: 0 }
    }
}

impl BndSphere {
    pub fn new(center: XYZ, radius: f64, u: i32, v: i32) -> Self {
        Self { center, radius, is_valid: false, u, v }
    }
    /// SquareDistances: (min, max).
    pub fn square_distances(&self, p: &XYZ) -> (f64, f64) {
        let mut max = p.subtracted(self.center).square_modulus();
        let r2 = self.radius * self.radius;
        let min = if max < r2 { 0.0 } else { max - r2 };
        max += r2;
        (min, max)
    }
    /// Distances: (min, max).
    pub fn distances(&self, p: &XYZ) -> (f64, f64) {
        let mut max = p.subtracted(self.center).modulus();
        let min = if max - self.radius < 0.0 { 0.0 } else { max - self.radius };
        max += self.radius;
        (min, max)
    }
    /// Project: (projection, distance, inside); always succeeds.
    pub fn project(&self, node: &XYZ) -> (XYZ, f64, bool) {
        (self.center, node.subtracted(self.center).modulus(), true)
    }
    pub fn distance(&self, node: &XYZ) -> f64 {
        node.subtracted(self.center).modulus()
    }
    pub fn square_distance(&self, node: &XYZ) -> f64 {
        node.subtracted(self.center).square_modulus()
    }
    pub fn add(&mut self, o: &BndSphere) {
        if self.radius < 0.0 {
            *self = *o;
            return;
        }
        let dist = self.center.subtracted(o.center).modulus();
        if self.radius + dist <= o.radius {
            *self = *o;
            return;
        }
        if o.radius + dist <= self.radius {
            return;
        }
        let r = (dist + self.radius + o.radius) * 0.5;
        let par = (r - self.radius) / dist;
        self.center = self.center.multiplied(1.0 - par).added(o.center.multiplied(par));
        self.radius = r;
        self.is_valid = false;
    }
    pub fn is_out(&self, o: &BndSphere) -> bool {
        self.center.subtracted(o.center).square_modulus() > (self.radius + o.radius) * (self.radius + o.radius)
    }
    /// IsOut(thePnt, theMaxDist): may lower `max_dist`.
    pub fn is_out_pnt(&self, p: &XYZ, max_dist: &mut f64) -> bool {
        let (cmin, cmax) = self.distances(p);
        if cmin > *max_dist {
            return true;
        }
        if self.is_valid && cmax < *max_dist {
            *max_dist = cmax;
        }
        false
    }
    pub fn square_extent(&self) -> f64 {
        4.0 * self.radius * self.radius
    }
}
