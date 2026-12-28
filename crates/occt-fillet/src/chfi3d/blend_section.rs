// This file is part of occt-rs.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Edge blends whose cross-section is not a circle: conic, elliptic (asymmetric), curvature
//! continuous, or a Bézier section of the caller's own.
//!
//! OCCT's `ChFi3d` only rolls a ball, so every section it makes is circular (`ChFi3d_Rational`,
//! `QuasiAngular` and `Polynomial` are three approximations of that same circle). This module is
//! not a port: see "Deliberate departures" in `docs/STATUS.md`.
//!
//! A section is given in contact coordinates `(a, b)`: the point `corner + a·d1·w1 + b·d2·w2`,
//! where `w1`/`w2` run from the edge along the first/second face, square to the edge, and `d1`/`d2`
//! are the setbacks. Every section runs from `(1, 0)`, its contact with the first face, to `(0, 1)`,
//! its contact with the second. Because the map from contact coordinates to the section plane is
//! affine, a rational Bézier section keeps its weights and its tangency and zero-curvature
//! conditions at the contacts for any dihedral angle and any pair of setbacks.

use crate::error::{Error, Result};

/// Cross-section of an edge blend between its two contacts.
#[derive(Clone, Debug, PartialEq)]
pub enum BlendSection {
    /// A conic tangent to both faces at the contacts. `rho ∈ (0, 1)` is where the conic crosses the
    /// line from the edge's point to the middle of the chord, as a fraction of the way from the chord:
    /// 0.5 is a parabola, below it an ellipse, above it a hyperbola.
    Conic { rho: f64 },
    /// The affine image of the circular round: with equal setbacks it is the circular round of radius
    /// `d·tan(θ/2)`; with unequal setbacks at a square edge it is the quarter ellipse with semi-axes
    /// `d1` and `d2`.
    Elliptic,
    /// Curvature-continuous (G2) to both faces: the quartic Bézier whose first three poles lie on
    /// the first face and last three on the second, `(1,0), (½,0), (0,0), (0,½), (0,1)`. It has no
    /// curvature at either contact.
    Curvature,
    /// A Bézier section of the caller's own in contact coordinates. It must start at `(1, 0)`, end at
    /// `(0, 1)`, have its second pole on the first face (`b = 0`) and its second-to-last on the second
    /// (`a = 0`) so it is tangent to both, and keep every pole in `a, b ≥ 0`. Weights, if given, make
    /// it rational and must all be positive.
    Bezier { poles: Vec<(f64, f64)>, weights: Option<Vec<f64>> },
}

/// A section's control net in contact coordinates.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct SectionNet {
    pub poles: Vec<(f64, f64)>,
    pub weights: Option<Vec<f64>>,
}

impl SectionNet {
    /// The same curve seen with the faces exchanged: coordinates swapped and run in reverse, so it
    /// still starts at `(1, 0)`, now on the other face.
    pub(crate) fn swapped(&self) -> SectionNet {
        SectionNet {
            poles: self.poles.iter().rev().map(|&(a, b)| (b, a)).collect(),
            weights: self.weights.as_ref().map(|w| w.iter().rev().copied().collect()),
        }
    }
}

impl BlendSection {
    /// Check the section's own parameters (independent of any edge).
    pub fn validate(&self) -> Result<()> {
        match self {
            BlendSection::Conic { rho } => {
                if !rho.is_finite() || *rho <= 1e-6 || *rho >= 1.0 - 1e-6 {
                    return Err(Error::Domain("conic blend rho must lie strictly between 0 and 1"));
                }
                Ok(())
            }
            BlendSection::Elliptic | BlendSection::Curvature => Ok(()),
            BlendSection::Bezier { poles, weights } => {
                let n = poles.len();
                if !(3..=26).contains(&n) {
                    return Err(Error::Domain("Bézier blend section needs 3 to 26 poles"));
                }
                const EPS: f64 = 1e-12;
                let near = |p: (f64, f64), q: (f64, f64)| (p.0 - q.0).abs() <= EPS && (p.1 - q.1).abs() <= EPS;
                if !near(poles[0], (1.0, 0.0)) || !near(poles[n - 1], (0.0, 1.0)) {
                    return Err(Error::Domain("Bézier blend section must run from (1, 0) to (0, 1)"));
                }
                if poles[1].1.abs() > EPS || poles[1].0 >= 1.0 - EPS {
                    return Err(Error::Domain(
                        "Bézier blend section must leave (1, 0) along the first face, toward the edge",
                    ));
                }
                if poles[n - 2].0.abs() > EPS || poles[n - 2].1 >= 1.0 - EPS {
                    return Err(Error::Domain(
                        "Bézier blend section must reach (0, 1) along the second face, from the edge",
                    ));
                }
                if poles.iter().any(|&(a, b)| !a.is_finite() || !b.is_finite() || a < -EPS || b < -EPS) {
                    return Err(Error::Domain("Bézier blend section poles must lie in a, b ≥ 0"));
                }
                if let Some(w) = weights {
                    if w.len() != n || w.iter().any(|&x| !x.is_finite() || x <= 0.0) {
                        return Err(Error::Domain(
                            "Bézier blend section weights must be positive, one per pole",
                        ));
                    }
                }
                Ok(())
            }
        }
    }

    /// Control net for an edge whose faces meet at interior angle `theta` (radians, the angle
    /// between `w1` and `w2`).
    pub(crate) fn net(&self, theta: f64) -> Result<SectionNet> {
        self.validate()?;
        let conic = |w: f64| SectionNet {
            poles: vec![(1.0, 0.0), (0.0, 0.0), (0.0, 1.0)],
            weights: Some(vec![1.0, w, 1.0]),
        };
        Ok(match self {
            BlendSection::Conic { rho } => conic(rho / (1.0 - rho)),
            // The circular round's arc turns through π − θ; as a rational quadratic on the contacts
            // and the corner its middle weight is cos((π − θ)/2) = sin(θ/2).
            BlendSection::Elliptic => {
                if !theta.is_finite() || theta <= 1e-6 || theta >= std::f64::consts::PI - 1e-6 {
                    return Err(Error::Domain("elliptic blend needs faces meeting at an angle"));
                }
                conic(occt_libm::sin(0.5 * theta))
            }
            BlendSection::Curvature => SectionNet {
                poles: vec![(1.0, 0.0), (0.5, 0.0), (0.0, 0.0), (0.0, 0.5), (0.0, 1.0)],
                weights: None,
            },
            BlendSection::Bezier { poles, weights } => SectionNet {
                poles: poles.clone(),
                weights: weights.clone(),
            },
        })
    }
}

/// The surface a variable-radius fillet makes from its rolling balls.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum VariableSection {
    /// OCCT's `BlendFunc_EvolRad`: in each plane square to the spine, the circle of the ball whose
    /// centre lies in that plane. Tangent to both faces, but not to the balls once the radius varies.
    #[default]
    SpineNormal,
    /// The envelope of the same balls: the surface every ball touches. For a radius linear along a
    /// straight edge between two planes it is a right circular cone. Not in OCCT.
    Envelope,
}

/// The corner where two rounds of one convexity meet across a sharp edge of the other, as at the top of
/// the inside corner of an L. Not in OCCT, which has one answer.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CornerStyle {
    /// Each round runs on past the end of its edge, and the two are trimmed against each other.
    #[default]
    Miter,
    /// The ball swings round the end of the sharp edge from one round to the other: a piece of a torus.
    Ball,
}

/// A non-circular blend on one edge: the section and its setbacks.
#[derive(Clone, Debug)]
pub struct SectionBlend {
    pub section: BlendSection,
    /// Setback on `ref_face` (or on the edge's first face when `ref_face` is `None`).
    pub d1: f64,
    /// Setback on the other face.
    pub d2: f64,
    /// The face `d1` is measured on and the section's first contact lies on.
    pub ref_face: Option<occt_topo::Face>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validates_sections() {
        assert!(BlendSection::Conic { rho: 0.5 }.validate().is_ok());
        assert!(BlendSection::Conic { rho: 1.0 }.validate().is_err());
        assert!(BlendSection::Conic { rho: 0.0 }.validate().is_err());
        let ok = BlendSection::Bezier {
            poles: vec![(1.0, 0.0), (0.4, 0.0), (0.0, 0.4), (0.0, 1.0)],
            weights: None,
        };
        assert!(ok.validate().is_ok());
        let not_tangent = BlendSection::Bezier {
            poles: vec![(1.0, 0.0), (0.4, 0.1), (0.0, 0.4), (0.0, 1.0)],
            weights: None,
        };
        assert!(not_tangent.validate().is_err());
        let bad_end = BlendSection::Bezier {
            poles: vec![(1.0, 0.0), (0.4, 0.0), (0.0, 0.4), (0.0, 0.9)],
            weights: None,
        };
        assert!(bad_end.validate().is_err());
        let bad_w = BlendSection::Bezier {
            poles: vec![(1.0, 0.0), (0.0, 0.0), (0.0, 1.0)],
            weights: Some(vec![1.0, -1.0, 1.0]),
        };
        assert!(bad_w.validate().is_err());
    }

    #[test]
    fn elliptic_at_a_square_edge_is_the_circular_weight() {
        let net = BlendSection::Elliptic.net(std::f64::consts::FRAC_PI_2).unwrap();
        let w = net.weights.unwrap()[1];
        assert!((w - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
        // rho of the circular round, √2 − 1.
        assert!((w / (1.0 + w) - (2f64.sqrt() - 1.0)).abs() < 1e-15);
    }

    #[test]
    fn swapping_faces_keeps_the_section_a_valid_one() {
        let sec = BlendSection::Bezier {
            poles: vec![(1.0, 0.0), (0.3, 0.0), (0.0, 0.2), (0.0, 0.6), (0.0, 1.0)],
            weights: Some(vec![1.0, 2.0, 3.0, 4.0, 5.0]),
        };
        let sw = sec.net(1.0).unwrap().swapped();
        assert_eq!(sw.poles, vec![(1.0, 0.0), (0.6, 0.0), (0.2, 0.0), (0.0, 0.3), (0.0, 1.0)]);
        assert_eq!(sw.weights, Some(vec![5.0, 4.0, 3.0, 2.0, 1.0]));
        let back = BlendSection::Bezier { poles: sw.poles.clone(), weights: sw.weights.clone() };
        assert!(back.validate().is_ok());
    }
}
