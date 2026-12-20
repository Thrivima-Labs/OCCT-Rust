//! goldens/gp_quat.json (oracle/gp_quat.cpp): gp_GTrsf, gp_Quaternion, Euler sequences, SLerp/NLerp, gp_TrsfNLerp
//! and the quaternion forms of gp_Trsf.
mod common;
use common::{run, In, Out, Put, R, UNKNOWN};
use occt_gp::*;

struct G(GTrsf);
impl Put for G {
    fn put(&self, o: &mut Out) {
        let g = &self.0;
        o.0.push(g.form() as i32 as f64);
        g.vectorial_part().put(o);
        g.translation_part().put(o);
        for i in 1..=3 {
            for j in 1..=3 {
                o.0.push(g.value(i, j).unwrap());
            }
        }
    }
}
struct Q(Quaternion);
impl Put for Q {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.0.x, self.0.y, self.0.z, self.0.w]);
    }
}

fn gtrsf(i: &mut In) -> GTrsf {
    if i.f() == 0.0 {
        GTrsf::from(&i.trsf())
    } else {
        let (m, v) = (i.mat(), i.xyz());
        i.f();
        i.f();
        GTrsf::from_mat(m, v)
    }
}
fn quat(i: &mut In) -> Quaternion {
    Quaternion::new(i.f(), i.f(), i.f(), i.f())
}
fn euler(i: &mut In) -> EulerSequence {
    EulerSequence::from_i32(i.int()).unwrap()
}

fn eval(op: &str, i: &mut In) -> R {
    match op {
        "gtrsf_affinity" => {
            let (a1, a2, ratio) = (i.ax1(), i.ax2(), i.f());
            let (mut g1, mut g2) = (GTrsf::new(), GTrsf::new());
            g1.set_affinity_ax1(&a1, ratio);
            g2.set_affinity_ax2(&a2, ratio);
            out!(G(g1), G(g2))
        }
        "gtrsf_set_value" => {
            let (mut g, row, col, v) = (gtrsf(i), i.int(), i.int(), i.f());
            g.set_value(row, col, v)?;
            out!(G(g))
        }
        "gtrsf_set_translation_part" => {
            let (mut g, c) = (gtrsf(i), i.xyz());
            g.set_translation_part(&c);
            out!(G(g))
        }
        "gtrsf_set_vectorial_part" => {
            let (mut g, m) = (gtrsf(i), i.mat());
            g.set_vectorial_part(&m);
            out!(G(g))
        }
        "gtrsf_set_form" => {
            let mut g = gtrsf(i);
            g.set_form()?;
            out!(G(g))
        }
        "gtrsf_props" => {
            let g = gtrsf(i);
            out!(G(g), g.is_negative(), g.is_singular())
        }
        "gtrsf_trsf" => out!(gtrsf(i).trsf()?),
        "gtrsf_invert" => out!(G(gtrsf(i).inverted()?)),
        "gtrsf_multiply" => {
            let (g, h) = (gtrsf(i), gtrsf(i));
            let mut x = g;
            x.pre_multiply(&h);
            out!(G(g.multiplied(&h)), G(x))
        }
        "gtrsf_power" => {
            let (g, n) = (gtrsf(i), i.int());
            out!(G(g.powered(n)?))
        }
        "gtrsf_transforms" => {
            let (g, c) = (gtrsf(i), i.xyz());
            let mut p = c;
            g.transforms(&mut p);
            let (mut x, mut y, mut z) = (c.x, c.y, c.z);
            g.transforms_coords(&mut x, &mut y, &mut z);
            out!(p, x, y, z)
        }
        "quat_from_vectors" => {
            let (v1, v2, v3) = (i.vec(), i.vec(), i.vec());
            out!(Q(Quaternion::from_vectors(&v1, &v2)), Q(Quaternion::from_vectors_help(&v1, &v2, &v3)))
        }
        "quat_axis_angle" => {
            let (v, a) = (i.vec(), i.f());
            match Quaternion::from_axis_angle(&v, a) {
                Ok(q) => out!(Q(q)),
                // Release OCCT (No_Exception) divides 0 by 0 here instead of throwing; the port returns Err.
                Err(_) => {
                    assert_eq!(v.magnitude(), 0.0);
                    out!(f64::NAN, f64::NAN, f64::NAN, (0.5 * a).cos())
                }
            }
        }
        "quat_get_vector_and_angle" => {
            let q = quat(i);
            let (a, t) = q.get_vector_and_angle();
            out!(a, t, q.get_rotation_angle())
        }
        "quat_set_matrix" => out!(Q(Quaternion::from_mat(&i.mat()))),
        "quat_get_matrix" => out!(quat(i).get_matrix()),
        "quat_misc" => {
            let (q, p, u) = (quat(i), quat(i), i.vec());
            let mut s = q;
            s.stabilize_length();
            out!(
                Q(q.normalized()),
                Q(q.inverted()),
                Q(q.reversed()),
                Q(q.negated()),
                Q(q.multiplied(&p)),
                Q(q.added(&p)),
                Q(q.subtracted(&p)),
                Q(q.scaled(2.5)),
                q.dot(&p),
                q.norm(),
                q.square_norm(),
                q.is_equal(&p),
                q.is_equal(&q),
                q.multiply_vec(&u),
                Q(s)
            )
        }
        "quat_slerp" => {
            let (q, p, t) = (quat(i), quat(i), i.f());
            out!(Q(QuaternionSLerp::interpolate_once(&q, &p, t)), Q(QuaternionNLerp::interpolate_once(&q, &p, t)))
        }
        "quat_euler_set" => {
            let (o, a, b, c) = (euler(i), i.f(), i.f(), i.f());
            let mut x = Quaternion::default();
            x.set_euler_angles(o, a, b, c);
            out!(Q(x))
        }
        "quat_euler_get" => {
            let (e, o) = (quat(i), euler(i));
            let (x, y, z) = e.get_euler_angles(o);
            out!(x, y, z)
        }
        "trsf_quat" => {
            let (tr, q, u) = (i.trsf(), quat(i), i.vec());
            let (mut a, mut c, mut d) = (Trsf::new(), Trsf::new(), tr);
            a.set_rotation_quat(&q);
            c.set_transformation_quat(&q, &u);
            d.set_rotation_part(&q);
            let (ax, an) = tr.get_rotation_axis_angle();
            out!(a, c, d, Q(tr.get_rotation()), ax, an)
        }
        "trsf_nlerp" => {
            let (t1, t2, t) = (i.trsf(), i.trsf(), i.f());
            out!(TrsfNLerp::new(&t1, &t2).interpolate(t)?)
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn quat_matches_occt() {
    run("gp_quat", eval, |_| 0);
}
