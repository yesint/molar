//! Halgren, J. Comput. Chem. 17 (1996), 490–519, MMFF.I, energy
//! expressions EB, EA, EBA, EOOP, ET, EvdW and EQ. The two variants differ
//! in parameters only. Bond offsets below use nm, angular offsets radians.
//! The shared energy report includes stretch-bend in angles, out-of-plane
//! in impropers and buffered 14-7 in the van der Waals (lennard_jones) slot.
use super::*;
type V = [f64; 3];
#[inline]
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
#[inline]
fn mul(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
#[inline]
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn bad(kind: TermKind, atoms: &[usize]) -> EvaluationError {
    EvaluationError::Degenerate {
        kind,
        atoms: atoms.to_vec(),
    }
}

impl MmffModel {
    pub(super) fn compute(
        &self,
        x: &[V],
        mask: &[bool],
        force: &mut [V],
    ) -> Result<AmberEnergy, EvaluationError> {
        if x.len() != self.types.len() {
            return Err(EvaluationError::Size {
                expected: self.types.len(),
                actual: x.len(),
            });
        }
        if mask.len() != x.len() {
            return Err(EvaluationError::MaskSize {
                expected: x.len(),
                actual: mask.len(),
            });
        }
        if let Some(i) = x.iter().position(|v| v.iter().any(|a| !a.is_finite())) {
            return Err(EvaluationError::NonFinite(i));
        }
        let mut e = AmberEnergy::default();
        force.fill([0.; 3]);
        // Accumulate gradients. Convert to forces once at the end.
        let mut add = |i: usize, v: V| {
            for (a, b) in force[i].iter_mut().zip(v) {
                *a += b
            }
        };
        for &([i, j], k, r0) in &self.bonds {
            if !mask[i] && !mask[j] {
                continue;
            }
            let u = sub(x[i], x[j]);
            let r = dot(u, u).sqrt();
            if r < 1e-12 {
                return Err(bad(TermKind::Bond, &[i, j]));
            }
            let d = r - r0;
            let c = 10. * params::BOND_CUBIC * d;
            e.bonded.bonds += 0.5 * k * d * d * (1. + c + params::BOND_QUARTIC * c * c);
            let g = mul(
                u,
                k * d * (1. + 1.5 * c + 2. * params::BOND_QUARTIC * c * c) / r,
            );
            add(i, g);
            add(j, mul(g, -1.));
        }
        for a in &self.angles {
            let [i, j, k] = a.ids;
            if !mask[i] && !mask[j] && !mask[k] {
                continue;
            }
            let (u, v) = (sub(x[i], x[j]), sub(x[k], x[j]));
            let (r, s) = (dot(u, u).sqrt(), dot(v, v).sqrt());
            if r.min(s) < 1e-12 {
                return Err(bad(TermKind::Angle, &a.ids));
            }
            let (u, v) = (mul(u, 1. / r), mul(v, 1. / s));
            let co = dot(u, v).clamp(-1., 1.);
            let (dc, dr, ds) = if a.linear {
                e.bonded.angles += a.k * (1. + co);
                (a.k, 0., 0.)
            } else {
                let sn = (1. - co * co).max(0.).sqrt();
                if sn < 1e-12 {
                    return Err(bad(TermKind::Angle, &a.ids));
                }
                let d = co.acos() - a.theta;
                let c = params::ANGLE_CUBIC * d.to_degrees();
                let [b1, b2] = a.coupling;
                let h = b1 * (r - a.lengths[0]) + b2 * (s - a.lengths[1]);
                e.bonded.angles += 0.5 * a.k * d * d * (1. + c) + h * d;
                (-(a.k * d * (1. + 1.5 * c) + h) / sn, b1 * d, b2 * d)
            };
            let gi = sub(mul(v, dc / r), mul(u, co * dc / r - dr));
            let gk = sub(mul(u, dc / s), mul(v, co * dc / s - ds));
            add(i, gi);
            add(k, gk);
            add(j, sub(mul(gi, -1.), gk));
        }
        for &([i, j, k, l], [v1, v2, v3]) in &self.torsions {
            if !mask[i] && !mask[j] && !mask[k] && !mask[l] {
                continue;
            }
            let (a, b, c) = (sub(x[j], x[i]), sub(x[k], x[j]), sub(x[l], x[k]));
            let (m, n) = (cross(a, b), cross(b, c));
            let (mm, nn, bb) = (dot(m, m), dot(n, n), dot(b, b));
            if mm.min(nn) < 1e-28 || bb < 1e-24 {
                return Err(bad(TermKind::Proper, &[i, j, k, l]));
            }
            let inv = 1. / (mm * nn).sqrt();
            let co = (dot(m, n) * inv).clamp(-1., 1.);
            let sn = bb.sqrt() * dot(a, n) * inv;
            // Chebyshev expansion of the three Fourier terms.
            e.bonded.propers +=
                v1 * (1. + co) + 2. * v2 * (1. - co * co) + v3 * (1. + co * (4. * co * co - 3.));
            let t = -sn * (v1 - 4. * v2 * co + v3 * (12. * co * co - 3.)) * bb.sqrt();
            let gi = mul(m, -t / mm);
            let gl = mul(n, t / nn);
            let h = sub(mul(gi, dot(a, b) / bb), mul(gl, dot(c, b) / bb));
            add(i, gi);
            add(l, gl);
            add(j, sub(mul(gi, -1.), h));
            add(k, sub(h, gl));
        }
        for &([i, j, k, l], q) in &self.oop {
            if !mask[i] && !mask[j] && !mask[k] && !mask[l] {
                continue;
            }
            let (u, v, w) = (sub(x[i], x[j]), sub(x[k], x[j]), sub(x[l], x[j]));
            let n = cross(u, v);
            let (nn, ww) = (dot(n, n), dot(w, w));
            if nn < 1e-28 || ww < 1e-24 {
                return Err(bad(TermKind::Improper, &[i, j, k, l]));
            }
            let inv = 1. / (nn * ww).sqrt();
            let sn = (dot(n, w) * inv).clamp(-1., 1.);
            let chi = sn.asin();
            e.bonded.impropers += 0.5 * q * chi * chi;
            let t = q * chi / (1. - sn * sn).max(1e-24).sqrt();
            let dn = sub(mul(w, t * inv), mul(n, t * sn / nn));
            let gl = sub(mul(n, t * inv), mul(w, t * sn / ww));
            let gi = cross(v, dn);
            let gk = cross(dn, u);
            add(i, gi);
            add(k, gk);
            add(l, gl);
            add(j, sub(sub(mul(gi, -1.), gk), gl));
        }
        for &([i, j], [r0, eps, qq]) in &self.pairs {
            if !mask[i] && !mask[j] {
                continue;
            }
            let u = sub(x[i], x[j]);
            let r = dot(u, u).sqrt();
            if r < 1e-12 {
                return Err(EvaluationError::CoincidentNonbonded { atoms: [i, j] });
            }
            let t = r / r0;
            let den = 1. / (t + 0.07);
            let h = eps * (params::VDW_NEAR_BUFFER * den).powi(7);
            let t6 = t.powi(6);
            let b = 1. / (t6 * t + 0.12);
            let lj = h * (params::VDW_FAR_BUFFER * b - 2.);
            let inv = 1. / (r + 0.1 * params::ELECTROSTATIC_BUFFER_ANGSTROM);
            let el = qq * inv;
            e.nonbonded.lennard_jones += lj;
            e.nonbonded.coulomb += el;
            let grad = -7. * (lj * den + params::VDW_FAR_BUFFER * h * b * b * t6) / r0 - el * inv;
            let g = mul(u, grad / r);
            add(i, g);
            add(j, mul(g, -1.));
        }
        if !e.total().is_finite() || force.iter().flatten().any(|x| !x.is_finite()) {
            return Err(EvaluationError::Overflow);
        }
        for g in force {
            *g = mul(*g, -1.);
        }
        Ok(e)
    }
}
