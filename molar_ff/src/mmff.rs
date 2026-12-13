//! MMFF94 and MMFF94s for explicit-H systems with known bond orders.
//! Access both variants through [crate::ForceFieldKind::prepare].
//! Typing and parameter sources are documented in assets/mmff.
mod assign;
mod charges;
mod energy;
mod params;
mod perception;
mod typing;

use crate::{
    ForceField, Minimizer,
    amber::{
        minimize::{MinimizeBuffers, project_gradient},
        *,
    },
};
use molar::prelude::*;

#[derive(Debug, thiserror::Error)]
pub enum MmffError {
    #[error("MMFF requires explicit bond orders")]
    MissingOrder,
    #[error(transparent)]
    Kekule(#[from] molar::KekulizeError),
    #[error("no MMFF type for atom {0} (Z={1})")]
    Untyped(usize, u8),
    #[error("missing MMFF {0} parameters for atoms {1:?}")]
    Missing(&'static str, Vec<usize>),
}

// Convert from mdyn/Å, Å and kcal/mol once. Coordinates stay in nm.
const UNIT: f64 = 4.184 * params::MDYNE_ANGSTROM_TO_KCAL_PER_MOL;
pub(crate) struct MmffModel {
    types: Vec<String>,
    charges: Vec<f64>,
    pub(crate) bonds: Vec<([usize; 2], f64, f64)>,
    pub(crate) angles: Vec<Angle>,
    pub(crate) torsions: Vec<([usize; 4], [f64; 3])>,
    pub(crate) oop: Vec<([usize; 4], f64)>,
    // R*, well depth, buffered Coulomb coefficient.
    pub(crate) pairs: Vec<([usize; 2], [f64; 3])>,
}
pub(crate) struct Angle {
    pub ids: [usize; 3],
    pub k: f64,
    pub theta: f64,
    pub linear: bool,
    pub coupling: [f64; 2],
    pub lengths: [f64; 2],
}

impl MmffModel {
    pub(crate) fn new(source: &System, static_variant: bool, eps: f64) -> Result<Self, MmffError> {
        let p = perception::Perception::new(source)?;
        let t = typing::typed(&p)?;
        let n = t.len();
        let charges = charges::charges_from_types(&p, &t)
            .into_iter()
            .map(|q| q / eps.sqrt())
            .collect();
        let mut m = Self {
            types: t.iter().map(u8::to_string).collect(),
            charges,
            bonds: vec![],
            angles: vec![],
            torsions: vec![],
            oop: vec![],
            pairs: vec![],
        };
        let mut lengths = std::collections::HashMap::new();
        for j in 0..n {
            for b in p.neighbours(j) {
                let k = b.atom;
                if j >= k {
                    continue;
                }
                let bond = assign::bond_parameters(&p, &t, j, k)
                    .ok_or_else(|| MmffError::Missing("bond", vec![j, k]))?;
                let r = bond.length * 0.1;
                lengths.insert((j, k), r);
                lengths.insert((k, j), r);
                m.bonds.push(([j, k], UNIT * 100. * bond.force_constant, r));
            }
        }
        let linear = |i: usize| params::properties(t[i]).is_some_and(|x| x.linear);
        for j in 0..n {
            let nb = p.neighbours(j);
            for (pos, a) in nb.iter().enumerate() {
                let i = a.atom;
                for b in &nb[pos + 1..] {
                    let k = b.atom;
                    let par = assign::angle_parameters(&p, &t, i, j, k)
                        .ok_or_else(|| MmffError::Missing("angle", vec![i, j, k]))?;
                    let coupling = assign::stretch_bend_parameters(&p, &t, i, j, k)
                        .map_or([0.; 2], |c| [c.first, c.second].map(|v| v * 10. * UNIT));
                    m.angles.push(Angle {
                        ids: [i, j, k],
                        k: UNIT * par.force_constant,
                        theta: par.angle.to_radians(),
                        linear: linear(j),
                        coupling,
                        lengths: [lengths[&(i, j)], lengths[&(j, k)]],
                    });
                }
            }
            if let [a, b, c] = nb {
                let around = [a.atom, b.atom, c.atom];
                if let Some(k) =
                    assign::out_of_plane(static_variant, &t, j, around).filter(|k| *k != 0.)
                {
                    for l in 0..3 {
                        m.oop.push((
                            [around[l], j, around[(l + 1) % 3], around[(l + 2) % 3]],
                            k * UNIT,
                        ));
                    }
                }
            }
        }
        for &([j, k], _, _) in &m.bonds {
            if linear(j) || linear(k) || p.order(j, k) == BondOrder::Triple {
                continue;
            }
            for a in p.neighbours(j) {
                for b in p.neighbours(k) {
                    let (i, l) = (a.atom, b.atom);
                    if i == k || l == j || i == l {
                        continue;
                    }
                    if let Some((_, v)) =
                        assign::torsion_parameters(static_variant, &p, &t, i, j, k, l)
                    {
                        m.torsions
                            .push(([i, j, k, l], [v.v1, v.v2, v.v3].map(|v| v * 4.184 * 0.5)));
                    }
                }
            }
        }
        // Shortest graph distance excludes 1-2, 1-3 and disconnected
        // pairs. MMFF scales only the electrostatic part of a 1-4 pair.
        let mut cache = std::collections::HashMap::new();
        for i in 0..n {
            let mut distance = vec![usize::MAX; n];
            distance[i] = 0;
            let mut q = std::collections::VecDeque::from([i]);
            while let Some(a) = q.pop_front() {
                for b in p.neighbours(a) {
                    if distance[b.atom] == usize::MAX {
                        distance[b.atom] = distance[a] + 1;
                        q.push_back(b.atom);
                    }
                }
            }
            for (j, &d) in distance[..i].iter().enumerate() {
                if d < 3 || d == usize::MAX {
                    continue;
                }
                let &(r, e) = cache
                    .entry((t[i], t[j]))
                    .or_insert_with(|| assign::van_der_waals(&t, i, j))
                    .as_ref()
                    .ok_or_else(|| MmffError::Missing("vdW", vec![i, j]))?;
                let qq = params::COULOMB_KCAL_ANGSTROM_PER_MOL
                    * 0.1
                    * 4.184
                    * m.charges[i]
                    * m.charges[j]
                    * if d == 3 {
                        params::ELECTROSTATIC_ONE_FOUR_SCALE
                    } else {
                        1.
                    };
                m.pairs.push(([i, j], [0.1 * r, 4.184 * e, qq]));
            }
        }
        Ok(m)
    }
}
impl ForceField for MmffModel {
    fn atom_types(&self) -> &[String] {
        &self.types
    }
    fn charges(&self) -> Vec<f64> {
        self.charges.clone()
    }
    fn equilibrium_bonds(&self) -> Vec<([usize; 2], f64)> {
        self.bonds.iter().map(|&(ids, _, r)| (ids, r)).collect()
    }
    fn equilibrium_angles(&self) -> Vec<([usize; 3], f64)> {
        self.angles.iter().map(|a| (a.ids, a.theta)).collect()
    }
    fn evaluate_movable(
        &self,
        x: &[[f64; 3]],
        movable: &[bool],
    ) -> Result<AmberEvaluation, EvaluationError> {
        let mut forces = vec![[0.; 3]; x.len()];
        let energy = self.compute(x, movable, &mut forces)?;
        Ok(AmberEvaluation { energy, forces })
    }
    fn minimizer(&self) -> Box<dyn Minimizer + '_> {
        Box::new(Worker {
            model: self,
            buffers: Default::default(),
            forces: vec![[0.; 3]; self.types.len()],
        })
    }
    #[cfg(all(feature = "gpu", not(target_arch = "wasm32")))]
    fn prepare_gpu(&self, ctx: &mut GpuContext, movable: &[bool]) -> anyhow::Result<GpuMinimizer> {
        ctx.prepare_mmff(self, movable)
    }
}
struct Worker<'a> {
    model: &'a MmffModel,
    buffers: MinimizeBuffers,
    forces: Vec<[f64; 3]>,
}
impl Minimizer for Worker<'_> {
    fn minimize(
        &mut self,
        x: &mut [[f64; 3]],
        mask: &[bool],
        opt: MinimizeOptions,
    ) -> Result<MinimizeResult, MinimizeError> {
        if x.len() != self.model.types.len() {
            return Err(EvaluationError::Size {
                expected: self.model.types.len(),
                actual: x.len(),
            }
            .into());
        }
        let stretches = self
            .model
            .bonds
            .iter()
            .flat_map(|&(ids, k, _)| ids.map(|i| (i, k / 3.)));
        self.buffers.run(
            x,
            mask,
            opt,
            stretches,
            |p, active, g| {
                let e = self.model.compute(p, mask, &mut self.forces)?;
                project_gradient(e, &self.forces, active, g)
            },
            |_, _, _| {},
        )
    }
}
