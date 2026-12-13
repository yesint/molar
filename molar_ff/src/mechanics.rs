//! Common molecular mechanics interface. Models are immutable and can be
//! shared between workers. Each worker keeps a separate minimization history.
use crate::{
    ApplyCharges, ChargeModel, FFType,
    amber::*,
    mmff::{MmffError, MmffModel},
};
use molar::prelude::*;

/// Energy contributions in kJ/mol. For MMFF, angles include stretch-bend
/// and impropers contain the out-of-plane contribution.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Energy {
    pub bonded: BondedEnergy,
    pub nonbonded: NonbondedEnergy,
}
impl Energy {
    /// Lennard-Jones for GAFF or buffered 14-7 for MMFF.
    pub fn van_der_waals(self) -> f64 {
        self.nonbonded.lennard_jones
    }
    pub fn total(self) -> f64 {
        self.bonded.total() + self.nonbonded.total()
    }
}
#[derive(Clone, Debug)]
pub struct Evaluation {
    pub energy: Energy,
    pub forces: Vec<[f64; 3]>,
}

/// Fully parameterized choices. FFType remains the GAFF atom typing API.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ForceFieldKind {
    Gaff,
    Gaff2,
    Mmff94,
    Mmff94s,
}

#[derive(Debug, thiserror::Error)]
pub enum ForceFieldError {
    #[error("relative permittivity must be finite and at least one")]
    Dielectric,
    #[error(transparent)]
    Charge(#[from] crate::ChargeError),
    #[error(transparent)]
    Amber(#[from] AmberError),
    #[error(transparent)]
    Mmff(#[from] MmffError),
}

impl ForceFieldKind {
    /// Assign types, charges and interaction parameters once, in source atom order.
    /// Input must have explicit hydrogens, bond orders and formal charges.
    /// The dielectric divides electrostatic energies only. No solvent model is applied.
    pub fn prepare(
        self,
        source: &System,
        dielectric: f64,
    ) -> Result<Box<dyn ForceField>, ForceFieldError> {
        if !dielectric.is_finite() || dielectric < 1. {
            return Err(ForceFieldError::Dielectric);
        }
        match self {
            Self::Gaff | Self::Gaff2 => {
                let mut top = source.topology().clone();
                top.apply_charges(ChargeModel::Espaloma)?;
                // Cornell et al., JACS 117 (1995), eq. 1. Scale each charge
                // by 1/sqrt(epsilon) so every Coulomb product scales as 1/epsilon.
                for mut a in top.iter_atoms_mut() {
                    a.set_charge(a.get_charge() / dielectric.sqrt() as Float);
                }
                let ff = if self == Self::Gaff2 {
                    FFType::Gaff2
                } else {
                    FFType::Gaff
                };
                Ok(Box::new(AmberModel::gaff(
                    &top,
                    ff,
                    NonbondedOptions::default(),
                )?))
            }
            Self::Mmff94 | Self::Mmff94s => Ok(Box::new(MmffModel::new(
                source,
                self == Self::Mmff94s,
                dielectric,
            )?)),
        }
    }
}

/// All lengths are in nm, angles in radians, energies in kJ/mol and
/// forces in kJ/mol/nm. The mask excludes terms involving only fixed atoms.
pub trait ForceField: Send + Sync {
    fn atom_types(&self) -> &[String];
    /// Effective charges in e, including the factor 1/sqrt(dielectric).
    fn charges(&self) -> Vec<f64>;
    fn equilibrium_bonds(&self) -> Vec<([usize; 2], f64)>;
    fn equilibrium_angles(&self) -> Vec<([usize; 3], f64)>;
    fn evaluate_movable(
        &self,
        x: &[[f64; 3]],
        movable: &[bool],
    ) -> Result<Evaluation, EvaluationError>;
    fn evaluate(&self, x: &[[f64; 3]]) -> Result<Evaluation, EvaluationError> {
        self.evaluate_movable(x, &vec![true; x.len()])
    }
    fn minimizer(&self) -> Box<dyn Minimizer + '_>;
    fn minimize(
        &self,
        x: &mut [[f64; 3]],
        movable: &[bool],
        opt: MinimizeOptions,
    ) -> Result<MinimizeResult, MinimizeError> {
        self.minimizer().minimize(x, movable, opt)
    }
    #[cfg(all(feature = "gpu", not(target_arch = "wasm32")))]
    fn prepare_gpu(&self, ctx: &mut GpuContext, movable: &[bool]) -> anyhow::Result<GpuMinimizer>;
}
pub trait Minimizer: Send {
    fn minimize(
        &mut self,
        x: &mut [[f64; 3]],
        movable: &[bool],
        opt: MinimizeOptions,
    ) -> Result<MinimizeResult, MinimizeError>;
}
impl ForceField for AmberModel {
    fn atom_types(&self) -> &[String] {
        self.bonded().atom_types()
    }
    fn charges(&self) -> Vec<f64> {
        self.nonbonded().atoms().iter().map(|a| a.charge).collect()
    }
    fn equilibrium_bonds(&self) -> Vec<([usize; 2], f64)> {
        self.bonded()
            .bonds()
            .iter()
            .map(|b| (b.atoms, b.parameter.length))
            .collect()
    }
    fn equilibrium_angles(&self) -> Vec<([usize; 3], f64)> {
        self.bonded()
            .angles()
            .iter()
            .map(|a| (a.atoms, a.parameter.angle))
            .collect()
    }
    fn evaluate_movable(
        &self,
        x: &[[f64; 3]],
        movable: &[bool],
    ) -> Result<Evaluation, EvaluationError> {
        AmberModel::evaluate_movable(self, x, movable)
    }
    fn minimizer(&self) -> Box<dyn Minimizer + '_> {
        Box::new(AmberModel::minimizer(self))
    }
    #[cfg(all(feature = "gpu", not(target_arch = "wasm32")))]
    fn prepare_gpu(&self, ctx: &mut GpuContext, movable: &[bool]) -> anyhow::Result<GpuMinimizer> {
        ctx.prepare(self, movable)
    }
}
impl Minimizer for AmberMinimizer<'_> {
    fn minimize(
        &mut self,
        x: &mut [[f64; 3]],
        movable: &[bool],
        opt: MinimizeOptions,
    ) -> Result<MinimizeResult, MinimizeError> {
        self.minimize_observed(x, movable, opt, |_, _, _| {})
    }
}
