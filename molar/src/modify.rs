use crate::prelude::*;
use nalgebra::Const;
use nalgebra::Rotation3;
use nalgebra::Unit;

//==============================================================
// Unified Modify trait
//==============================================================

/// Unified trait for all modification operations on selections.
///
/// The base supertrait is [`PosMutProvider`]. Methods that require additional
/// capabilities carry `where Self: …` bounds.
pub trait Modify: PosMutProvider {
    fn translate<S>(&mut self, shift: &nalgebra::Matrix<Float, Const<3>, Const<1>, S>)
    where
        S: nalgebra::storage::Storage<Float, Const<3>, Const<1>>,
    {
        for el in self.iter_pos_mut() {
            *el += shift;
        }
    }

    fn rotate(&mut self, ax: &Unit<Vector3f>, ang: Float) {
        let tr = Rotation3::<Float>::from_axis_angle(ax, ang);
        for p in self.iter_pos_mut() {
            p.coords = tr * p.coords;
        }
    }

    fn apply_transform(&mut self, tr: &nalgebra::IsometryMatrix3<Float>) {
        for p in self.iter_pos_mut() {
            *p = tr * (*p);
        }
    }

    // ---- BoxProvider methods ----

    fn unwrap_simple_dim(&mut self, dims: PbcDims) -> Result<(), MeasureError>
    where
        Self: BoxProvider,
    {
        let n = self.len();
        let b = self.require_box()?.to_owned();
        let mut iter = self.iter_pos_mut();
        if n > 0 {
            let p0 = iter.next().unwrap();
            for p in iter {
                *p = b.closest_image_dims(p, p0, dims);
            }
        }
        Ok(())
    }

    fn unwrap_simple(&mut self) -> Result<(), MeasureError>
    where
        Self: BoxProvider,
    {
        self.unwrap_simple_dim(PBC_FULL)
    }

    // ---- BoxProvider + Sized + Selectable methods ----

    /// Make connected fragments whole across periodic boundaries.
    ///
    /// Atoms closer than `cutoff` (periodic distance) are connected. Each connected
    /// fragment is traversed from its first atom, and every atom is moved to its
    /// closest image relative to the atom it was reached from. Returns one selection
    /// per fragment (isolated atoms give single-atom fragments).
    fn unwrap_connectivity(&mut self, cutoff: Float) -> Result<Vec<Sel>, MeasureError>
    where
        Self: BoxProvider + Sized,
    {
        self.unwrap_connectivity_dim(cutoff, PBC_FULL)
    }

    /// Same as [`Modify::unwrap_connectivity`], but only along the periodic `dims`.
    fn unwrap_connectivity_dim(
        &mut self,
        cutoff: Float,
        dims: PbcDims,
    ) -> Result<Vec<Sel>, MeasureError>
    where
        Self: BoxProvider + Sized,
    {
        let n = self.len();
        let b = self.require_box()?.to_owned();
        let conn: SearchConnectivity =
            distance_search_single_pbc(cutoff, self.iter_pos(), 0..n, &b, dims)?;

        let mut used = vec![false; n];
        let mut todo = Vec::<usize>::new();
        let mut res_sels = vec![];
        for seed in 0..n {
            if used[seed] {
                continue;
            }
            used[seed] = true;
            todo.push(seed);
            // Global indices of the current fragment
            let mut frag = vec![unsafe { self.get_index_unchecked(seed) }];
            while let Some(c) = todo.pop() {
                let p0 = *unsafe { self.get_pos_unchecked(c) };
                if let Some(v) = conn.get(c) {
                    for &ind in v {
                        if !used[ind] {
                            used[ind] = true;
                            let p = unsafe { self.get_pos_mut_unchecked(ind) };
                            *p = b.closest_image_dims(p, &p0, dims);
                            todo.push(ind);
                            frag.push(unsafe { self.get_index_unchecked(ind) });
                        }
                    }
                }
            }
            // `frag` is never empty: it holds at least the seed
            res_sels.push(Sel::from_vec(frag).unwrap());
        }

        Ok(res_sels)
    }

    // ---- AtomMutProvider method ----

    fn assign_resindex(&mut self)
    where
        Self: AtomMutProvider,
    {
        let n = self.len();
        let mut resindex = 0usize;
        let mut at_iter = self.iter_atoms_mut();
        if n > 1 {
            let mut at0 = at_iter.next().unwrap();
            let mut cur_resid = at0.get_resid();
            at0.set_resindex(resindex);
            for mut at in at_iter {
                if at.get_resid() != cur_resid {
                    cur_resid = at.get_resid();
                    resindex += 1;
                }
                at.set_resindex(resindex);
            }
        }
    }
}
