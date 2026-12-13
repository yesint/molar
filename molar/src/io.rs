//! IO handlers for different file formats and associated traits

use crate::prelude::*;
use log::{debug, warn};
use std::{
    fmt::Display,
    io::{Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};
use thiserror::Error;

/// A pluggable byte source for reading molecular files: any `Read + Seek` source
/// that is `Send`. On native this is a `std::fs::File`; in the browser it can be a
/// reader over a `Blob`. Feed one to [`FileHandler::from_reader`] to read any
/// format from a non-file source while keeping the synchronous reading API.
pub trait DataSource: Read + Seek + Send {}
impl<T: Read + Seek + Send + ?Sized> DataSource for T {}

/// Boxed [`DataSource`] used as the concrete reader type inside the format
/// handlers, so `Box<dyn FileFormatHandler>` stays monomorphic regardless of the
/// underlying source. Read/Seek calls are forwarded to the inner trait object
/// (via deref), so this works whether or not `std` forwards them for `Box`.
pub struct DynSource(pub Box<dyn DataSource>);

impl Read for DynSource {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.0.read(buf)
    }
}

impl Seek for DynSource {
    fn seek(&mut self, pos: SeekFrom) -> std::io::Result<u64> {
        self.0.seek(pos)
    }
}

mod dcd_handler;
mod cif_handler;
mod gro_handler;
mod itp_handler;
mod lammps_handler;
mod netcdf_handler;
mod pdb_handler;
mod sdf_handler;
mod trr_handler;
mod xtc_handler;
mod xyz_handler;
// tpr/cpt go through molar_gromacs (C++ plugin via libloading) — native only.
#[cfg(not(target_arch = "wasm32"))]
mod cpt_handler;
#[cfg(not(target_arch = "wasm32"))]
mod tpr_handler;

use dcd_handler::DcdFileHandler;
use cif_handler::CifFileHandler;
use gro_handler::GroFileHandler;
use itp_handler::ItpFileHandler;
use lammps_handler::LammpsFileHandler;
use netcdf_handler::NetCdfFileHandler;
use pdb_handler::PdbFileHandler;
use sdf_handler::SdfFileHandler;
use trr_handler::TrrFileHandler;
use xtc_handler::XtcFileHandler;
use xyz_handler::XyzFileHandler;
#[cfg(not(target_arch = "wasm32"))]
use cpt_handler::CptFileHandler;
#[cfg(not(target_arch = "wasm32"))]
use tpr_handler::TprFileHandler;

// The per-format error types are part of `FileFormatError`'s public variants,
// so they must be publicly reachable (otherwise the now-`pub` enum trips E0446).
pub use dcd_handler::DcdHandlerError;
pub use cif_handler::CifHandlerError;
pub use gro_handler::GroHandlerError;
pub use itp_handler::ItpHandlerError;
pub use lammps_handler::{LammpsHandlerError, LammpsOptions};
pub use netcdf_handler::NetCdfHandlerError;
pub use pdb_handler::PdbHandlerError;
pub use sdf_handler::SdfHandlerError;
pub use trr_handler::TrrHandlerError;
pub use xtc_handler::XtcHandlerError;
pub use xyz_handler::XyzHandlerError;
#[cfg(not(target_arch = "wasm32"))]
pub use cpt_handler::CptHandlerError;
#[cfg(not(target_arch = "wasm32"))]
pub use tpr_handler::TprHandlerError;

/// Trait for saving [Topology] to file
pub trait SaveTopology: LenProvider {
    fn iter_atoms_dyn<'a>(&'a self) -> Box<dyn Iterator<Item = AtomRef<'a>> + 'a>;
    fn iter_bonds_dyn<'a>(&'a self) -> Box<dyn Iterator<Item = BondRef<'a>> + 'a>;
    fn num_bonds(&self) -> usize;

    /// Bonds with endpoints relative to the atom order written by this provider.
    /// Bonds with an endpoint outside the selected atoms are omitted. Chemical
    /// orders and the source bond sequence are retained. Format writers must use
    /// this method rather than the global indices from `iter_bonds_dyn`.
    fn bonds_for_write(&self) -> Result<Vec<Bond>, FileFormatError> {
        let atoms: Vec<_> = self.iter_atoms_dyn().collect();
        let mut map = std::collections::HashMap::with_capacity(atoms.len());
        for (i, atom) in atoms.iter().enumerate() {
            if map.insert(atom.storage_index(), i).is_some() {
                return Err(FileFormatError::DuplicateAtomIndex(atom.storage_index()));
            }
        }
        let storage_len = atoms.first().map_or(0, |atom| atom.storage().len());
        let mut bonds = Vec::new();
        for bond in self.iter_bonds_dyn() {
            if bond.i1() >= storage_len || bond.i2() >= storage_len || bond.i1() == bond.i2() {
                return Err(FileFormatError::InvalidBondEndpoints(bond.i1(), bond.i2()));
            }
            if let (Some(&i), Some(&j)) = (map.get(&bond.i1()), map.get(&bond.i2())) {
                bonds.push(Bond::with_order(i, j, bond.order()));
            }
        }
        Ok(bonds)
    }
}

/// Trait for saving [State] to file
pub trait SaveState: BoxProvider + TimeProvider + LenProvider {
    fn iter_pos_dyn<'a>(&'a self) -> Box<dyn ExactSizeIterator<Item = &'a Pos> + 'a>;

    /// Returns an iterator over velocities. Empty iterator if not available.
    fn iter_vel_dyn<'a>(&'a self) -> Box<dyn ExactSizeIterator<Item = &'a Vel> + 'a> {
        Box::new(std::iter::empty())
    }

    /// Returns an iterator over forces. Empty iterator if not available.
    fn iter_force_dyn<'a>(&'a self) -> Box<dyn ExactSizeIterator<Item = &'a Force> + 'a> {
        Box::new(std::iter::empty())
    }
}

/// Trait for saving both [Topology] and [State] to file
pub trait SaveTopologyState: SaveTopology + SaveState {
    fn save(&self, fname: &str) -> Result<(), FileIoError>
    where
        Self: Sized,
    {
        let mut h = FileHandler::create(fname)?;
        h.write(self)?;
        Ok(())
    }
}

/// Trait for file format handlers.
/// Concrete handlers implement only methods which are
/// relevant for a particular format.
#[allow(unused_variables)]
pub(crate) trait FileFormatHandler: Send {
    /// Open file for reading
    fn open(fname: impl AsRef<Path>) -> Result<Self, FileFormatError>
    where
        Self: Sized,
    {
        Err(FileFormatError::NotReadable)
    }

    /// Open file for writing (overwrites if it exists)
    fn create(fname: impl AsRef<Path>) -> Result<Self, FileFormatError>
    where
        Self: Sized,
    {
        Err(FileFormatError::NotWritable)
    }

    fn read(&mut self) -> Result<(Topology, State), FileFormatError> {
        Err(FileFormatError::NotTopologyStateReadFormat)
    }

    fn read_topology(&mut self) -> Result<Topology, FileFormatError> {
        Err(FileFormatError::NotTopologyReadFormat)
    }

    fn read_state(&mut self) -> Result<State, FileFormatError> {
        Err(FileFormatError::NotStateReadFormat)
    }

    fn read_state_pick(
        &mut self,
        read_coords: bool,
        read_vels: bool,
        read_forces: bool,
    ) -> Result<State, FileFormatError> {
        Err(FileFormatError::NotStatePickFormat)
    }

    fn write(&mut self, data: &dyn SaveTopologyState) -> Result<(), FileFormatError> {
        Err(FileFormatError::NotTopologyStateWriteFormat)
    }

    fn write_topology(&mut self, data: &dyn SaveTopology) -> Result<(), FileFormatError> {
        Err(FileFormatError::NotTopologyWriteFormat)
    }

    fn write_state(&mut self, data: &dyn SaveState) -> Result<(), FileFormatError> {
        Err(FileFormatError::NotStateWriteFormat)
    }

    fn write_state_pick(
        &mut self,
        data: &dyn SaveState,
        write_coords: bool,
        write_vels: bool,
        write_forces: bool,
    ) -> Result<(), FileFormatError> {
        Err(FileFormatError::NotStatePickFormat)
    }

    fn seek_frame(&mut self, fr: usize) -> Result<(), FileFormatError> {
        Err(FileFormatError::NotRandomAccessFormat)
    }

    fn seek_time(&mut self, t: Float) -> Result<(), FileFormatError> {
        Err(FileFormatError::NotRandomAccessFormat)
    }

    fn seek_last(&mut self) -> Result<(), FileFormatError> {
        Err(FileFormatError::NotRandomAccessFormat)
    }
}

/// Iterator over states in a trajectory file.
///
/// Native: a background reader thread feeds states through a bounded channel so
/// reading overlaps with consumption. `wasm32` has no threads (no
/// `SharedArrayBuffer`), so there the file is read **synchronously** in `next()`.
pub struct IoStateIterator {
    #[cfg(not(target_arch = "wasm32"))]
    receiver: std::sync::mpsc::Receiver<Result<State, FileIoError>>,
    #[cfg(target_arch = "wasm32")]
    fh: FileHandler,
}

impl IoStateIterator {
    /// Create a new state iterator by consuming the file handler (native: spawns a
    /// background reader thread).
    #[cfg(not(target_arch = "wasm32"))]
    fn new(mut fh: FileHandler) -> Self {
        use std::sync::mpsc::sync_channel;
        let (sender, receiver) = sync_channel(10);

        //Spawn reading thread
        std::thread::spawn(move || {
            let mut terminate = false;
            while !terminate {
                let res = fh.read_state();
                terminate = match res.as_ref() {
                    Err(_) => true, // terminate if reading failed or Eof returned
                    _ => false,     // otherwise continut reading
                };

                // Send to channel.
                // An error means that the reciever has closed the channel already.
                // This is fine, just exit in this case.
                if sender.send(res).is_err() {
                    break;
                }
            }
        });

        IoStateIterator { receiver }
    }

    /// Create a new state iterator by consuming the file handler (wasm: serial
    /// reads on the calling thread, since wasm has no threads).
    #[cfg(target_arch = "wasm32")]
    fn new(fh: FileHandler) -> Self {
        IoStateIterator { fh }
    }
}

impl Iterator for IoStateIterator {
    type Item = State;
    fn next(&mut self) -> Option<Self::Item> {
        // Native: pull the next state the reader thread produced (it catches errors
        // and ends on them, so a recv error means something is horribly wrong).
        #[cfg(not(target_arch = "wasm32"))]
        let res = self.receiver.recv().expect("reader thread shouldn't crash");
        // wasm: read the next state directly.
        #[cfg(target_arch = "wasm32")]
        let res = self.fh.read_state();

        match res {
            Ok(opt_st) => Some(opt_st),
            Err(FileIoError(f, e)) => {
                match e {
                    // Do nothing on EOF, just finish normally
                    FileFormatError::Eof => {}
                    // On any other error complain
                    _ => warn!(
                        "file '{}' is likely corrupted, reading stopped: {}",
                        f.display(),
                        e
                    ),
                }
                None
            }
        }
    }
}

//================================
// General type for file handlers
//================================

/// A file handler for reading molecular structure and trajectory files.
/// Supports various formats including PDB, DCD, XYZ, XTC, GRO, ITP and TPR.
pub struct FileHandler {
    pub file_path: PathBuf,
    format_handler: Box<dyn FileFormatHandler>,
    pub stats: FileStats,
}

/// Statistics of file operations including elapsed time and number of processed frames
#[derive(Default, Debug, Clone)]
pub struct FileStats {
    /// Total time spent on IO operations
    pub elapsed_time: std::time::Duration,
    /// Number of frames processed
    pub frames_processed: usize,
    /// Current time in the trajectory
    pub cur_t: Float,
}

impl Display for FileStats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "IO time {:.4}s, {} frames, {:.4}s per frame",
            self.elapsed_time.as_secs_f32(),
            self.frames_processed,
            self.elapsed_time.as_secs_f32() / self.frames_processed as f32
        )
    }
}

fn get_ext(fname: &Path) -> Result<&str, FileFormatError> {
    // Get extention
    Ok(fname
        .extension()
        .ok_or_else(|| FileFormatError::NoExtension)?
        .to_str()
        .unwrap())
}

//------------------------------------------------------------------

impl FileHandler {
    /// Open a LAMMPS data file with explicit conversion scales.
    /// The extension is not used by this method. See [`LammpsOptions`].
    pub fn open_lammps(
        fname: impl AsRef<Path>,
        options: LammpsOptions,
    ) -> Result<Self, FileIoError> {
        let path = fname.as_ref().to_path_buf();
        let handler = LammpsFileHandler::open_with_options(&path, options)
            .map_err(|e| FileIoError(path.clone(), e))?;
        Ok(Self {
            file_path: path,
            format_handler: Box::new(handler),
            stats: Default::default(),
        })
    }

    /// Create a LAMMPS data file with explicit conversion scales.
    /// The extension is not used by this method. See [`LammpsOptions`].
    pub fn create_lammps(
        fname: impl AsRef<Path>,
        options: LammpsOptions,
    ) -> Result<Self, FileIoError> {
        let path = fname.as_ref().to_path_buf();
        let handler = LammpsFileHandler::create_with_options(&path, options)
            .map_err(|e| FileIoError(path.clone(), e))?;
        Ok(Self {
            file_path: path,
            format_handler: Box::new(handler),
            stats: Default::default(),
        })
    }

    /// Read LAMMPS data from an arbitrary byte source with explicit scales.
    pub fn from_lammps_reader(
        src: impl Read + Seek + Send + 'static,
        options: LammpsOptions,
    ) -> Result<Self, FileIoError> {
        let path = PathBuf::from("<reader:data>");
        let handler = LammpsFileHandler::from_source(DynSource(Box::new(src)), options)
            .map_err(|e| FileIoError(path.clone(), e))?;
        Ok(Self {
            file_path: path,
            format_handler: Box::new(handler),
            stats: Default::default(),
        })
    }

    /// Opens a file for reading. Format is determined by extension.
    ///
    /// Supported formats:
    /// - pdb,ent: Protein Data Bank structure format
    /// - cif,mmcif: PDBx/mmCIF structure format
    /// - dcd: DCD trajectory format
    /// - data: LAMMPS molecular data (one structure; default KG scales)
    /// - xyz: XYZ format
    /// - xtc: GROMACS compressed trajectory format
    /// - gro: GROMACS structure format
    /// - itp: GROMACS topology format (read-only)
    /// - tpr: GROMACS run input format (read-only)
    /// - nc, ncdf: AMBER NetCDF trajectory format (requires `netcdf` feature)
    ///
    /// # Errors
    /// Returns [FileIoError] if:
    /// - File extension is not recognized
    /// - File cannot be opened
    pub fn open(fname: impl AsRef<Path>) -> Result<Self, FileIoError> {
        let fname = fname.as_ref();
        let ext = get_ext(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?;
        let format_handler: Box<dyn FileFormatHandler> = match ext {
            "pdb" | "ent" => Box::new(
                PdbFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "cif" | "mmcif" => Box::new(
                CifFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "data" => Box::new(
                LammpsFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "xyz" => Box::new(
                XyzFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "sdf" | "sd" | "mol" => Box::new(
                SdfFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "dcd" => Box::new(
                DcdFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "xtc" => Box::new(
                XtcFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "gro" => Box::new(
                GroFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "itp" => Box::new(
                ItpFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            #[cfg(not(target_arch = "wasm32"))]
            "tpr" => Box::new(
                TprFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            #[cfg(not(target_arch = "wasm32"))]
            "cpt" => Box::new(
                CptFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "trr" => Box::new(
                TrrFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "nc" | "ncdf" => Box::new(
                NetCdfFileHandler::open(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            _ => Err(FileFormatError::NotRecognized)
                .map_err(|e| FileIoError(fname.to_path_buf(), e))?,
        };
        Ok(Self {
            file_path: fname.to_path_buf(),
            format_handler,
            stats: Default::default(),
        })
    }

    /// Opens a reader for a trajectory/structure of the given format (by file
    /// extension, e.g. `"xtc"`) from an arbitrary byte source instead of a path.
    /// The source can be a file, an in-memory buffer, or — in the browser — a
    /// reader over a `Blob`; reading then uses the same synchronous API as
    /// [`open`](Self::open).
    ///
    /// Supported formats: pdb/ent, cif/mmcif, gro, xyz, dcd, trr, xtc (the pure-Rust
    /// readers), plus data (LAMMPS molecular data). tpr/cpt (GROMACS C plugin)
    /// and netcdf are path/native only.
    ///
    /// # Errors
    /// Returns [FileIoError] if the format is unsupported or the header is invalid.
    pub fn from_reader(
        ext: &str,
        src: impl Read + Seek + Send + 'static,
    ) -> Result<Self, FileIoError> {
        let path = PathBuf::from(format!("<reader:{ext}>"));
        let s = DynSource(Box::new(src));
        macro_rules! h {
            ($ty:ident) => {
                Box::new($ty::from_source(s).map_err(|e| FileIoError(path.clone(), e))?)
            };
        }
        let format_handler: Box<dyn FileFormatHandler> = match ext {
            "pdb" | "ent" => h!(PdbFileHandler),
            "cif" | "mmcif" => h!(CifFileHandler),
            "gro" => h!(GroFileHandler),
            "xyz" => h!(XyzFileHandler),
            "data" => Box::new(
                LammpsFileHandler::from_source(s, LammpsOptions::default())
                    .map_err(|e| FileIoError(path.clone(), e))?,
            ),
            "sdf" | "sd" | "mol" => h!(SdfFileHandler),
            "dcd" => h!(DcdFileHandler),
            "trr" => h!(TrrFileHandler),
            "xtc" => h!(XtcFileHandler),
            _ => return Err(FileIoError(path, FileFormatError::NotRecognized)),
        };
        Ok(Self {
            file_path: path,
            format_handler,
            stats: Default::default(),
        })
    }

    /// Creates a new file for writing. Format is determined by extension.
    ///
    /// Supported formats:
    /// - pdb: Protein Data Bank structure format
    /// - cif,mmcif: PDBx/mmCIF structure format
    /// - dcd: DCD trajectory format
    /// - data: LAMMPS molecular data (one structure; default KG scales)
    /// - xyz: XYZ format
    /// - xtc: GROMACS compressed trajectory format
    /// - gro: GROMACS structure format
    /// - nc, ncdf: AMBER NetCDF trajectory format (requires `netcdf` feature)
    ///
    /// # Errors
    /// Returns [FileIoError] if:
    /// - File extension is not recognized as writable format
    /// - File cannot be created
    pub fn create(fname: impl AsRef<Path>) -> Result<Self, FileIoError> {
        let fname = fname.as_ref();
        let ext = get_ext(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?;
        let format_handler: Box<dyn FileFormatHandler> = match ext {
            "pdb" | "ent" => Box::new(
                PdbFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "cif" | "mmcif" => Box::new(
                CifFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "data" => Box::new(
                LammpsFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "xyz" => Box::new(
                XyzFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "sdf" | "sd" | "mol" => Box::new(
                SdfFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "dcd" => Box::new(
                DcdFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "xtc" => Box::new(
                XtcFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "gro" => Box::new(
                GroFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "itp" => Box::new(
                ItpFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "trr" => Box::new(
                TrrFileHandler::create(fname).map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            "nc" | "ncdf" => Box::new(
                NetCdfFileHandler::create(fname)
                    .map_err(|e| FileIoError(fname.to_path_buf(), e))?,
            ),
            _ => Err(FileFormatError::NotRecognized)
                .map_err(|e| FileIoError(fname.to_path_buf(), e))?,
        };
        Ok(Self {
            file_path: fname.to_path_buf(),
            format_handler,
            stats: Default::default(),
        })
    }

    /// Reads both topology and state from formats that contain both.
    ///
    /// Only works for formats that contain both topology and coordinates in a single file:
    /// - pdb
    /// - cif, mmcif
    /// - gro
    /// - data (LAMMPS molecular data)
    /// - tpr
    ///
    /// # Errors
    /// Returns [FileIoError] if:
    /// - Format doesn't support combined topology+state reading
    /// - File format is invalid
    /// - State doesn't match topology size
    pub fn read(&mut self) -> Result<(Topology, State), FileIoError> {
        let t = web_time::Instant::now();

        let ret = self
            .format_handler
            .read()
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?;

        self.stats.elapsed_time += t.elapsed();
        self.stats.frames_processed += 1;

        Ok(ret)
    }

    /// Writes both topology and state to formats that support it.
    ///
    /// Only works for formats that can write both topology and coordinates:
    /// - pdb
    /// - cif, mmcif
    /// - gro
    /// - data (LAMMPS molecular data)
    ///
    /// # Errors
    /// Returns [FileIoError] if format doesn't support writing both topology and state
    pub fn write(&mut self, data: &dyn SaveTopologyState) -> Result<(), FileIoError> {
        let t = web_time::Instant::now();

        self.format_handler
            .write(data)
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?;

        self.stats.elapsed_time += t.elapsed();
        self.stats.frames_processed += 1;

        Ok(())
    }

    /// Reads topology from supported formats.
    ///
    /// Works for formats containing topology information:
    /// - pdb
    /// - cif, mmcif
    /// - gro
    /// - data (LAMMPS molecular data)
    /// - tpr
    /// - itp
    /// - xyz
    ///
    /// # Errors
    /// Returns [FileIoError] if:
    /// - Format doesn't support topology reading
    /// - File format is invalid
    pub fn read_topology(&mut self) -> Result<Topology, FileIoError> {
        let t = web_time::Instant::now();

        let top = self
            .format_handler
            .read_topology()
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?;

        self.stats.elapsed_time += t.elapsed();
        self.stats.frames_processed += 1;

        Ok(top)
    }

    /// Writes topology to supported formats.
    ///
    /// Currently supported formats:
    /// - pdb
    /// - xyz
    ///
    /// # Errors
    /// Returns [FileIoError] if format doesn't support topology writing
    pub fn write_topology(&mut self, data: &dyn SaveTopology) -> Result<(), FileIoError> {
        let t = web_time::Instant::now();

        self.format_handler
            .write_topology(data)
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?;

        self.stats.elapsed_time += t.elapsed();
        self.stats.frames_processed += 1;

        Ok(())
    }

    /// Reads next state from the file.
    ///
    /// For trajectory formats (XTC, DCD) returns sequential frames.
    /// For single-frame formats (TPR) returns that frame once
    /// then None afterwards.
    ///
    /// # Errors
    /// Returns [FileIoError] if:
    /// - Format doesn't support state reading
    /// - File format is invalid
    pub fn read_state(&mut self) -> Result<State, FileIoError> {
        let t = web_time::Instant::now();

        let res = self
            .format_handler
            .read_state()
            .map_err(|e| FileIoError(self.file_path.to_owned(), e));

        // Update stats if not error
        if res.is_ok() {
            self.stats.frames_processed += 1;
            self.stats.cur_t = res.as_ref().unwrap().get_time();
        }

        self.stats.elapsed_time += t.elapsed();
        Ok(res?)
    }

    /// Reads next frame, loading only the requested fields.
    ///
    /// Use this instead of [`read_state`](Self::read_state) when you don't need all data
    /// (e.g. skip velocities/forces to save memory and I/O time).
    /// For formats that natively support selective reading (TRR, GRO) the unwanted
    /// bytes are skipped at the I/O level; for all others the data is read and discarded.
    ///
    /// # Errors
    /// Same as [`read_state`](Self::read_state).
    pub fn read_state_pick(
        &mut self,
        coords: bool,
        velocities: bool,
        forces: bool,
    ) -> Result<State, FileIoError> {
        let t = web_time::Instant::now();

        let res = self
            .format_handler
            .read_state_pick(coords, velocities, forces)
            .map_err(|e| FileIoError(self.file_path.to_owned(), e));

        if res.is_ok() {
            self.stats.frames_processed += 1;
            self.stats.cur_t = res.as_ref().unwrap().get_time();
        }

        self.stats.elapsed_time += t.elapsed();
        Ok(res?)
    }

    /// Writes state to trajectory or structure formats.
    ///
    /// Supported formats:
    /// - pdb
    /// - xyz
    /// - dcd
    /// - xtc
    ///
    /// # Errors
    /// Returns [FileIoError] if format doesn't support state writing
    pub fn write_state(&mut self, data: &dyn SaveState) -> Result<(), FileIoError> {
        let t = web_time::Instant::now();

        self.format_handler
            .write_state(data)
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?;

        self.stats.elapsed_time += t.elapsed();
        self.stats.frames_processed += 1;

        Ok(())
    }

    /// Writes a frame, outputting only the requested fields.
    ///
    /// For TRR, controls whether velocities and forces are written in addition to coordinates.
    /// For formats that don't support selective writing, the flags are ignored.
    ///
    /// # Errors
    /// Returns [FileIoError] if format doesn't support state writing
    pub fn write_state_pick(
        &mut self,
        data: &dyn SaveState,
        coords: bool,
        velocities: bool,
        forces: bool,
    ) -> Result<(), FileIoError> {
        let t = web_time::Instant::now();

        self.format_handler
            .write_state_pick(data, coords, velocities, forces)
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?;

        self.stats.elapsed_time += t.elapsed();
        self.stats.frames_processed += 1;

        Ok(())
    }

    /// Seeks to specified frame number in random-access trajectories.
    ///
    /// Currently only works for XTC format.
    ///
    /// # Errors
    /// Returns [FileIoError] if:
    /// - Format doesn't support random access
    /// - Frame number is invalid
    pub fn seek_frame(&mut self, fr: usize) -> Result<(), FileIoError> {
        Ok(self
            .format_handler
            .seek_frame(fr)
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?)
    }

    /// Seeks to specified time in random-access trajectories.
    ///
    /// Currently only works for XTC format.
    ///
    /// # Errors
    /// Returns [FileIoError] if:
    /// - Format doesn't support random access
    /// - Time value is invalid
    pub fn seek_time(&mut self, t: Float) -> Result<(), FileIoError> {
        Ok(self
            .format_handler
            .seek_time(t)
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?)
    }

    /// Jumps to the last frame in trajectory.
    ///
    /// # Errors
    /// Returns [FileIoError] if format doesn't support random access
    pub fn seek_last(&mut self) -> Result<(), FileIoError> {
        Ok(self
            .format_handler
            .seek_last()
            .map_err(|e| FileIoError(self.file_path.to_owned(), e))?)
    }

    /// Skips frames until reaching serial frame number `fr` (which is not consumed)
    /// This uses random-access if available and falls back to serial reading if it is not.
    pub fn skip_to_frame(&mut self, fr: usize) -> Result<(), FileIoError> {
        // Try random-access first
        self.seek_frame(fr).or_else(|_| {
            // Not a random access trajectory
            if self.stats.frames_processed == fr {
                // We are at needed frame, nothing to do
                Ok(())
            } else if self.stats.frames_processed > fr {
                // We are past the needed frame, return error
                Err(FileIoError(
                    self.file_path.to_path_buf(),
                    FileFormatError::SeekFrame(fr),
                ))
            } else {
                // Do serial read until reaching needed frame or EOF
                while self.stats.frames_processed < fr {
                    self.read_state()?;
                }
                Ok(())
            }
        })
    }

    /// Skips frames until reaching beyond time `t` (frame with time exactly equal to `t` is not consumed)
    /// This uses random-access if available and falls back to serial reading if it is not.
    pub fn skip_to_time(&mut self, t: Float) -> Result<(), FileIoError> {
        // Try random-access first
        self.seek_time(t).or_else(|_| {
            // Not a random access trajectory
            if self.stats.cur_t > t {
                // We are past the needed time, return error
                Err(FileIoError(
                    self.file_path.to_path_buf(),
                    FileFormatError::SeekTime(t),
                ))
            } else {
                // Do serial read until reaching needed time or EOF
                while self.stats.cur_t < t {
                    self.read_state()?;
                }
                Ok(())
            }
        })
    }

    // pub fn skip_to_last(&mut self) -> Result<(), FileIoError> {
    //     // Try random-access first
    //     self.seek_last().or_else(|_| {
    //         // Not a random access trajectory
    //         // Do serial read until reaching EOF
    //         while let Ok(_) = self.read_state() {}

    //         Ok(())

    //     })
    // }
}

impl Drop for FileHandler {
    fn drop(&mut self) {
        debug!(
            "Done with file '{}': {}",
            self.file_path.display(),
            self.stats
        );
    }
}

impl IntoIterator for FileHandler {
    type Item = State;
    type IntoIter = IoStateIterator;

    fn into_iter(self) -> Self::IntoIter {
        IoStateIterator::new(self)
    }
}

//--------------------------------------------------------
/// An error that occurred during file IO operations
#[derive(Error, Debug)]
#[error("in file {0}:")]
pub struct FileIoError(pub(crate) PathBuf, #[source] pub(crate) FileFormatError);

impl FileIoError {
    /// The underlying format error. Match this to detect specific conditions,
    /// e.g. `matches!(err.kind(), FileFormatError::Eof)` for end-of-trajectory.
    pub fn kind(&self) -> &FileFormatError {
        &self.1
    }

    /// The path of the file that produced the error.
    pub fn path(&self) -> &Path {
        &self.0
    }
}

/// Errors that can occur when handling different file formats
#[derive(Error, Debug)]
pub enum FileFormatError {
    #[error("end of file reached")]
    Eof,

    /// DCD format handler error
    #[error("in dcd format handler")]
    Dcd(#[from] DcdHandlerError),

    /// GRO format handler error
    #[error("in gro format handler")]
    Gro(#[from] GroHandlerError),

    /// XTC format handler error
    #[error("in xtc format handler")]
    Xtc(#[from] XtcHandlerError),

    /// TRR format handler error
    #[error("in trr format handler")]
    Trr(#[from] TrrHandlerError),

    /// CPT format handler error
    #[cfg(not(target_arch = "wasm32"))]
    #[error("in cpt format handler")]
    Cpt(#[from] CptHandlerError),

    /// TPR format handler error
    #[cfg(not(target_arch = "wasm32"))]
    #[error("in tpr format handler")]
    Tpr(#[from] TprHandlerError),

    /// ITP format handler error
    #[error("in itp format handler")]
    Itp(#[from] ItpHandlerError),

    /// PDB format handler error
    #[error("in pdb format handler")]
    Pdb(#[from] PdbHandlerError),

    /// PDBx/mmCIF format handler error
    #[error("in cif format handler")]
    Cif(#[from] CifHandlerError),

    #[error("in sdf/mol format handler")]
    Sdf(#[from] SdfHandlerError),

    /// LAMMPS data format handler error
    #[error("in LAMMPS data format handler")]
    Lammps(#[from] LammpsHandlerError),

    /// XYZ format handler error
    #[error("in xyz format handler")]
    Xyz(#[from] XyzHandlerError),

    /// NetCDF format handler error
    #[error("in netcdf format handler")]
    NetCdf(#[from] NetCdfHandlerError),

    #[error("bond endpoints {0}-{1} are invalid for the source atom storage")]
    InvalidBondEndpoints(usize, usize),

    #[error("atom index {0} occurs more than once in the output")]
    DuplicateAtomIndex(usize),

    #[error("file has no extension")]
    NoExtension,

    #[error("format is not readable")]
    NotReadable,

    #[error("format is not writable")]
    NotWritable,

    #[error("not a format able to read topology and state at once")]
    NotTopologyStateReadFormat,

    #[error("not a format able to write topology and state at once")]
    NotTopologyStateWriteFormat,

    #[error("not a topology reading format")]
    NotTopologyReadFormat,

    #[error("not a topology writing format")]
    NotTopologyWriteFormat,

    #[error("not a state reading format")]
    NotStateReadFormat,

    #[error("not a state writing format")]
    NotStateWriteFormat,

    #[error(transparent)]
    DifferentSizes(#[from] TopologyStateSizesError),

    #[error("not a random access format")]
    NotRandomAccessFormat,

    #[error("can't seek to frame {0}")]
    SeekFrame(usize),

    #[error("can't seek to time {0}")]
    SeekTime(Float),

    #[error("unexpected io error")]
    Io(#[from] std::io::Error),

    #[error("file extension is not recognized")]
    NotRecognized,

    #[error("reading coordinates is required")]
    NoCoords,

    #[error("reading velocities requested but there are none")]
    NoVelocities,

    #[error("reading forces requested but there are none")]
    NoForces,

    #[error("format doesn't support picking state components")]
    NotStatePickFormat,
}
//----------------------------------------

#[cfg(test)]
mod tests {
    use super::FileHandler;
    use crate::prelude::*;
    use anyhow::Result;

    #[test]
    fn test_read() -> Result<()> {
        let r = FileHandler::open("tests/protein.xtc")?;
        let mut w = FileHandler::create(concat!(env!("OUT_DIR"), "/1.xtc"))?;

        for fr in r {
            w.write_state(&fr)?;
        }

        Ok(())
    }

    /// The payoff of splitting the pair and order columns: a connectivity-only source (PDB
    /// CONECT, and likewise GRO/TPR) allocates no order column at all, so MD systems pay
    /// nothing for a field only chemoinformatics input fills in.
    #[test]
    fn connectivity_only_source_allocates_no_order_column() -> Result<()> {
        let (top, _) = FileHandler::open("tests/2lao.pdb")?.read()?;
        assert!(top.bonds.len() > 0, "2lao.pdb carries CONECT records");
        assert!(!top.bonds.has_orders(), "CONECT records no order → column stays absent");
        assert_eq!(top.bonds.get(0).unwrap().order(), BondOrder::Unspecified);
        Ok(())
    }

    /// CONECT references a **serial number**, not an atom index — and a `TER` record consumes
    /// a serial, so past any chain break `serial != index + 1`. Resolving it by arithmetic
    /// shifted every later bond by one, cross-linking each water's oxygen to the *previous*
    /// water's hydrogens (visible as spurious long bonds in a viewer).
    #[test]
    fn conect_serials_resolve_past_a_ter() -> Result<()> {
        let (top, st) = FileHandler::open("tests/conect_after_ter.pdb")?.read()?;
        // TER is not an atom: serials 1,2,[3=TER],4..9 → 8 atoms at indices 0..7.
        let names: Vec<String> = top.atoms.iter().map(|a| a.get_name().to_string()).collect();
        assert_eq!(names, ["N", "CA", "O", "H1", "H2", "O", "H1", "H2"]);
        assert_eq!(st.coords.len(), 8);

        // Each water's O bonded to its own two H, and nothing else.
        let mut bonds: Vec<[usize; 2]> = top.bonds.iter_pairs().collect();
        bonds.sort();
        assert_eq!(
            bonds,
            vec![[2, 3], [2, 4], [5, 6], [5, 7]],
            "CONECT must resolve through the serial->index map, not serial - 1"
        );
        Ok(())
    }

    /// The PDB element column (77-78) wins over name guessing, which is ambiguous for
    /// ordinary protein atom names: a cysteine's `SG` is gamma **sulfur**, but read as a
    /// two-letter symbol it comes out as seaborgium (Z=106).
    #[test]
    fn pdb_element_column_beats_name_guessing() -> Result<()> {
        let (top, _) = FileHandler::open("tests/2lao.pdb")?.read()?;
        let sg: Vec<u8> = top
            .atoms
            .iter()
            .filter(|a| a.get_name() == "SG")
            .map(|a| a.get_atomic_number())
            .collect();
        assert_eq!(sg.len(), 2, "2lao has two cysteines");
        assert!(sg.iter().all(|&z| z == 16), "Cys SG is sulfur, not seaborgium: {sg:?}");
        // Nothing in a protein should come out as a superheavy element.
        assert!(
            top.atoms.iter().all(|a| a.get_atomic_number() <= 92),
            "a protein has no transactinides"
        );
        // The ordinary cases are unaffected.
        let ca = top.atoms.iter().find(|a| a.get_name() == "CA").unwrap();
        assert_eq!(ca.get_atomic_number(), 6, "alpha carbon");
        Ok(())
    }

    #[test]
    fn xtc_roundtrip_preserves_optional_box_per_frame() -> Result<()> {
        let path = concat!(env!("OUT_DIR"), "/optional_box.xtc");
        let mut frame = State {
            coords: vec![Pos::new(0.25, -0.5, 1.0)],
            time: 1.5,
            ..Default::default()
        };
        let mut writer = FileHandler::create(path)?;
        writer.write_state(&frame)?;
        let matrix = Matrix3f::identity() * 2.0;
        frame.pbox = Some(PeriodicBox::from_matrix(matrix)?);
        writer.write_state(&frame)?;
        drop(writer);

        let mut reader = FileHandler::open(path)?;
        let first = reader.read_state()?;
        assert!(first.pbox.is_none());
        assert_eq!(first.coords, frame.coords);
        assert_eq!(first.time, frame.time);
        assert_eq!(reader.read_state()?.pbox.unwrap().get_matrix(), matrix);
        Ok(())
    }

    #[test]
    fn xtc_rejects_partially_zero_box() -> Result<()> {
        let mut bytes = Vec::new();
        molly::XTCWriter::new(&mut bytes).write_frame(&molly::Frame {
            boxvec: [2.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0],
            positions: vec![0.0; 3],
            ..Default::default()
        })?;
        let mut reader = FileHandler::from_reader("xtc", std::io::Cursor::new(bytes))?;
        assert!(matches!(
            reader.read_state().unwrap_err().kind(),
            FileFormatError::Xtc(XtcHandlerError::Pbc(PeriodicBoxError::ZeroLengthVector))
        ));
        Ok(())
    }

    #[test]
    fn test_seek_frame() -> Result<()> {
        let mut r = FileHandler::open("tests/protein.xtc")?;
        r.seek_frame(2)?;
        let st = r.read_state()?;
        println!("{} {}", r.stats.frames_processed, st.time);
        r.seek_frame(1)?;
        let st = r.read_state()?;
        println!("{} {}", r.stats.frames_processed, st.time);
        r.seek_frame(3)?;
        let st = r.read_state()?;
        println!("{} {}", r.stats.frames_processed, st.time);
        Ok(())
    }

    #[test]
    fn test_seek_time() -> Result<()> {
        let mut r = FileHandler::open("tests/protein.xtc")?;
        r.seek_time(200_001.0)?;
        let st = r.read_state()?;
        println!("{} {}", r.stats.frames_processed, st.time);
        Ok(())
    }

    #[test]
    fn test_into_iter() -> Result<()> {
        let it = FileHandler::open("tests/protein.xtc")?.into_iter();
        for st in it {
            println!("{}", st.get_time());
        }
        Ok(())
    }

    // Reads every frame of a freshly opened handler (stops at EOF).
    fn read_all(mut h: FileHandler) -> Vec<State> {
        let mut v = Vec::new();
        while let Ok(st) = h.read_state() {
            v.push(st);
        }
        v
    }

    /// `from_reader` over an in-memory `Cursor` must yield byte-identical frames
    /// to `open(path)`, and the generic (non-`File`) seek must match random access.
    /// Covers XTC (molly sequential + the in-molar generic seek port) and TRR.
    #[test]
    fn from_reader_matches_open() -> Result<()> {
        for path in ["tests/protein.xtc", "tests/protein.trr"] {
            let ext = path.rsplit('.').next().unwrap();
            let reference = read_all(FileHandler::open(path)?);
            assert!(reference.len() >= 3, "{path}: need ≥3 frames to test seek");

            // Sequential read from an in-memory source.
            let bytes = std::fs::read(path)?;
            let got = read_all(FileHandler::from_reader(ext, std::io::Cursor::new(bytes.clone()))?);
            assert_eq!(got.len(), reference.len(), "{path}: frame count");
            for (i, (a, b)) in reference.iter().zip(&got).enumerate() {
                assert_eq!(a.time, b.time, "{path}: frame {i} time");
                assert_eq!(a.coords, b.coords, "{path}: frame {i} coords");
            }

            // Generic random-access seek over the Cursor source: forward + backward.
            let mut h = FileHandler::from_reader(ext, std::io::Cursor::new(bytes))?;
            h.seek_frame(2)?;
            assert_eq!(h.read_state()?.coords, reference[2].coords, "{path}: seek fwd to 2");
            h.seek_frame(1)?;
            assert_eq!(h.read_state()?.coords, reference[1].coords, "{path}: seek back to 1");
        }
        Ok(())
    }

    #[test]
    fn test_pdb() -> Result<()> {
        let mut r = FileHandler::open("tests/protein.pdb")?;
        let top1 = r.read_topology()?;
        let st1 = r.read_state()?;
        let st2 = st1.clone();
        println!("#1: {}", top1.len());

        let mut sys = System::new(top1, st2)?;
        let mut sel = sys.select_all_bound_mut();
        sel.rotate(&Vector3f::x_axis(), (45.0 as Float).to_radians());

        let outname = concat!(env!("OUT_DIR"), "/2.pdb");
        println!("{outname}");
        Ok(())
    }

    #[test]
    fn test_itp() -> Result<()> {
        let mut h = FileHandler::open("../molar_membrane/tests/POPE.itp")?;
        let top = h.read_topology()?;
        for a in top.iter_atoms() {
            println!("{:?}", a);
        }
        Ok(())
    }

    #[test]
    fn test_io_gro_traj() -> Result<()> {
        let mut sys = System::from_file("tests/protein.pdb")?;
        println!(env!("OUT_DIR"));
        let groname = concat!(env!("OUT_DIR"), "/multi.gro");
        let mut w = FileHandler::create(groname)?;
        sys.set_time(1.0);
        w.write(&sys)?;
        sys.set_time(2.0);
        w.write(&sys)?;
        drop(w); // To flush buffer

        // Read it back
        let mut h = FileHandler::open(groname)?;
        let st = h.read_state()?;
        println!("t1={}", st.get_time());
        let st = h.read_state()?;
        println!("t2={}", st.get_time());
        Ok(())
    }

    #[test]
    fn test_iter_gro_traj() -> Result<()> {
        let mut h = FileHandler::open("tests/multi.gro")?;
        let _ = h.read_topology()?;
        for st in h.into_iter() {
            println!("{}", st.get_time());
        }
        Ok(())
    }

    #[test]
    fn xyz_test() -> anyhow::Result<()> {
        let sys = System::from_file("tests/test.xyz")?;
        for atom in sys.iter_atoms() {
            println!("mass = {}", atom.get_mass());
        }
        Ok(())
    }

    #[test]
    fn dcd_roundtrip() -> anyhow::Result<()> {
        // Read frames from XTC, write to DCD, read back and compare
        let xtc_path = "tests/protein.xtc";
        let dcd_path = concat!(env!("OUT_DIR"), "/roundtrip.dcd");

        // Collect reference states from XTC
        let ref_states: Vec<State> = FileHandler::open(xtc_path)?.into_iter().collect();
        assert!(!ref_states.is_empty(), "No frames read from XTC");

        // Write all frames to DCD
        let mut writer = FileHandler::create(dcd_path)?;
        for st in &ref_states {
            writer.write_state(st)?;
        }
        drop(writer);

        // Read back and compare
        let dcd_states: Vec<State> = FileHandler::open(dcd_path)?.into_iter().collect();
        assert_eq!(ref_states.len(), dcd_states.len(), "Frame count mismatch");

        for (fr, (ref_st, dcd_st)) in ref_states.iter().zip(dcd_states.iter()).enumerate() {
            assert_eq!(
                ref_st.coords.len(),
                dcd_st.coords.len(),
                "Atom count mismatch at frame {fr}"
            );
            for (i, (rp, dp)) in ref_st.coords.iter().zip(dcd_st.coords.iter()).enumerate() {
                let d = (rp - dp).norm();
                assert!(d < 1e-3, "Coord mismatch at frame {fr} atom {i}: diff={d}");
            }
            // Box comparison
            match (&ref_st.pbox, &dcd_st.pbox) {
                (Some(rb), Some(db)) => {
                    let (rl, ra) = rb.to_vectors_angles();
                    let (dl, da) = db.to_vectors_angles();
                    for k in 0..3 {
                        assert!(
                            (rl[k] - dl[k]).abs() < 1e-4,
                            "Box length mismatch at frame {fr}"
                        );
                        assert!(
                            (ra[k] - da[k]).abs() < 0.01,
                            "Box angle mismatch at frame {fr}"
                        );
                    }
                }
                (None, None) => {}
                _ => panic!("Box presence mismatch at frame {fr}"),
            }
        }

        Ok(())
    }

    #[test]
    fn dcd_seek() -> anyhow::Result<()> {
        let xtc_path = "tests/protein.xtc";
        let dcd_path = concat!(env!("OUT_DIR"), "/seek_test.dcd");

        // Write a few frames to DCD
        let ref_states: Vec<State> = FileHandler::open(xtc_path)?.into_iter().take(5).collect();
        let mut writer = FileHandler::create(dcd_path)?;
        for st in &ref_states {
            writer.write_state(st)?;
        }
        drop(writer);

        // Seek to last, then to frame 1
        let mut reader = FileHandler::open(dcd_path)?;
        reader.seek_last()?;
        let last = reader.read_state()?;
        let last_ref = &ref_states[ref_states.len() - 1];
        let d = (last.coords[0] - last_ref.coords[0]).norm();
        assert!(d < 1e-3, "seek_last coord diff={d}");

        reader.seek_frame(1)?;
        let fr1 = reader.read_state()?;
        let fr1_ref = &ref_states[1];
        let d = (fr1.coords[0] - fr1_ref.coords[0]).norm();
        assert!(d < 1e-3, "seek_frame(1) coord diff={d}");

        Ok(())
    }

    #[test]
    fn trr_read() -> anyhow::Result<()> {
        // Read TRR and verify it parses correctly
        let trr_states: Vec<State> = FileHandler::open("tests/protein.trr")?
            .into_iter()
            .collect();
        assert!(!trr_states.is_empty(), "No frames read from TRR");

        // All frames must have atoms and a periodic box
        for (fr, st) in trr_states.iter().enumerate() {
            assert!(!st.coords.is_empty(), "Frame {fr} has no coords");
            assert!(st.pbox.is_some(), "Frame {fr} has no periodic box");
            // Coordinates should be finite and within a sane range (~nm scale)
            for p in &st.coords {
                assert!(
                    p.x.is_finite() && p.y.is_finite() && p.z.is_finite(),
                    "Non-finite coord at frame {fr}"
                );
            }
        }

        // Times should be monotonically increasing
        for w in trr_states.windows(2) {
            assert!(
                w[1].time > w[0].time,
                "Times not monotonic: {} -> {}",
                w[0].time,
                w[1].time
            );
        }

        println!(
            "TRR: {} frames, {} atoms, t=[{:.1}..{:.1}] ps",
            trr_states.len(),
            trr_states[0].coords.len(),
            trr_states[0].time,
            trr_states.last().unwrap().time
        );

        Ok(())
    }

    #[test]
    fn trr_roundtrip() -> anyhow::Result<()> {
        let trr_path = concat!(env!("OUT_DIR"), "/roundtrip.trr");

        let ref_states: Vec<State> = FileHandler::open("tests/protein.trr")?
            .into_iter()
            .collect();
        assert!(!ref_states.is_empty(), "No frames read from TRR");

        let mut writer = FileHandler::create(trr_path)?;
        for st in &ref_states {
            writer.write_state(st)?;
        }
        drop(writer);

        let rt_states: Vec<State> = FileHandler::open(trr_path)?.into_iter().collect();
        assert_eq!(ref_states.len(), rt_states.len(), "Frame count mismatch");

        for (fr, (rs, ts)) in ref_states.iter().zip(rt_states.iter()).enumerate() {
            assert_eq!(
                rs.coords.len(),
                ts.coords.len(),
                "Atom count mismatch at frame {fr}"
            );
            assert!(
                (rs.time - ts.time).abs() < 1e-4,
                "Time mismatch at frame {fr}"
            );
            for (i, (rp, tp)) in rs.coords.iter().zip(ts.coords.iter()).enumerate() {
                let d = (rp - tp).norm();
                assert!(d < 1e-6, "Coord mismatch at frame {fr} atom {i}: diff={d}");
            }
            match (&rs.pbox, &ts.pbox) {
                (Some(rb), Some(tb)) => {
                    let (rl, _) = rb.to_vectors_angles();
                    let (tl, _) = tb.to_vectors_angles();
                    for k in 0..3 {
                        assert!(
                            (rl[k] - tl[k]).abs() < 1e-6,
                            "Box length mismatch at frame {fr}"
                        );
                    }
                }
                (None, None) => {}
                _ => panic!("Box presence mismatch at frame {fr}"),
            }
        }

        Ok(())
    }

    #[test]
    fn trr_seek() -> anyhow::Result<()> {
        // Collect all frames as reference
        let ref_states: Vec<State> = FileHandler::open("tests/protein.trr")?
            .into_iter()
            .collect();
        assert!(
            ref_states.len() >= 3,
            "Need at least 3 frames for seek test"
        );

        let mut reader = FileHandler::open("tests/protein.trr")?;

        // seek_last
        reader.seek_last()?;
        let last = reader.read_state()?;
        let last_ref = ref_states.last().unwrap();
        let d = (last.coords[0] - last_ref.coords[0]).norm();
        assert!(d < 1e-6, "seek_last coord diff={d}");

        // seek_frame(1)
        reader.seek_frame(1)?;
        let fr1 = reader.read_state()?;
        let d = (fr1.coords[0] - ref_states[1].coords[0]).norm();
        assert!(d < 1e-6, "seek_frame(1) coord diff={d}");

        Ok(())
    }

    #[test]
    fn trr_seek_time() -> anyhow::Result<()> {
        let ref_states: Vec<State> = FileHandler::open("tests/protein.trr")?
            .into_iter()
            .collect();
        assert!(
            ref_states.len() >= 3,
            "Need at least 3 frames for seek_time test"
        );

        // Pick a middle frame
        let mid = ref_states.len() / 2;
        let target_time = ref_states[mid].time;

        let mut reader = FileHandler::open("tests/protein.trr")?;
        reader.seek_time(target_time)?;
        let st = reader.read_state()?;

        assert!(
            (st.time - target_time).abs() < 1e-4,
            "Time mismatch: got {} expected {}",
            st.time,
            target_time
        );
        let d = (st.coords[0] - ref_states[mid].coords[0]).norm();
        assert!(d < 1e-6, "seek_time coord diff={d}");

        Ok(())
    }

    #[test]
    fn trr_vel_forces_roundtrip() -> anyhow::Result<()> {
        // Build a synthetic State with coords, velocities, and forces
        let natoms = 10usize;
        let mut st = State::new_fake(natoms);
        st.time = 42.0;
        st.velocities = (0..natoms)
            .map(|i| Vel::new(i as Float * 0.1, i as Float * 0.2, i as Float * 0.3))
            .collect();
        st.forces = (0..natoms)
            .map(|i| Force::new(i as Float * 1.0, i as Float * 2.0, i as Float * 3.0))
            .collect();
        st.pbox = Some(PeriodicBox::from_vectors_angles(
            5.0, 5.0, 5.0, 90.0, 90.0, 90.0,
        )?);

        let trr_path = concat!(env!("OUT_DIR"), "/vel_force.trr");
        let mut writer = FileHandler::create(trr_path)?;
        writer.write_state(&st)?;
        drop(writer);

        let mut reader = FileHandler::open(trr_path)?;
        let rt = reader.read_state()?;

        assert_eq!(rt.coords.len(), natoms);
        assert!((rt.time - 42.0).abs() < 1e-4, "time mismatch");

        assert!(!rt.velocities.is_empty(), "velocities should be present");
        assert_eq!(rt.velocities.len(), natoms);
        for (i, v) in rt.velocities.iter().enumerate() {
            assert!((v.x - i as Float * 0.1).abs() < 1e-5, "vel.x mismatch at {i}");
            assert!((v.y - i as Float * 0.2).abs() < 1e-5, "vel.y mismatch at {i}");
            assert!((v.z - i as Float * 0.3).abs() < 1e-5, "vel.z mismatch at {i}");
        }

        assert!(!rt.forces.is_empty(), "forces should be present");
        assert_eq!(rt.forces.len(), natoms);
        for (i, f) in rt.forces.iter().enumerate() {
            assert!(
                (f.x - i as Float * 1.0).abs() < 1e-4,
                "force.x mismatch at {i}"
            );
            assert!(
                (f.y - i as Float * 2.0).abs() < 1e-4,
                "force.y mismatch at {i}"
            );
            assert!(
                (f.z - i as Float * 3.0).abs() < 1e-4,
                "force.z mismatch at {i}"
            );
        }

        Ok(())
    }

    #[test]
    fn trr_write_state_pick_coords_only() -> anyhow::Result<()> {
        let natoms = 5usize;
        let mut st = State::new_fake(natoms);
        st.velocities = (0..natoms).map(|i| Vel::new(i as Float, 0.0, 0.0)).collect();
        st.pbox = Some(PeriodicBox::from_vectors_angles(
            4.0, 4.0, 4.0, 90.0, 90.0, 90.0,
        )?);

        let trr_path = concat!(env!("OUT_DIR"), "/coords_only.trr");
        let mut writer = FileHandler::create(trr_path)?;
        writer.write_state_pick(&st, true, false, false)?;
        drop(writer);

        let mut reader = FileHandler::open(trr_path)?;
        let rt = reader.read_state()?;
        assert_eq!(rt.coords.len(), natoms);
        assert!(
            rt.velocities.is_empty(),
            "velocities should not have been written"
        );
        assert!(rt.forces.is_empty(), "forces should not have been written");

        Ok(())
    }

    #[test]
    fn gro_vel_roundtrip() -> anyhow::Result<()> {
        // membr.gro has velocity columns — read it and write it back, check vels survive
        let mut reader = FileHandler::open("tests/membr.gro")?;
        let (top, st) = reader.read()?;
        assert!(!st.velocities.is_empty(), "membr.gro should have velocities");

        let vels_in = st.velocities.clone();

        let gro_path = concat!(env!("OUT_DIR"), "/vel_roundtrip.gro");
        let sys = System::new(top, st)?;
        let mut writer = FileHandler::create(gro_path)?;
        writer.write(&sys.select_all_bound())?;
        drop(writer);

        let mut reader2 = FileHandler::open(gro_path)?;
        let (_, st2) = reader2.read()?;
        let vels_out = &st2.velocities;
        assert!(!vels_out.is_empty(), "velocities should survive GRO roundtrip");
        assert_eq!(vels_in.len(), vels_out.len());
        for (i, (vi, vo)) in vels_in.iter().zip(vels_out.iter()).enumerate() {
            assert!((vi.x - vo.x).abs() < 1e-3, "vel.x mismatch at atom {i}");
            assert!((vi.y - vo.y).abs() < 1e-3, "vel.y mismatch at atom {i}");
            assert!((vi.z - vo.z).abs() < 1e-3, "vel.z mismatch at atom {i}");
        }

        Ok(())
    }
}
