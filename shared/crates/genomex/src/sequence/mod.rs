/// Genetic sequence-related utilities and functions, including reverse 
/// complement calculation, IUPAC code handling, and sequence retrieval and 
/// alignment.

// modules
mod rev_comp;
mod iupac;
mod faidx;
mod smith_waterman;
// mod extension;

// re-exports
pub use rev_comp::*;
pub use iupac::*;
pub use faidx::*;
pub use smith_waterman::*;
// pub use extension::*;
