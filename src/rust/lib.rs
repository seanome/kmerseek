pub mod alphabets;
pub mod aminoacid;
pub mod bit_scores;
pub mod chance_regions;
pub mod chance_simulation;
pub mod config;
pub mod errors;
pub mod evalue;
pub mod hash_functions;
pub mod index;
pub mod io;
pub mod iterators;
pub mod kmer;
pub mod kmer_protein_index;
pub mod metrics;
pub mod pair;
pub mod profile;
pub mod search;
pub mod seg;
pub mod signature;
pub mod significance;
pub mod sketch;
pub mod types;

#[cfg(test)]
mod tests;

// Re-export main types for easier access
pub use aminoacid::AminoAcidAmbiguity;
pub use index::ProteomeIndex;
pub use signature::SEED;
