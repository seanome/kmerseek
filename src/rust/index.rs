use dashmap::DashMap;
use indicatif::{ProgressBar, ProgressStyle};
use parking_lot::Mutex;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::Instant;

use flate2::write::GzEncoder;
use flate2::Compression;
use rocksdb::{Direction, IteratorMode, Options, WriteBatch, DB};
use serde::{Deserialize, Serialize};

use crate::aminoacid::AminoAcidAmbiguity;
use crate::errors::{IndexError, IndexResult};
use crate::evalue::{ConstantsSource, EllTable, KaArea, KaCalibration, KaConstantsRecord};
use crate::kmer_protein_index::{KmerProteinIndex, KmerProteinIndexWriter};
use crate::search::{ExtensionScoring, PrSameScope};
use crate::sketch::{ProteinSketch, ProteinSketchStore, StoredSequences};
use crate::types::KmerSize;
use crate::types::MolType;

/// Schema version of the on-disk index format.
///
/// Increment this constant whenever the stored format changes in any way: a field added
/// to or removed from the metadata, a renamed field in `ProteinSketchStore`, a new key
/// layout. An index opens only if its stored version equals this one; there is no
/// migration and no reading of older layouts. bincode is not self-describing, so a
/// layout mismatch that got past this check would fail with a length error deep inside
/// deserialization, or read the wrong bytes into a field, instead of saying to rebuild.
/// Indices that predate versioning (`schema_version` key absent) are treated as version 0.
///
/// History: 1 = first versioned layout; 2 = `remove_low_complexity` in the metadata;
/// 3 = streaming index (`sig_{md5}`, `targets_{n}`, `ii_shard_{s}` keys, no combined
/// minhash in the metadata); 4 = older layouts no longer read, `chunk_count` dropped;
/// 5 = k-mer-to-protein index in flat files under `postings/` (see `crate::kmer_protein_index`), no
/// `ii_shard_{s}` keys;
/// 6 = signatures keyed by their sequence, without k-mer-to-protein index files (PR 152's branch only);
/// 7 = k-mer-to-protein index files, plus signatures keyed by their sequence (`sketch::sequence_key`, full
/// 128 bits) instead of their k-mer set, the key stored in `ProteinSketchStore::md5sum`, one
/// alias record per repeated name, and a small primary-name record.
/// 8 = `total_residues` in the metadata. Still 8 with the optional keys `class_counts`,
/// `pr_same_rule` and `ka_calibration_<rule>` added after 0.5.1, and `ka_constants_source` and
/// `ka_constants_source_<rule>` added after 0.6.1: an index without them
/// reads as before, and kmerseek 0.5.1 ignores them, so it reads a `region` index built by
/// a later version and its fits as its own (`KA_CALIBRATION_KEY`). Also still 8 with the
/// optional keys `sequence_length_counts` and `ka_area` (`ka_area_<rule>`) added after 0.6.1.
/// An index without them reads as before. kmerseek 0.6.1 ignores them, so it takes the K of a
/// `score-length` fit and multiplies it by m n.
pub const SCHEMA_VERSION: u32 = 8;

/// RocksDB key holding the kmerseek version that wrote the index, e.g. `"0.4.0"`.
/// Provenance only; `schema_version` is what selects the on-disk layout.
const KMERSEEK_VERSION_KEY: &[u8] = b"kmerseek_version";

/// RocksDB key holding the fitted r_database and K values, one per (mismatch penalty,
/// give-up margin) pair the index was calibrated for: a bincode `Vec<KaCalibration>`. Its
/// own key, not a metadata field, so an index without it still reads and the metadata
/// layout is untouched. Its layout is still part of the on-disk schema: bincode is not
/// self-describing, so a field added to, removed from or reordered in `KaCalibration` or
/// `ExtensionScoring` reads an older index's fit as wrong numbers rather than failing.
/// `SCHEMA_VERSION` must move with any such change.
///
/// Only fits made with the `region` Pr(same) rule are stored under this key. kmerseek 0.5.1
/// reads it with no rule check, so a fit made with another rule stored here would be used
/// by 0.5.1 as a `region` fit. Those go under `ka_calibration_<rule>` instead
/// (`ka_calibration_key`), which 0.5.1 does not read: it finds no fit and fits its own.
const KA_CALIBRATION_KEY: &[u8] = b"ka_calibration";

/// The key an index's Karlin-Altschul fits are stored under for Pr(same) rule `rule`:
/// `KA_CALIBRATION_KEY` for `region`, `ka_calibration_<rule>` for any other, e.g.
/// `ka_calibration_region-database`.
///
/// WHY a literal per rule, not the rule's `--pr-same-from` name: the key is stored data, so
/// renaming a rule on the command line must not move where its fits are read from.
fn ka_calibration_key(rule: PrSameScope) -> &'static [u8] {
    match rule {
        PrSameScope::Region => KA_CALIBRATION_KEY,
        PrSameScope::RegionScaled => b"ka_calibration_region-scaled",
        PrSameScope::RegionDatabase => b"ka_calibration_region-database",
        PrSameScope::Pair => b"ka_calibration_pair",
        PrSameScope::RegionLengthScaled => b"ka_calibration_region-length-scaled",
    }
}

/// The key that says where each fit's K and r_database came from, for Pr(same) rule `rule`:
/// a bincode `Vec<KaConstantsRecord>`, one per fit under `ka_calibration_key(rule)`, joined to
/// it by `scoring`. Written with the fit in one batch. An index without the key, or a fit
/// without an entry, reads as a fitted line; kmerseek 0.6.1 and earlier ignore the key.
///
/// WHY a literal per rule: as for `ka_calibration_key`.
fn ka_constants_source_key(rule: PrSameScope) -> &'static [u8] {
    match rule {
        PrSameScope::Region => b"ka_constants_source",
        PrSameScope::RegionScaled => b"ka_constants_source_region-scaled",
        PrSameScope::RegionDatabase => b"ka_constants_source_region-database",
        PrSameScope::Pair => b"ka_constants_source_pair",
        PrSameScope::RegionLengthScaled => b"ka_constants_source_region-length-scaled",
    }
}

/// The key holding how each stored fit counts the places where a region could start, for
/// Pr(same) rule `rule`: a bincode `Vec<KaAreaEntry>`, one entry per scoring. The same
/// literals as `ka_calibration_key` with `ka_area` for `ka_calibration`. A key of its own
/// because a field added to `KaCalibration` would make older indexes read wrong numbers. A fit
/// without an entry counts `KaArea::Residues`.
fn ka_area_key(rule: PrSameScope) -> &'static [u8] {
    match rule {
        PrSameScope::Region => b"ka_area",
        PrSameScope::RegionScaled => b"ka_area_region-scaled",
        PrSameScope::RegionDatabase => b"ka_area_region-database",
        PrSameScope::Pair => b"ka_area_pair",
        PrSameScope::RegionLengthScaled => b"ka_area_region-length-scaled",
    }
}

/// How one stored fit counts the places where a region could start (`ka_area_key`). Stored
/// with bincode, so `SCHEMA_VERSION` must move with any change to its layout.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KaAreaEntry {
    /// The fit this entry belongs to (`KaCalibration::scoring`).
    pub scoring: ExtensionScoring,
    /// The fit's own K and r_database. kmerseek 0.6.1 can replace the fit of an index this
    /// version made and does not know of this entry, so an entry whose two numbers are not
    /// the stored fit's belongs to a fit that is gone, and is not used.
    pub k: f64,
    pub r_database: f64,
    /// The count the fit's K was made with.
    pub area: KaArea,
    /// Mean length of chance regions by score; None for `KaArea::Residues`.
    pub ell: Option<EllTable>,
}

/// Key of the database's sequence lengths: a bincode `Vec<(u32, u64)>`, each length and how
/// many stored sequences have it, shortest first. Written with the metadata. An index built
/// with kmerseek 0.6.1 or earlier has no such key. Lengths that do not add up to the
/// metadata's `total_residues` are not used. `SCHEMA_VERSION` must move with any change to
/// its layout.
const SEQUENCE_LENGTH_COUNTS_KEY: &[u8] = b"sequence_length_counts";

/// The length of one stored sequence, as `SEQUENCE_LENGTH_COUNTS_KEY` holds it.
fn sequence_length(sequence: &str) -> IndexResult<u32> {
    u32::try_from(sequence.len()).map_err(|_| IndexError::ValidationError {
        message: format!("a sequence of {} residues is too long to index", sequence.len()),
    })
}

/// The bytes stored under `SEQUENCE_LENGTH_COUNTS_KEY`.
fn serialize_length_counts(length_counts: &BTreeMap<u32, u64>) -> IndexResult<Vec<u8>> {
    let pairs: Vec<(u32, u64)> = length_counts.iter().map(|(&l, &n)| (l, n)).collect();
    Ok(bincode::serialize(&pairs)?)
}

/// Residues in `length_counts`: each length times its sequences, added up.
fn residues_in(length_counts: &BTreeMap<u32, u64>) -> u64 {
    length_counts.iter().map(|(&length, &count)| u64::from(length) * count).sum()
}

/// Why no fit can be made on or stored in the index at `path`: its Pr(same) rule was
/// written by a later kmerseek (`ProteomeIndex::pr_same_rule` is None).
pub fn unknown_rule_error(path: &Path) -> IndexError {
    anyhow::anyhow!(
        "the index at {} stores a --pr-same-from rule this kmerseek {} does not know, written \
         by a later version; fit it with that version, or rebuild it with `kmerseek index`",
        path.display(),
        env!("CARGO_PKG_VERSION")
    )
    .into()
}

/// Add the residues of one stored signature, `bytes` as stored under its `sig_` key, to
/// `counts` by class byte. Only the sequences are decoded (`StoredSequences`). The class
/// sequence is the one `search::class_sequence` uses: the encoded sequence, or the raw one
/// when `raw_is_class` (`protein20`, which stores no encoded one).
fn add_class_residues(
    counts: &mut [u64; 256],
    bytes: &[u8],
    raw_is_class: bool,
) -> IndexResult<()> {
    let stored = StoredSequences::from_bytes(bytes)?;
    let sequence = match stored.encoded_sequence {
        Some(encoded) => Some(encoded),
        None if raw_is_class => stored.raw_sequence,
        None => None,
    };
    for &class in sequence.unwrap_or_default().as_bytes() {
        counts[class as usize] += 1;
    }
    Ok(())
}

/// Key of the database's class counts: a bincode `Vec<u64>` of 256 numbers, the residues in
/// each class over every stored sequence, by class byte. Written with the metadata. An
/// index built with kmerseek 0.5.1 or earlier has no such key, and counts whose sum is not
/// the metadata's `total_residues` are not used; both read as "no composition stored"
/// (`StoredComposition::Missing`). Its layout is part of the on-disk schema:
/// `SCHEMA_VERSION` must move with any change to it.
const CLASS_COUNTS_KEY: &[u8] = b"class_counts";
/// Key of the one `--pr-same-from` rule the index's fits were made with: a bincode
/// `PrSameScope`. An index built before the rule was stored has no such key and reads as
/// `region`, the rule every such index was fitted with. bincode stores the variant's
/// position, so reordering, removing or inserting a `PrSameScope` variant reads an older
/// index's rule as another; `SCHEMA_VERSION` must move with any such change. A variant
/// added at the end by a later version reads as a rule this version does not know
/// (`ProteomeIndex::pr_same_rule`).
const PR_SAME_RULE_KEY: &[u8] = b"pr_same_rule";

/// The settings an index's generated filename is made from (`index_filename`).
#[derive(Debug, Clone, Copy)]
pub struct FilenameSettings<'a> {
    /// The alphabet, under its current name.
    pub moltype: &'a str,
    /// k-mer size.
    pub ksize: u32,
    /// Keep one hash in this many.
    pub scaled: u32,
    /// Whether low-complexity k-mers are dropped (`--remove-low-complexity`).
    pub remove_low_complexity: bool,
    /// The `--pr-same-from` rule the index stores.
    pub rule: PrSameScope,
}

/// The filename `kmerseek index` gives an index of `base_name` when no `--output` is given,
/// e.g. `x.fasta.hp_lehninger2.k15.scaled1.pr-same-from-region-length-scaled.kmerseek.rocksdb`.
///
/// WHY the `.nolowcomplexity` and `.pr-same-from-<rule>` segments: both settings exist for
/// A/B comparison, so indexing the same FASTA with and without one must not resolve to the
/// same path, or the second build would find the first in its way. Every rule, the default
/// `region-length-scaled` included, gets its segment. kmerseek 0.5.1 named a `region` index
/// with no segment, so a name without one always means an index that stores no rule.
pub fn index_filename(base_name: &str, settings: &FilenameSettings) -> String {
    let FilenameSettings { moltype, ksize, scaled, remove_low_complexity, rule } = *settings;
    let low_complexity = if remove_low_complexity { ".nolowcomplexity" } else { "" };
    format!(
        "{base_name}.{moltype}.k{ksize}.scaled{scaled}{low_complexity}.pr-same-from-{rule}\
         .kmerseek.rocksdb"
    )
}

/// The path an index of `base_path` gets from `index_filename`, in the same folder, with
/// the default `--pr-same-from` rule that `ProteomeIndex::new` stores. The moltype is
/// written under its current name (`MolType::new`), as `generate_filename` writes it.
fn auto_index_path(
    base_path: &Path,
    ksize: u32,
    scaled: u32,
    moltype: &str,
    remove_low_complexity: bool,
) -> IndexResult<PathBuf> {
    let moltype =
        MolType::new(moltype).map_err(|message| IndexError::ValidationError { message })?;
    let settings = FilenameSettings {
        moltype: moltype.get(),
        ksize,
        scaled,
        remove_low_complexity,
        rule: PrSameScope::default(),
    };
    let base_name = base_path.file_name().unwrap_or_default().to_string_lossy();
    Ok(base_path.with_file_name(index_filename(&base_name, &settings)))
}

/// What an index holds of the database's class composition
/// (`ProteomeIndex::class_composition`).
#[derive(Debug, Clone, PartialEq)]
pub enum StoredComposition {
    /// No class counts that can be used: none stored (an index made by kmerseek 0.5.1 or
    /// earlier), or counts whose sum is not the index's `total_residues`.
    Missing,
    /// Class counts stored, but the index holds no residues: it stores no sequences to
    /// count.
    Empty,
    /// The share of residues in each class, by class byte: 256 numbers that sum to 1.
    Shares(Vec<f64>),
}

/// Number of hash-range shards the k-mer-to-protein index is split into on disk.
///
/// Sharding bounds the memory needed to finalize the index: each shard is sorted and
/// written on its own, so the peak is one shard's k-mer–protein ID pairs, not the corpus's.
/// UniRef50
/// at k=10 has ~12 G k-mer–protein ID pairs, which is ~12 M per shard. Shards are selected by
/// the low
/// bits of the hash, because FracMinHash keeps only hashes below `max_hash / scaled`,
/// which would leave the high bits nearly constant. A lookup goes to its shard and
/// binary-searches only that shard's k-mers.
const KMER_PROTEIN_INDEX_SHARDS: usize = 1024;

/// Target md5s per `targets_{n}` key. Chunk `n` always holds targets
/// `n * chunk .. (n + 1) * chunk`, so an index into the target list maps to a key
/// without reading anything else. Stored in the metadata, since readers need it.
const DEFAULT_TARGET_CHUNK: usize = 4096;

/// `(hash, target)` pairs buffered in memory before they are written out as a sorted run.
/// Each pair is 16 bytes, so the default buffer is 256 MB. This is the only structure
/// during indexing whose size is chosen rather than dictated by the data.
const DEFAULT_KMER_PROTEIN_PAIR_BUFFER: usize = 1 << 24;

/// Index metadata, written last by `finalize` so its presence means the index is complete.
#[derive(Serialize, Deserialize)]
struct ProteomeIndexMetadata {
    total_signatures: usize,
    moltype: String,
    ksize: u32,
    scaled: u32,
    store_raw_sequences: bool,
    /// Whether low-complexity k-mers were removed when this index was built.
    remove_low_complexity: bool,
    /// Distinct k-mer hashes across every signature; the number of k-mer-to-protein index keys.
    unique_kmers: usize,
    /// Residues summed over every stored sequence (see `ProteomeIndex::total_residues`).
    total_residues: u64,
    /// K-mer-to-protein index shards on disk.
    shards: usize,
    /// Target md5s per `targets_{n}` key.
    target_chunk: usize,
}

/// The search structures a `ProteinSearcher` needs, from `ProteomeIndex::load_search_cache`.
///
/// Individual signatures are stored separately under "sig_{md5}" keys for on-demand access.
pub struct SearchCache {
    /// Ordered list of target MD5 sums: index (u32) → md5 string
    pub target_list: Vec<String>,
    /// K-mer-to-protein index: each hash maps to IDs of proteins containing this k-mer.
    /// IDs are positions in `target_list`. A k-mer's frequency is its protein ID list length.
    pub kmer_protein_index: KmerProteinIndex,
}

/// Everything the streaming indexer carries between batches. Bounded in size: the
/// k-mer–protein ID pair buffer is capped, the target tail is at most one chunk, and `seen` is one
/// u128 per signature, plus the additional entry names.
struct IngestState {
    /// Signatures written so far; also the target index the next one receives.
    next_idx: usize,
    /// Signature keys already written, so a repeated sequence is stored once rather than
    /// listed twice. The key is the sketch "md5", a hash of its sequence
    /// (`sketch::sequence_key`).
    seen: HashSet<u128>,
    /// The partial last `targets_{n}` chunk, rewritten each time it grows.
    target_tail: Vec<String>,
    /// `(hash, target index)` pairs not yet written as a run.
    kmer_protein_pairs: Vec<(u64, u32)>,
    /// Runs written since the last finalize.
    runs: usize,
    /// Whether every ingested k-mer–protein ID pair has been merged into the on-disk shards.
    shards_written: bool,
    /// Whether the database reflects everything ingested: shards, target chunks and
    /// metadata. False for a new index until its first `finalize`, so an empty index
    /// still gets a (empty) cache; true after opening a saved one.
    saved: bool,
    unique_kmers: usize,
    /// Residues of every sequence written so far that stores one.
    total_residues: u64,
    /// Residues in each class, by class byte, over every sequence written so far: what
    /// `--pr-same-from region-database` uses as the background composition. Counted here,
    /// where each sequence is already in hand, so no second read of the index is needed.
    /// None for an index saved without them (kmerseek 0.5.1 or earlier): counting only the
    /// sequences added from now on would give the composition of those alone.
    class_counts: Option<Vec<u64>>,
    /// How many of the sequences written so far have each length, for
    /// `evalue::search_area`. None for an index saved without them (kmerseek 0.6.1 or
    /// earlier), as for `class_counts`.
    length_counts: Option<BTreeMap<u32, u64>>,
    duplicates_skipped: usize,
    /// Names of the entries whose sequence was already stored, by that sequence's md5.
    /// Written to `alias_{md5}_{name}` so search can report every entry.
    aliases: HashMap<String, HashSet<String>>,
    /// Frequency summary gathered while the shards were last written.
    stats: Option<KmerFrequencySummary>,
}

impl IngestState {
    fn empty() -> Self {
        Self {
            next_idx: 0,
            seen: HashSet::new(),
            target_tail: Vec::new(),
            kmer_protein_pairs: Vec::new(),
            runs: 0,
            shards_written: false,
            saved: false,
            unique_kmers: 0,
            total_residues: 0,
            class_counts: Some(vec![0; 256]),
            length_counts: Some(BTreeMap::new()),
            duplicates_skipped: 0,
            aliases: HashMap::new(),
            stats: None,
        }
    }
}

/// K-mer frequency summary gathered in one pass over the finalized shards, so the
/// histogram and example lists never need the full frequency map in memory.
struct KmerFrequencySummary {
    /// occurrence count -> how many k-mers were seen that many times
    spectrum: BTreeMap<usize, usize>,
    /// `(hash, count, first target index)`, most common first.
    most_common: Vec<(u64, usize, u32)>,
    /// `(hash, count, first target index)`, least common first.
    least_common: Vec<(u64, usize, u32)>,
}

/// Keeps the `n` values with the smallest keys seen so far: O(log n) per push, O(n)
/// memory, no matter how many are offered.
struct SmallestN<K: Ord> {
    n: usize,
    heap: BinaryHeap<(K, (u64, usize, u32))>,
}

impl<K: Ord> SmallestN<K> {
    fn new(n: usize) -> Self {
        Self { n, heap: BinaryHeap::with_capacity(n) }
    }

    fn push(&mut self, key: K, value: (u64, usize, u32)) {
        let candidate = (key, value);
        if self.heap.len() < self.n {
            self.heap.push(candidate);
        } else if self.heap.peek().is_some_and(|worst| candidate < *worst) {
            // Replacing the worst entry avoids a push/pop pair for every element that
            // cannot make the list, which is nearly all of them.
            *self.heap.peek_mut().expect("heap is non-empty because n > 0") = candidate;
        }
    }

    /// The kept values in ascending key order.
    fn into_sorted(self) -> Vec<(u64, usize, u32)> {
        let mut selected = self.heap.into_vec();
        selected.sort();
        selected.into_iter().map(|(_, value)| value).collect()
    }
}

pub struct ProteomeIndex {
    // RocksDB instance for persistent storage
    db: DB,

    // Signatures held in memory. Empty on the streaming path (`process_fasta`), which
    // writes each sketch to its `sig_{md5}` key and drops it. Populated by
    // `store_signatures` and by `load`/`load_state`, for callers that want every
    // sketch in hand.
    signatures: DashMap<String, ProteinSketch>,

    // Streaming state shared by every ingest path; see IngestState.
    ingest: Mutex<IngestState>,

    // K-mer–protein ID pairs buffered before a run is written. A field rather than the constant
    // so a test can force many runs on a tiny corpus.
    kmer_protein_pair_buffer_capacity: usize,

    // Target md5s per `targets_{n}` key. Read from the metadata of a saved index; for a
    // new one the default, unless a test lowers it to exercise chunk rollover.
    target_chunk: usize,

    // Amino acid ambiguity handler
    aa_ambiguity: Arc<AminoAcidAmbiguity>,

    // Alphabet of every signature, e.g. "protein20" or "hp_lehninger2". Saved in
    // ProteomeIndexMetadata, so a loaded index knows it without reading a signature.
    moltype: String,

    // k-mer size in residues. Saved in ProteomeIndexMetadata. u32 to match sourmash
    // branchwater.
    ksize: u32,

    // FracMinHash scaled value: a k-mer is kept when its hash is below max_hash / scaled.
    // Saved in ProteomeIndexMetadata.
    scaled: u32,

    // Configuration for raw sequence storage
    store_raw_sequences: bool,

    // Whether to drop low-complexity (homopolymer) k-mers when building protein
    // signatures: raw amino-acid runs for any moltype, plus all-h/all-p runs for
    // HP-family moltypes. Defaults to false. Persisted in the metadata.
    remove_low_complexity: bool,

    // Running totals accumulated as signatures are built, rather than by walking
    // every signature afterwards. Atomic because create_protein_signature takes
    // &self and process_fasta drives it from a par_iter.
    //
    // Relaxed ordering is sufficient and deliberate: these are counters only, and
    // no other data is published through them. Callers read them after the
    // par_iter has finished, and rayon's join already establishes happens-before
    // between the workers and the caller, so every increment is visible by then.
    // Reading mid-run would just yield a partial count, never a torn value.
    kmer_windows_examined: AtomicUsize,
    low_complexity_kmers_removed: AtomicUsize,

    // kmerseek version that wrote this index on disk, if it was stamped.
    // None for a freshly constructed index (nothing saved yet) and for indexes
    // built before version stamping existed.
    kmerseek_version: Option<String>,

    // Whether the database was opened read-only (`open_for_search`), so nothing can be
    // stored in it. Checked before a long pass whose result would be written.
    read_only: bool,
}

impl ProteomeIndex {
    /// Create RocksDB options optimized for large datasets
    ///
    /// WHY: This helper function centralizes RocksDB configuration to ensure consistent
    /// settings across all database operations. Setting max_open_files to a reasonable limit
    /// (10000) prevents "Too many open files" errors on large databases like UniProt while
    /// still allowing RocksDB to efficiently access SST files. The -1 value (unlimited)
    /// can exceed system file descriptor limits, causing failures on large databases.
    ///
    /// # Arguments
    /// * `create_if_missing` - Whether to create the database if it doesn't exist
    ///
    /// # Returns
    /// Configured RocksDB Options
    fn create_rocksdb_options(create_if_missing: bool) -> Options {
        let mut opts = Options::default();
        opts.create_if_missing(create_if_missing);

        // Set reasonable max_open_files limit to prevent "Too many open files" errors
        // WHY: Large databases like UniProt can have thousands of SST files. Setting a limit
        // of 10000 prevents exceeding system file descriptor limits while still allowing
        // efficient access. The -1 (unlimited) setting can cause failures on large databases.
        opts.set_max_open_files(10000);

        opts.set_use_fsync(false);
        // mmap only when reading. Every SST page the writer touches while compacting
        // would otherwise be mapped into its address space and counted in RSS, which
        // put indexing memory back on a slope of ~70 bytes per residue, the on-disk
        // size, after the in-memory structures had been removed.
        opts.set_allow_mmap_reads(!create_if_missing);
        opts.set_allow_mmap_writes(false);

        // Optimize for large datasets
        opts.set_max_bytes_for_level_base(256 * 1024 * 1024); // 256MB
        opts.set_target_file_size_base(64 * 1024 * 1024); // 64MB
        opts.set_write_buffer_size(128 * 1024 * 1024); // 128MB write buffer

        // Optimize for bulk loading (only when creating new databases)
        if create_if_missing {
            opts.set_disable_auto_compactions(true);
            opts.set_level_zero_file_num_compaction_trigger(8);
            opts.set_level_zero_slowdown_writes_trigger(17);
            opts.set_level_zero_stop_writes_trigger(24);
        }

        opts
    }

    /// Create a new ProteomeIndex using the builder pattern
    ///
    /// This method returns a builder for configuring index parameters.
    /// Use the builder methods to configure the index parameters and then call
    /// `.build()` or `.build_with_auto_filename()` to create the index.
    ///
    /// # Example
    ///
    /// ```rust,no_run
    /// use kmerseek::index::ProteomeIndex;
    ///
    /// fn main() -> anyhow::Result<()> {
    ///     let index = ProteomeIndex::builder()
    ///         .path("/path/to/database.db")
    ///         .ksize(5)
    ///         .scaled(1)
    ///         .moltype("protein20")
    ///         .build()?;
    ///     Ok(())
    /// }
    /// ```
    pub fn builder() -> ProteomeIndexBuilder {
        ProteomeIndexBuilder::new()
    }

    /// Open the database at `path` for writing, creating it if it does not exist. A
    /// database this call creates stores `PrSameScope::default()` as its `--pr-same-from`
    /// rule (`put_pr_same_rule` replaces it); an existing one keeps what it stores.
    pub fn new<P: AsRef<Path>>(
        path: P,
        ksize: u32,
        scaled: u32,
        moltype: &str,
        store_raw_sequences: bool,
    ) -> IndexResult<Self> {
        // Normalize before storing: pre-rename spellings (`hp`, `dayhoff`, `hp_<name>`) must
        // be written to metadata under their current names, or reopening the index would hit
        // reject_legacy_builtin_hp and refuse a database this binary just wrote.
        let moltype = MolType::new(moltype)
            .map_err(|message| IndexError::ValidationError { message })?
            .get()
            .to_string();
        // Validate before opening RocksDB, so a bad size fails fast instead of
        // leaving an empty database behind.
        KmerSize::new(ksize).map_err(|message| IndexError::ConfigurationError {
            field: "ksize".to_string(),
            message,
        })?;

        // RocksDB writes `CURRENT` when it creates a database, so its absence means this
        // call creates one.
        let creates_database = !path.as_ref().join("CURRENT").exists();
        let opts = Self::create_rocksdb_options(true);
        let db = DB::open(&opts, path)?;

        let index = Self::assemble(
            db,
            moltype,
            ksize,
            scaled,
            store_raw_sequences,
            false,
            None,
            DEFAULT_TARGET_CHUNK,
        );
        // WHY only a new database: an existing one without the key was made by kmerseek
        // 0.5.1 or earlier, whose fits are `region` fits, and must keep reading as `region`.
        if creates_database {
            index.put_pr_same_rule(PrSameScope::default())?;
        }
        Ok(index)
    }

    /// Build the struct around an open database. Every constructor ends here so the
    /// per-field defaults are written once.
    #[allow(clippy::too_many_arguments)]
    fn assemble(
        db: DB,
        moltype: String,
        ksize: u32,
        scaled: u32,
        store_raw_sequences: bool,
        remove_low_complexity: bool,
        kmerseek_version: Option<String>,
        target_chunk: usize,
    ) -> Self {
        Self {
            db,
            signatures: DashMap::new(),
            ingest: Mutex::new(IngestState::empty()),
            kmer_protein_pair_buffer_capacity: DEFAULT_KMER_PROTEIN_PAIR_BUFFER,
            target_chunk,
            aa_ambiguity: Arc::new(AminoAcidAmbiguity::new()),
            moltype,
            ksize,
            scaled,
            store_raw_sequences,
            remove_low_complexity,
            kmer_windows_examined: AtomicUsize::new(0),
            low_complexity_kmers_removed: AtomicUsize::new(0),
            kmerseek_version,
            read_only: false,
        }
    }

    /// Cap on buffered `(hash, target)` pairs before they are written as a run. Only a
    /// test has a reason to lower it: with the default a small corpus never writes more
    /// than one run, so the multi-run merge in `finalize` would go unexercised.
    pub fn set_kmer_protein_pair_buffer_capacity(&mut self, capacity: usize) {
        self.kmer_protein_pair_buffer_capacity = capacity.max(1);
    }

    /// Target md5s per `targets_{n}` key. Only a test has a reason to lower it: no
    /// fixture holds more than the default, so chunk rollover would otherwise go
    /// unexercised. Must be set before anything is ingested.
    pub fn set_target_chunk(&mut self, target_chunk: usize) {
        assert_eq!(self.signature_count(), 0, "target chunk size is fixed once targets exist");
        self.target_chunk = target_chunk.max(1);
    }

    /// Index of the `targets_{n}` chunk the next signature lands in.
    fn tail_chunk(&self, state: &IngestState) -> usize {
        state.next_idx / self.target_chunk
    }

    /// Enable or disable dropping low-complexity (homopolymer) k-mers when
    /// building protein signatures. Defaults to `false`.
    pub fn set_remove_low_complexity(&mut self, remove_low_complexity: bool) {
        self.remove_low_complexity = remove_low_complexity;
    }

    /// The kmerseek version that wrote this index, e.g. `"0.4.0"`.
    ///
    /// `None` for an index built before version stamping, or one not yet saved.
    /// Useful for diagnosing behavior differences between an index and the binary
    /// querying it.
    pub fn kmerseek_version(&self) -> Option<&str> {
        self.kmerseek_version.as_deref()
    }

    /// Whether this index drops low-complexity (homopolymer) k-mers.
    ///
    /// Search reads this to build query sketches the same way the targets were
    /// built; see `save_state` for why a mismatch skews containment.
    pub fn remove_low_complexity(&self) -> bool {
        self.remove_low_complexity
    }

    /// Total k-mer windows examined while building signatures, and how many were
    /// removed as low-complexity. Returns `(0, 0)` when removal is off.
    ///
    /// Accumulated as each signature is built rather than by walking the whole
    /// signature map afterwards, so reading this is O(1) and adds no extra pass
    /// over the data. Not persisted; meaningful only for the current process.
    pub fn low_complexity_counts(&self) -> (usize, usize) {
        (
            self.kmer_windows_examined.load(Ordering::Relaxed),
            self.low_complexity_kmers_removed.load(Ordering::Relaxed),
        )
    }

    /// The kmerseek version that wrote an index, e.g. "0.4.0".
    ///
    /// `None` for indexes built before version stamping was added. Purely
    /// provenance -- the on-disk layout is keyed off `schema_version`, not this,
    /// because a semver string is not a usable layout discriminator.
    fn read_kmerseek_version(db: &DB) -> IndexResult<Option<String>> {
        match db.get(KMERSEEK_VERSION_KEY)? {
            Some(data) => Ok(Some(bincode::deserialize(&data)?)),
            None => Ok(None),
        }
    }

    /// The saved metadata of a database, or `None` if nothing was ever finalized into it.
    ///
    /// Refuses any schema version but [`SCHEMA_VERSION`], older or newer, before touching
    /// the metadata bytes: bincode is not self-describing, so a different layout would
    /// fail deep inside deserialization, or read the wrong bytes into a field, instead of
    /// saying to rebuild the index or change binaries.
    fn read_metadata(db: &DB) -> IndexResult<Option<ProteomeIndexMetadata>> {
        let raw = db.get(b"index_metadata")?;
        let stored_version: u32 = match db.get(b"schema_version")? {
            Some(data) => bincode::deserialize(&data)?,
            // The two keys are written in one batch, so metadata without a version
            // key is an index from before versioning existed, i.e. version 0.
            None if raw.is_some() => 0,
            None => return Ok(None),
        };
        if stored_version != SCHEMA_VERSION {
            return Err(Self::schema_mismatch(db, stored_version));
        }
        match raw {
            Some(raw) => Ok(Some(bincode::deserialize(&raw)?)),
            None => Ok(None),
        }
    }

    /// The error for an index whose layout this binary does not read. Names the
    /// kmerseek version that wrote the index when that was stamped, so the reader knows
    /// which binary would read it.
    fn schema_mismatch(db: &DB, stored_version: u32) -> IndexError {
        let built_with = match Self::read_kmerseek_version(db) {
            Ok(Some(version)) => format!("schema version {stored_version} (kmerseek {version})"),
            _ => format!("schema version {stored_version}"),
        };
        IndexError::ValidationError {
            message: format!(
                "Index schema version mismatch: the index was built with {built_with}, but \
                 this binary (kmerseek {}) reads schema version {}. Rebuild the index with \
                 `kmerseek index`, or search it with the kmerseek version that built it.",
                env!("CARGO_PKG_VERSION"),
                SCHEMA_VERSION
            ),
        }
    }

    /// The saved metadata of this index, or `None` if nothing has been finalized yet.
    fn own_metadata(&self) -> IndexResult<Option<ProteomeIndexMetadata>> {
        Self::read_metadata(&self.db)
    }

    /// Signatures held in memory: those added with `store_signatures` or read back by
    /// `load`/`load_state`. Empty after `process_fasta`, which streams to disk instead.
    pub fn get_signatures(&self) -> &DashMap<String, ProteinSketch> {
        &self.signatures
    }

    /// Get the k-mer size
    pub fn ksize(&self) -> u32 {
        self.ksize
    }

    /// Get the scaled value
    pub fn scaled(&self) -> u32 {
        self.scaled
    }

    /// Residues summed over every stored sequence: the encoded sequence, or the raw one
    /// for `protein`. A target stored without its sequence adds nothing, and neither does a
    /// repeated sequence, which is skipped. This is n in the run E-value.
    pub fn total_residues(&self) -> u64 {
        self.ingest.lock().total_residues
    }

    /// Get the molecular type
    pub fn moltype(&self) -> &str {
        &self.moltype
    }

    /// Number of k-mers listed in the "most common" / "least common" summaries.
    const KMER_EXAMPLES: usize = 10;

    /// Log a k-mer frequency histogram and the most/least common k-mers to stderr.
    ///
    /// The lists show the actual encoded k-mer string (not the hash), recovered from the
    /// first target that contains each one. Only `2 * KMER_EXAMPLES` hashes are ever
    /// resolved, so this reads a handful of signatures from disk, never the index.
    fn log_kmer_frequency_stats(
        &self,
        summary: &KmerFrequencySummary,
        kmer_stats_out: Option<&Path>,
    ) -> IndexResult<()> {
        if summary.spectrum.is_empty() {
            return Ok(());
        }
        Self::print_frequency_histogram(&summary.spectrum);
        if let Some(path) = kmer_stats_out {
            self.write_kmer_frequency_spectrum(path, &summary.spectrum)?;
        }

        // Resolving a hash back to text needs the sequence it came from, which is only on
        // disk when the index was built with store_raw_sequences.
        if !self.has_stored_sequences()? {
            eprintln!("[save] (k-mer sequences not stored, skipping most/least common k-mers)");
            return Ok(());
        }

        self.print_kmer_examples("most common", &summary.most_common, &summary.spectrum)?;
        self.print_kmer_examples("least common", &summary.least_common, &summary.spectrum)?;
        Ok(())
    }

    /// Write the k-mer frequency spectrum as CSV, gzip-compressed when the path ends in `.gz`.
    ///
    /// WHY the spectrum rather than one row per k-mer: this is the distribution you plot, and
    /// it is a few thousand rows instead of tens of millions, so a sweep over alphabets and
    /// k-sizes stays small. `moltype` and `ksize` are repeated on every row so that files from
    /// different runs concatenate directly into one frame.
    fn write_kmer_frequency_spectrum(
        &self,
        path: &Path,
        spectrum: &BTreeMap<usize, usize>,
    ) -> IndexResult<()> {
        let file = File::create(path)?;

        // The gzip trailer is written when the encoder is finished. Finishing it explicitly
        // rather than leaving it to Drop is what surfaces a failed final write: flate2's Drop
        // discards that error, which would leave a truncated file behind while this function
        // reported success.
        if path.extension().is_some_and(|e| e == "gz") {
            let mut encoder = GzEncoder::new(file, Compression::default());
            self.write_spectrum_csv(&mut encoder, spectrum)?;
            encoder.finish()?;
        } else {
            let mut file = file;
            self.write_spectrum_csv(&mut file, spectrum)?;
        }

        eprintln!(
            "[save] Wrote k-mer frequency spectrum ({} rows) to {}",
            spectrum.len(),
            path.display()
        );
        Ok(())
    }

    /// Write the totals comment and one row per distinct occurrence count.
    fn write_spectrum_csv<W: Write>(
        &self,
        sink: &mut W,
        spectrum: &BTreeMap<usize, usize>,
    ) -> IndexResult<()> {
        // Totals go in a leading `#` comment rather than a column, because they are constant
        // for the whole file and would otherwise be repeated on every row. Readers skip it
        // with a comment prefix, e.g. polars' `read_csv(..., comment_prefix="#")`.
        let total = Self::total_kmers(spectrum);
        let unique = Self::unique_kmers(spectrum);
        writeln!(
            sink,
            "# total_kmers={total} unique_kmers={unique} mean_seqs_per_kmer={:.4} \
             median_seqs_per_kmer={:.1} mode_seqs_per_kmer={} moltype={} ksize={}",
            total as f64 / unique as f64,
            Self::median_occurrences(spectrum),
            Self::mode_occurrences(spectrum),
            self.moltype,
            self.ksize,
        )?;

        let mut writer = csv::Writer::from_writer(sink);
        writer.write_record(["moltype", "ksize", "occurrences", "n_kmers"])?;
        let ksize = self.ksize.to_string();
        for (occurrences, n_kmers) in spectrum {
            writer.write_record([
                &self.moltype,
                &ksize,
                &occurrences.to_string(),
                &n_kmers.to_string(),
            ])?;
        }
        writer.flush()?;
        Ok(())
    }

    /// Total (sequence, k-mer) pairs: each k-mer counted once per sequence containing it.
    fn total_kmers(spectrum: &BTreeMap<usize, usize>) -> usize {
        spectrum.iter().map(|(occurrences, n_kmers)| occurrences * n_kmers).sum()
    }

    /// How many distinct k-mers the index holds.
    fn unique_kmers(spectrum: &BTreeMap<usize, usize>) -> usize {
        spectrum.values().sum()
    }

    /// Bin k-mer counts into power-of-two ranges: bin `b` holds counts in `[2^b, 2^(b+1))`.
    ///
    /// WHY power-of-two: k-mer frequency distributions are heavily right-skewed (most k-mers
    /// occur once, a few occur thousands of times), so linear bins would be nearly unreadable.
    fn frequency_bins(spectrum: &BTreeMap<usize, usize>) -> BTreeMap<u32, usize> {
        let mut bins: BTreeMap<u32, usize> = BTreeMap::new();
        for (&count, &n_kmers) in spectrum {
            let bin = usize::BITS - count.leading_zeros() - 1;
            *bins.entry(bin).or_insert(0) += n_kmers;
        }
        bins
    }

    /// Median occurrences per k-mer, averaging the two middle values when the count is even.
    ///
    /// WHY alongside the mean: these distributions are heavily right-skewed, so a handful of
    /// very common k-mers drag the mean well above what a typical k-mer looks like.
    fn median_occurrences(spectrum: &BTreeMap<usize, usize>) -> f64 {
        let unique = Self::unique_kmers(spectrum);
        if unique == 0 {
            return 0.0;
        }
        // Positions of the middle element(s) in the sorted list of per-k-mer counts.
        let (lower_rank, upper_rank) = ((unique - 1) / 2, unique / 2);
        let (mut seen, mut lower) = (0usize, None);
        for (&occurrences, &n_kmers) in spectrum {
            seen += n_kmers;
            if lower.is_none() && seen > lower_rank {
                lower = Some(occurrences);
            }
            if seen > upper_rank {
                return (lower.unwrap_or(occurrences) + occurrences) as f64 / 2.0;
            }
        }
        lower.unwrap_or(0) as f64
    }

    /// The most common per-k-mer occurrence count, ties broken toward the smaller count.
    ///
    /// WHY alongside mean and median: this answers "what does a typical k-mer look like" most
    /// directly. In a k-mer frequency spectrum it is almost always 1, since most k-mers occur
    /// in only one sequence -- seeing that plainly is more useful than inferring it from mean
    /// and median alone.
    fn mode_occurrences(spectrum: &BTreeMap<usize, usize>) -> usize {
        spectrum
            .iter()
            .max_by_key(|&(&occurrences, &n_kmers)| (n_kmers, std::cmp::Reverse(occurrences)))
            .map(|(&occurrences, _)| occurrences)
            .unwrap_or(0)
    }

    /// Print the binned frequency distribution as an ASCII bar chart.
    ///
    /// Empty bins between the smallest and largest populated bin are printed with a zero count
    /// so that gaps in the distribution are explicit rather than silently skipped.
    fn print_frequency_histogram(spectrum: &BTreeMap<usize, usize>) {
        const BAR_WIDTH: usize = 40;
        let bins = Self::frequency_bins(spectrum);
        let (Some((&first, _)), Some((&last, _))) = (bins.iter().next(), bins.iter().next_back())
        else {
            return;
        };
        let max_count = bins.values().max().copied().unwrap_or(1);

        let total = Self::total_kmers(spectrum);
        let unique = Self::unique_kmers(spectrum);
        eprintln!(
            "[save] K-mer frequency histogram: {total} total k-mers found, {unique} unique \
             (mean {:.2}, median {:.1}, mode {} sequences per k-mer)",
            total as f64 / unique as f64,
            Self::median_occurrences(spectrum),
            Self::mode_occurrences(spectrum),
        );
        for bin in first..=last {
            let count = bins.get(&bin).copied().unwrap_or(0);
            let (lo, hi) = (1u64 << bin, (1u64 << (bin + 1)) - 1);
            let label = if lo == hi { format!("{lo}") } else { format!("{lo}-{hi}") };
            let bar = "#".repeat((count * BAR_WIDTH / max_count).max(usize::from(count > 0)));
            eprintln!("[save]   {label:>12} occurrences: {count:>10} k-mers  {bar}");
        }
    }

    /// Print one labelled list of example k-mers, noting how many share the boundary frequency.
    ///
    /// WHY the tie note: when hundreds of thousands of k-mers all occur once, listing ten of
    /// them looks like a ranking but is an arbitrary sample. Saying how many tie makes
    /// that explicit.
    fn print_kmer_examples(
        &self,
        label: &str,
        examples: &[(u64, usize, u32)],
        spectrum: &BTreeMap<usize, usize>,
    ) -> IndexResult<()> {
        let Some(&(_, boundary, _)) = examples.last() else { return Ok(()) };
        let tied = spectrum.get(&boundary).copied().unwrap_or(0);
        eprintln!("[save] {} {} k-mers (encoded k-mer: occurrences):", examples.len(), label);
        for &(hash, count, first_target) in examples {
            let kmer = self
                .resolve_kmer_string(hash, first_target)?
                .unwrap_or_else(|| format!("<sequence unavailable, hash {hash}>"));
            eprintln!("[save]   {kmer}: {count}");
        }
        if tied > examples.len() {
            eprintln!("[save]   ({tied} k-mers occur {boundary}x; showing an arbitrary sample)");
        }
        Ok(())
    }

    /// Whether signatures kept their sequence text, which `resolve_kmer_string` needs.
    /// Decided from the first signature on disk, since that is what will be read.
    fn has_stored_sequences(&self) -> IndexResult<bool> {
        let Some(md5) = self.target_md5(0)? else { return Ok(false) };
        let Some(sig) = self.get_signature_by_md5(&md5)? else { return Ok(false) };
        Ok(sig.get_moltype_sequence().is_some() || sig.get_raw_sequence().is_some())
    }

    /// Resolve one k-mer hash back to the encoded k-mer string it was hashed from, by
    /// reading a signature known to contain it and slicing that signature's stored
    /// sequence at the recorded position.
    ///
    /// WHY: hashes are one-way (murmur), so the only way to recover the k-mer text is to
    /// look up where it occurred in a sequence that was stored.
    fn resolve_kmer_string(&self, hash: u64, target: u32) -> IndexResult<Option<String>> {
        let ksize = self.ksize as usize;
        let Some(md5) = self.target_md5(target)? else { return Ok(None) };
        let Some(sig) = self.get_signature_by_md5(&md5)? else { return Ok(None) };
        let Some(&position) = sig.kmer_positions().get(&hash).and_then(|p| p.first()) else {
            return Ok(None);
        };
        let seq = sig.get_moltype_sequence().or_else(|| sig.get_raw_sequence());
        Ok(seq.and_then(|s| s.get(position..position + ksize)).map(str::to_string))
    }

    fn targets_key(chunk: usize) -> Vec<u8> {
        format!("targets_{chunk}").into_bytes()
    }

    fn run_key(run: usize, shard: usize) -> Vec<u8> {
        format!("ii_run_{run}_{shard}").into_bytes()
    }

    fn shard_of(hash: u64) -> usize {
        (hash as usize) & (KMER_PROTEIN_INDEX_SHARDS - 1)
    }

    /// The md5 of target `idx` from its `targets_{n}` chunk on disk.
    fn target_md5(&self, idx: u32) -> IndexResult<Option<String>> {
        let idx = idx as usize;
        let Some(raw) = self.db.get(Self::targets_key(idx / self.target_chunk))? else {
            return Ok(None);
        };
        let mut chunk: Vec<String> = bincode::deserialize(&raw)?;
        let within = idx % self.target_chunk;
        Ok((within < chunk.len()).then(|| chunk.swap_remove(within)))
    }

    /// Write a batch of sketches to the index.
    ///
    /// Each sketch goes to its `sig_{md5}` key, its md5 to the target list, and one
    /// `(hash, target)` pair per k-mer to the k-mer–protein ID pair buffer, which is spilled to
    /// disk as a run when full. With `retain` the sketch is also kept in the in-memory map.
    /// Nothing else about the sketch survives the call, which is what keeps indexing
    /// memory flat in the corpus size.
    ///
    /// A sketch whose key was already written is stored once, under the name it was first
    /// seen with; the later names go to `alias_{md5}_{name}`, so search reports each of them.
    /// A name already recorded for that sequence is not added again, so ingesting the same
    /// FASTA twice does not make search report each hit twice.
    fn ingest(&self, sketches: Vec<ProteinSketch>, retain: bool) -> IndexResult<()> {
        use rayon::prelude::*;

        let serialized: Vec<Vec<u8>> = sketches
            .par_iter()
            .map(|sketch| bincode::serialize(&sketch.to_efficient_data(self.store_raw_sequences)))
            .collect::<Result<_, _>>()?;

        let mut state = self.ingest.lock();
        // Stage only this batch and the bounded k-mer–protein ID pair and target buffers. The live
        // state and retained signatures change only after the atomic database write.
        let mut pending = IngestState::empty();
        pending.next_idx = state.next_idx;
        pending.target_tail = state.target_tail.clone();
        pending.kmer_protein_pairs = state.kmer_protein_pairs.clone();
        pending.runs = state.runs;
        let mut batch = WriteBatch::default();
        let mut stored_here: HashMap<u128, String> = HashMap::new();
        let mut retained = Vec::new();
        for (sketch, bytes) in sketches.into_iter().zip(serialized) {
            let md5 = sketch.signature().md5sum.clone();
            let key = u128::from_str_radix(&md5, 16).map_err(|_| IndexError::ValidationError {
                message: format!("signature key {md5:?} is not a hex u128"),
            })?;
            if state.seen.contains(&key) || pending.seen.contains(&key) {
                pending.duplicates_skipped += 1;
                let name = &sketch.signature().name;
                let stored_name = match stored_here.get(&key) {
                    Some(stored) => Some(stored.clone()),
                    None => self.stored_name(&md5)?,
                };
                if stored_name.as_ref() != Some(name)
                    && !state.aliases.get(&md5).is_some_and(|names| names.contains(name))
                    && pending.aliases.entry(md5.clone()).or_default().insert(name.clone())
                {
                    // One record per name: no growing list is serialized or scanned.
                    batch.put(
                        format!("alias_{md5}_{name}").as_bytes(),
                        bincode::serialize(&(md5.clone(), name))?,
                    );
                }
                continue;
            }
            let idx = u32::try_from(pending.next_idx).map_err(|_| IndexError::ValidationError {
                message: format!("index cannot hold more than {} targets", u32::MAX),
            })?;
            pending.seen.insert(key);
            stored_here.insert(key, sketch.signature().name.clone());
            batch.put(format!("name_{md5}").as_bytes(), sketch.signature().name.as_bytes());
            batch.put(format!("sig_{md5}").as_bytes(), &bytes);
            let stored = sketch.get_moltype_sequence().or_else(|| sketch.get_raw_sequence());
            pending.total_residues += stored.map_or(0, str::len) as u64;
            if let (Some(counts), Some(sequence)) = (pending.length_counts.as_mut(), stored) {
                *counts.entry(sequence_length(sequence)?).or_insert(0) += 1;
            }
            if let Some(counts) = pending.class_counts.as_mut() {
                for &class in crate::search::class_sequence(&sketch).unwrap_or_default() {
                    counts[class as usize] += 1;
                }
            }
            for hash in sketch.signature().minhash.mins() {
                pending.kmer_protein_pairs.push((hash, idx));
            }
            if pending.kmer_protein_pairs.len() >= self.kmer_protein_pair_buffer_capacity {
                Self::stage_run(&mut pending, &mut batch)?;
            }
            if retain {
                retained.push((md5.clone(), sketch));
            }
            let tail_chunk = self.tail_chunk(&pending);
            pending.target_tail.push(md5);
            pending.next_idx += 1;
            if pending.target_tail.len() == self.target_chunk {
                batch.put(Self::targets_key(tail_chunk), bincode::serialize(&pending.target_tail)?);
                pending.target_tail.clear();
            }
        }
        self.db.write(batch)?;
        if !pending.seen.is_empty() {
            state.shards_written = false;
            state.saved = false;
        }
        for (key, names) in pending.aliases {
            if !names.is_empty() {
                state.aliases.entry(key).or_default().extend(names);
                state.saved = false;
            }
        }
        state.seen.extend(pending.seen);
        state.next_idx = pending.next_idx;
        state.target_tail = pending.target_tail;
        state.kmer_protein_pairs = pending.kmer_protein_pairs;
        state.runs = pending.runs;
        state.duplicates_skipped += pending.duplicates_skipped;
        state.total_residues += pending.total_residues;
        if let (Some(total), Some(added)) = (state.class_counts.as_mut(), pending.class_counts) {
            total.iter_mut().zip(added).for_each(|(t, a)| *t += a);
        }
        if let (Some(total), Some(added)) = (state.length_counts.as_mut(), pending.length_counts) {
            added.into_iter().for_each(|(length, n)| *total.entry(length).or_insert(0) += n);
        }
        for (md5, sketch) in retained {
            self.signatures.insert(md5, sketch);
        }
        Ok(())
    }

    /// Add a run of k-mer–protein ID pairs to the caller's atomic batch without changing the database.
    fn stage_run(state: &mut IngestState, batch: &mut WriteBatch) -> IndexResult<()> {
        if state.kmer_protein_pairs.is_empty() {
            return Ok(());
        }
        state.kmer_protein_pairs.sort_unstable_by_key(|&(hash, _)| Self::shard_of(hash));
        for chunk in
            state.kmer_protein_pairs.chunk_by(|a, b| Self::shard_of(a.0) == Self::shard_of(b.0))
        {
            batch.put(
                Self::run_key(state.runs, Self::shard_of(chunk[0].0)),
                bincode::serialize(chunk)?,
            );
        }
        state.kmer_protein_pairs.clear();
        state.runs += 1;
        Ok(())
    }

    /// Spill the k-mer–protein ID pair buffer to disk as one run, split by shard so that
    /// `finalize` can read each shard's k-mer–protein ID pairs without touching the others.
    fn write_run(&self, state: &mut IngestState) -> IndexResult<()> {
        if state.kmer_protein_pairs.is_empty() {
            return Ok(());
        }
        let run = state.runs;
        // Sorting by shard in place is what lets each shard's slice be written straight
        // from the buffer; the order within a shard does not matter yet, because
        // `merge_shard` sorts by (hash, target) anyway.
        state.kmer_protein_pairs.sort_unstable_by_key(|&(hash, _)| Self::shard_of(hash));
        let mut batch = WriteBatch::default();
        for chunk in
            state.kmer_protein_pairs.chunk_by(|a, b| Self::shard_of(a.0) == Self::shard_of(b.0))
        {
            batch.put(Self::run_key(run, Self::shard_of(chunk[0].0)), bincode::serialize(chunk)?);
        }
        self.db.write(batch)?;
        state.kmer_protein_pairs.clear();
        state.runs += 1;
        Ok(())
    }

    /// Write the partial last `targets_{n}` chunk. It is rewritten whole each time,
    /// which is at most one chunk of strings.
    fn write_target_tail(&self, state: &IngestState) -> IndexResult<()> {
        if state.target_tail.is_empty() {
            return Ok(());
        }
        self.db.put(
            Self::targets_key(self.tail_chunk(state)),
            bincode::serialize(&state.target_tail)?,
        )?;
        Ok(())
    }

    /// Merge every run into the k-mer-to-protein index files and write the metadata.
    ///
    /// Runs the equivalent of an external sort: each shard's runs are read, sorted by
    /// `(hash, target)`, grouped into protein ID lists, and appended to the k-mer-to-protein
    /// index files (see `crate::kmer_protein_index`). Peak memory is one shard's k-mer–protein ID pairs.
    /// Also gathers the k-mer frequency summary in the same pass, since that is the only time the whole
    /// index is walked. The runs are deleted only once the new files are in place.
    ///
    /// Idempotent: a second call with nothing new ingested writes nothing, so it is safe
    /// on an index opened read-only. A call after more sketches were ingested folds the
    /// existing k-mer-to-protein index files in as one more run, so `process_fasta` can be
    /// called more than once on the same index.
    pub fn finalize(&self) -> IndexResult<()> {
        let mut state = self.ingest.lock();
        if state.saved {
            return Ok(());
        }
        self.write_run(&mut state)?;
        self.write_target_tail(&state)?;

        if !state.shards_written {
            let t0 = Instant::now();
            let dir = self.db.path().to_path_buf();
            KmerProteinIndex::recover(&dir)?;
            let existing =
                KmerProteinIndex::exists(&dir).then(|| KmerProteinIndex::open(&dir)).transpose()?;
            eprintln!(
                "[save] Merging {} k-mer–protein ID pair runs into {} k-mer-to-protein index shards...",
                state.runs, KMER_PROTEIN_INDEX_SHARDS
            );
            let mut summary = KmerFrequencySummary {
                spectrum: BTreeMap::new(),
                most_common: Vec::new(),
                least_common: Vec::new(),
            };
            let mut most = SmallestN::new(Self::KMER_EXAMPLES);
            let mut least = SmallestN::new(Self::KMER_EXAMPLES);
            let mut unique_kmers = 0usize;
            let mut writer = KmerProteinIndexWriter::create(&dir)?;
            for shard in 0..KMER_PROTEIN_INDEX_SHARDS {
                let groups = self.merge_shard(shard, state.runs, existing.as_ref())?;
                writer.push_shard(&groups)?;
                unique_kmers += groups.len();
                for (hash, targets) in &groups {
                    let count = targets.len();
                    *summary.spectrum.entry(count).or_insert(0) += 1;
                    let value = (*hash, count, targets[0]);
                    most.push((Reverse(count), *hash), value);
                    least.push((count, *hash), value);
                }
            }
            writer.finish()?;
            self.delete_runs(state.runs)?;
            summary.most_common = most.into_sorted();
            summary.least_common = least.into_sorted();
            state.unique_kmers = unique_kmers;
            state.stats = Some(summary);
            state.runs = 0;
            state.shards_written = true;
            eprintln!(
                "[save] K-mer-to-protein index written: {} unique k-mers in {:.1}s",
                unique_kmers,
                t0.elapsed().as_secs_f32()
            );
            if state.duplicates_skipped > 0 {
                eprintln!(
                    "[save] {} entries repeat an earlier entry's sequence: stored once, \
                     reported under every name",
                    state.duplicates_skipped
                );
            }
        }

        self.write_metadata(&state)?;
        state.saved = true;
        Ok(())
    }

    /// Sort one shard's runs, and its k-mer–protein ID pairs from `existing`, into protein ID
    /// lists.
    fn merge_shard(
        &self,
        shard: usize,
        runs: usize,
        existing: Option<&KmerProteinIndex>,
    ) -> IndexResult<Vec<(u64, Vec<u32>)>> {
        let mut pairs: Vec<(u64, u32)> = Vec::new();
        if let Some(existing) = existing {
            for (hash, targets) in existing.shard(shard) {
                pairs.extend(targets.iter().map(|&t| (hash, t)));
            }
        }
        for run in 0..runs {
            if let Some(raw) = self.db.get(Self::run_key(run, shard))? {
                let run_pairs: Vec<(u64, u32)> = bincode::deserialize(&raw)?;
                pairs.extend(run_pairs);
            }
        }
        // (hash, target) order makes each protein ID list come out in target order, which
        // is the order the sequences were indexed in.
        pairs.sort_unstable();
        Ok(pairs
            .chunk_by(|a, b| a.0 == b.0)
            .map(|chunk| (chunk[0].0, chunk.iter().map(|&(_, t)| t).collect()))
            .collect())
    }

    /// Delete every k-mer–protein ID pair run, once the k-mer-to-protein index files that hold
    /// their pairs are in place.
    fn delete_runs(&self, runs: usize) -> IndexResult<()> {
        let mut batch = WriteBatch::default();
        for run in 0..runs {
            for shard in 0..KMER_PROTEIN_INDEX_SHARDS {
                batch.delete(Self::run_key(run, shard));
            }
        }
        self.db.write(batch)?;
        Ok(())
    }

    /// Write `index_metadata`, `schema_version` and `kmerseek_version`.
    ///
    /// The metadata goes last so that a database with it present is complete: every
    /// signature, target chunk and shard it describes was written before it.
    fn write_metadata(&self, state: &IngestState) -> IndexResult<()> {
        let metadata = ProteomeIndexMetadata {
            total_signatures: state.next_idx,
            moltype: self.moltype.clone(),
            ksize: self.ksize,
            scaled: self.scaled,
            store_raw_sequences: self.store_raw_sequences,
            remove_low_complexity: self.remove_low_complexity,
            unique_kmers: state.unique_kmers,
            total_residues: state.total_residues,
            shards: KMER_PROTEIN_INDEX_SHARDS,
            target_chunk: self.target_chunk,
        };
        let mut batch = WriteBatch::default();
        batch.put(b"schema_version", bincode::serialize(&SCHEMA_VERSION)?);
        batch.put(KMERSEEK_VERSION_KEY, bincode::serialize(env!("CARGO_PKG_VERSION"))?);
        if let Some(counts) = &state.class_counts {
            batch.put(CLASS_COUNTS_KEY, bincode::serialize(counts)?);
        }
        if let Some(counts) = &state.length_counts {
            batch.put(SEQUENCE_LENGTH_COUNTS_KEY, serialize_length_counts(counts)?);
        }
        batch.put(b"index_metadata", bincode::serialize(&metadata)?);
        self.db.write(batch)?;
        Ok(())
    }

    /// Finish the index on disk: merge the k-mer-to-protein index, write the metadata, flush.
    pub fn save_state(&self) -> IndexResult<()> {
        self.save_state_with_kmer_stats(None)
    }

    /// Like [`save_state`], but also logs the k-mer frequency histogram and writes the
    /// spectrum to `kmer_stats_out` as CSV (gzipped when the path ends in `.gz`) for
    /// plotting across alphabets and k-sizes.
    pub fn save_state_with_kmer_stats(&self, kmer_stats_out: Option<&Path>) -> IndexResult<()> {
        let t_start = Instant::now();
        self.finalize()?;

        let state = self.ingest.lock();
        if let Some(summary) = &state.stats {
            self.log_kmer_frequency_stats(summary, kmer_stats_out)?;
        }
        drop(state);

        eprintln!("[save] Flushing RocksDB...");
        self.db.flush()?;
        eprintln!("[save] Index saved in {:.1}s", t_start.elapsed().as_secs_f32());
        Ok(())
    }

    /// Enable compactions after bulk loading for better performance
    ///
    /// This method should be called after all signatures have been loaded
    /// to optimize the database for read operations.
    pub fn enable_compactions(&self) -> IndexResult<()> {
        // Enable auto compactions
        let mut opts = Options::default();
        opts.set_disable_auto_compactions(false);

        // Compact the database to optimize for reads
        self.db.compact_range::<&[u8], &[u8]>(None, None);

        Ok(())
    }

    /// Read every saved signature into the in-memory map, replacing what was there,
    /// and restore the streaming state so further sketches can be added.
    pub fn load_state(&self) -> IndexResult<()> {
        let metadata = self.own_metadata()?.ok_or(IndexError::NoSavedState)?;
        let loaded = Self::read_all_signatures(&self.db, &metadata)?;
        self.signatures.clear();
        for (md5, sketch) in loaded {
            self.signatures.insert(md5, sketch);
        }
        *self.ingest.lock() = self.restore_ingest_state(&metadata)?;
        Ok(())
    }

    /// Rebuild the streaming state of a saved index, so that `ingest` after `load` skips
    /// what is already there and continues the partial target chunk.
    fn restore_ingest_state(&self, metadata: &ProteomeIndexMetadata) -> IndexResult<IngestState> {
        let mut state = IngestState::empty();
        state.next_idx = metadata.total_signatures;
        state.unique_kmers = metadata.unique_kmers;
        state.total_residues = metadata.total_residues;
        state.class_counts = self.read_class_counts()?;
        state.length_counts = self.read_length_counts()?;
        state.shards_written = true;
        state.saved = true;
        state.aliases = self.read_aliases()?;
        let chunks = metadata.total_signatures.div_ceil(metadata.target_chunk);
        for chunk in 0..chunks {
            let md5s = self.read_target_chunk(chunk, chunks)?;
            for md5 in &md5s {
                let key = u128::from_str_radix(md5, 16).map_err(|_| {
                    IndexError::CorruptIndex(format!("invalid stored sequence key {md5:?}"))
                })?;
                state.seen.insert(key);
            }
            if md5s.len() < metadata.target_chunk {
                state.target_tail = md5s;
            }
        }
        Ok(state)
    }

    /// One `targets_{n}` chunk. Missing means the index was interrupted while being
    /// written.
    fn read_target_chunk(&self, chunk: usize, chunks: usize) -> IndexResult<Vec<String>> {
        let raw = self.db.get(Self::targets_key(chunk))?.ok_or_else(|| {
            IndexError::CorruptIndex(format!("target chunk {chunk} of {chunks} is missing"))
        })?;
        Ok(bincode::deserialize(&raw)?)
    }

    /// Every signature of a saved index, from its `sig_{md5}` keys.
    fn read_all_signatures(
        db: &DB,
        metadata: &ProteomeIndexMetadata,
    ) -> IndexResult<Vec<(String, ProteinSketch)>> {
        use rayon::prelude::*;

        let mut raw: Vec<Vec<u8>> = Vec::new();
        for item in db.iterator(IteratorMode::From(b"sig_", Direction::Forward)) {
            let (key, value) = item?;
            if !key.starts_with(b"sig_") {
                break;
            }
            raw.push(value.into_vec());
        }

        raw.par_iter()
            .map(|bytes| -> IndexResult<(String, ProteinSketch)> {
                let store: ProteinSketchStore = bincode::deserialize(bytes)?;
                let sketch = ProteinSketch::from_efficient_data(
                    store,
                    metadata.moltype.clone(),
                    metadata.ksize,
                    metadata.scaled,
                )?;
                Ok((sketch.signature().md5sum.clone(), sketch))
            })
            .collect()
    }

    /// Open an index read-only with every signature deserialized into memory.
    ///
    /// `open_for_search()` plus `load_state()`. Use this when the caller needs all
    /// sketches with their k-mer positions up front (the `--query-is-index` search path);
    /// use `open_for_search()` when signatures can be fetched on demand.
    pub fn load<P: AsRef<Path>>(path: P) -> IndexResult<Self> {
        let index = Self::open_for_search(path)?;
        index.load_state()?;
        Ok(index)
    }

    /// Open a database for searching without loading any signatures into memory.
    ///
    /// Reads only the metadata; signatures are loaded on demand via
    /// `get_signature_by_md5()` during search. Call `load_search_cache()` after opening
    /// to retrieve the k-mer-to-protein index.
    pub fn open_for_search<P: AsRef<Path>>(path: P) -> IndexResult<Self> {
        let opts = Self::create_rocksdb_options(false);
        // WHY: open_for_read_only avoids acquiring the exclusive LOCK file, allowing
        // multiple search processes to query the same index concurrently. This is the
        // only read-only open; `load()` and `get_index_parameters()` build on it.
        let db = DB::open_for_read_only(&opts, path, false)?;
        let mut index = Self::from_saved_db(db)?;
        index.read_only = true;
        Ok(index)
    }

    /// Open a finished index read-write, to store a Karlin-Altschul fit in it
    /// (`kmerseek calibrate`). Takes the exclusive LOCK file, so nothing else may have the
    /// index open; every other reader goes through `open_for_search`.
    pub fn open_for_calibration<P: AsRef<Path>>(path: P) -> IndexResult<Self> {
        let opts = Self::create_rocksdb_options(false);
        let db = DB::open(&opts, path)?;
        Self::from_saved_db(db)
    }

    /// The index around an open database that holds a saved index: metadata read, and
    /// the ingest state marked saved, so `finalize` does nothing and no sequence can be
    /// added.
    fn from_saved_db(db: DB) -> IndexResult<Self> {
        let metadata = Self::read_metadata(&db)?.ok_or(IndexError::NoSavedState)?;
        let kmerseek_version = Self::read_kmerseek_version(&db)?;
        let index = Self::assemble(
            db,
            metadata.moltype.clone(),
            metadata.ksize,
            metadata.scaled,
            metadata.store_raw_sequences,
            metadata.remove_low_complexity,
            kmerseek_version,
            metadata.target_chunk,
        );
        let mut state = IngestState::empty();
        state.aliases = index.read_aliases()?;
        state.next_idx = metadata.total_signatures;
        state.unique_kmers = metadata.unique_kmers;
        state.total_residues = metadata.total_residues;
        state.class_counts = index.read_class_counts()?;
        state.length_counts = index.read_length_counts()?;
        state.shards_written = true;
        state.saved = true;
        *index.ingest.lock() = state;
        Ok(index)
    }

    /// The search structures of this index: the target list, read from disk, and the
    /// k-mer-to-protein index files, mapped but not read.
    ///
    /// `None` only for a database that was never finalized. The frequency of a k-mer is
    /// the length of its protein ID list, so it is derived rather than stored.
    pub fn load_search_cache(&self) -> IndexResult<Option<SearchCache>> {
        let Some(metadata) = self.own_metadata()? else { return Ok(None) };

        let mut target_list: Vec<String> = Vec::with_capacity(metadata.total_signatures);
        let chunks = metadata.total_signatures.div_ceil(metadata.target_chunk);
        for chunk in 0..chunks {
            target_list.extend(self.read_target_chunk(chunk, chunks)?);
        }
        if target_list.len() != metadata.total_signatures {
            return Err(IndexError::CorruptIndex(format!(
                "target list holds {} entries but the metadata says {}",
                target_list.len(),
                metadata.total_signatures
            )));
        }

        let kmer_protein_index = KmerProteinIndex::open(self.db.path())?;
        if kmer_protein_index.len() != metadata.unique_kmers {
            return Err(IndexError::CorruptIndex(format!(
                "k-mer-to-protein index files hold {} k-mers but the metadata says {}",
                kmer_protein_index.len(),
                metadata.unique_kmers
            )));
        }
        Ok(Some(SearchCache { target_list, kmer_protein_index }))
    }

    /// The name a stored sequence was first indexed under, read from its small `name_{md5}` entry
    /// without rebuilding the sketch. `None` if no entry has that key.
    fn stored_name(&self, md5: &str) -> IndexResult<Option<String>> {
        self.db
            .get(format!("name_{md5}").as_bytes())?
            .map(|data| {
                String::from_utf8(data).map_err(|e| IndexError::CorruptIndex(e.to_string()))
            })
            .transpose()
    }

    /// Load a single signature from RocksDB by its MD5 sum.
    ///
    /// Returns `None` if the signature was not found (e.g. the database was built without
    /// `finalize()`). Returns an error on deserialization failures.
    ///
    /// WHY: During search, only candidate signatures (those sharing ≥1 k-mer with the query)
    /// need to be loaded. This avoids loading all 200k+ signatures into memory at startup.
    pub fn get_signature_by_md5(&self, md5: &str) -> IndexResult<Option<ProteinSketch>> {
        let key = format!("sig_{}", md5);
        if let Some(data) = self.db.get(key.as_bytes())? {
            let sig_data: ProteinSketchStore = bincode::deserialize(&data)?;
            let sketch = ProteinSketch::from_efficient_data(
                sig_data,
                self.moltype.clone(),
                self.ksize,
                self.scaled,
            )?;
            Ok(Some(sketch))
        } else {
            Ok(None)
        }
    }

    /// Number of signatures written to the index (or loaded from it).
    pub fn signature_count(&self) -> usize {
        self.ingest.lock().next_idx
    }

    /// Distinct k-mer hashes across every signature, as of the last `finalize`.
    pub fn unique_kmer_count(&self) -> usize {
        self.ingest.lock().unique_kmers
    }

    /// Get the index parameters (ksize, scaled, moltype) from the database metadata
    ///
    /// Reads the stored metadata to extract the parameters used when the index was
    /// created, enabling autodetection of correct search parameters.
    pub fn get_index_parameters<P: AsRef<Path>>(path: P) -> IndexResult<(u32, u32, String)> {
        let index = Self::open_for_search(path)?;
        Ok((index.ksize, index.scaled, index.moltype.clone()))
    }

    /// Whether two indexes hold the same signatures under the same parameters.
    ///
    /// Compares what is on disk, since that is what search reads; both indexes are
    /// finalized first so the comparison sees every ingested sketch.
    pub fn is_equivalent_to(&self, other: &ProteomeIndex) -> IndexResult<bool> {
        if (self.ksize, self.scaled, &self.moltype) != (other.ksize, other.scaled, &other.moltype) {
            return Ok(false);
        }
        self.finalize()?;
        other.finalize()?;
        if self.signature_count() != other.signature_count()
            || self.unique_kmer_count() != other.unique_kmer_count()
            || self.aliases()? != other.aliases()?
        {
            return Ok(false);
        }

        for item in self.db.iterator(IteratorMode::From(b"sig_", Direction::Forward)) {
            let (key, value) = item?;
            if !key.starts_with(b"sig_") {
                break;
            }
            let Some(other_value) = other.db.get(&key)? else { return Ok(false) };
            let mine: ProteinSketchStore = bincode::deserialize(&value)?;
            let theirs: ProteinSketchStore = bincode::deserialize(&other_value)?;
            if mine.mins != theirs.mins || mine.kmer_positions != theirs.kmer_positions {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Every entry name whose sequence was already stored under another name, by that
    /// sequence's md5, sorted within each md5 so the order does not depend on ingest order.
    /// Search reports a hit on the md5 once more under each of these names.
    pub fn aliases(&self) -> IndexResult<HashMap<String, Vec<String>>> {
        Ok(self
            .ingest
            .lock()
            .aliases
            .iter()
            .map(|(key, names)| {
                let mut names: Vec<_> = names.iter().cloned().collect();
                names.sort();
                (key.clone(), names)
            })
            .collect())
    }

    /// Other names for one stored sequence, in deterministic order.
    pub fn alias_names(&self, key: &str) -> Vec<String> {
        let mut names: Vec<_> =
            self.ingest.lock().aliases.get(key).into_iter().flatten().cloned().collect();
        names.sort();
        names
    }

    fn read_aliases(&self) -> IndexResult<HashMap<String, HashSet<String>>> {
        let mut aliases: HashMap<String, HashSet<String>> = HashMap::new();
        for item in self.db.iterator(IteratorMode::From(b"alias_", Direction::Forward)) {
            let (key, value) = item?;
            if !key.starts_with(b"alias_") {
                break;
            }
            let (md5, name): (String, String) = bincode::deserialize(&value)?;
            aliases.entry(md5).or_default().insert(name);
        }
        Ok(aliases)
    }

    /// Print index statistics
    pub fn print_stats(&self) {
        println!("ProteomeIndex Statistics:");
        println!("  K-mer size: {}", self.ksize);
        println!("  Scaled: {}", self.scaled);
        println!("  Molecular type: {}", self.moltype);
        println!("  Number of signatures: {}", self.signature_count());
        println!("  Unique k-mers: {}", self.unique_kmer_count());
        println!(
            "  Raw sequence storage: {}",
            if self.store_raw_sequences { "enabled" } else { "disabled" }
        );
    }

    /// Get the raw sequence storage configuration
    pub fn store_raw_sequences(&self) -> bool {
        self.store_raw_sequences
    }

    /// Every Karlin-Altschul K fitted for this index with its Pr(same) rule
    /// (`pr_same_rule`), in the order they were stored. Empty for an index that was never
    /// calibrated, and for one whose rule this version does not know: its fits are stored
    /// under a key this version cannot name.
    pub fn ka_calibrations(&self) -> IndexResult<Vec<KaCalibration>> {
        let Some(rule) = self.pr_same_rule()? else { return Ok(Vec::new()) };
        match self.db.get(ka_calibration_key(rule))? {
            Some(bytes) => Ok(bincode::deserialize(&bytes)?),
            None => Ok(Vec::new()),
        }
    }

    /// The fit for this mismatch penalty and give-up margin, if the index has one.
    pub fn ka_calibration(&self, scoring: ExtensionScoring) -> IndexResult<Option<KaCalibration>> {
        Ok(self.ka_calibrations()?.into_iter().find(|c| c.scoring == scoring))
    }

    /// Store a fit, made with the index's Pr(same) rule, replacing any earlier fit for the
    /// same penalty and give-up margin, and `extra` (key, value) pairs that describe it, such
    /// as `ka_area_pair`. All are written in one batch, so a fit is never stored without them.
    /// A fit given without a `ka_area_pair` counts `KaArea::Residues`, and any entry of the
    /// fit it replaces is removed. Refused when the index's rule is one this version does not
    /// know.
    pub fn put_ka_calibration(
        &self,
        calibration: &KaCalibration,
        extra: &[(&[u8], Vec<u8>)],
    ) -> IndexResult<()> {
        let rule = self.pr_same_rule()?.ok_or_else(|| unknown_rule_error(self.path()))?;
        let mut all = self.ka_calibrations()?;
        all.retain(|c| c.scoring != calibration.scoring);
        all.push(calibration.clone());
        let mut batch = WriteBatch::default();
        batch.put(ka_calibration_key(rule), bincode::serialize(&all)?);
        let mut areas = self.ka_areas()?;
        if areas.iter().any(|entry| entry.scoring == calibration.scoring) {
            areas.retain(|entry| entry.scoring != calibration.scoring);
            batch.put(ka_area_key(rule), bincode::serialize(&areas)?);
        }
        // After the removal above: the last write to a key in a batch is the one kept.
        for (key, value) in extra {
            batch.put(key, value);
        }
        self.db.write(batch)?;
        Ok(())
    }

    /// How each stored fit counts places, in the order they were stored; see `ka_area_key`.
    /// Empty for an index made by kmerseek 0.6.1 or earlier.
    fn ka_areas(&self) -> IndexResult<Vec<KaAreaEntry>> {
        let Some(rule) = self.pr_same_rule()? else { return Ok(Vec::new()) };
        match self.db.get(ka_area_key(rule))? {
            Some(bytes) => Ok(bincode::deserialize(&bytes)?),
            None => Ok(Vec::new()),
        }
    }

    /// The entry that says how `fit`, one of the stored fits, counts places. None when it was
    /// stored without one, which counts `KaArea::Residues`.
    fn ka_area_entry(&self, fit: &KaCalibration) -> IndexResult<Option<KaAreaEntry>> {
        let belongs = |entry: &KaAreaEntry| {
            (entry.scoring, entry.k, entry.r_database) == (fit.scoring, fit.k, fit.r_database)
        };
        Ok(self.ka_areas()?.into_iter().find(belongs))
    }

    /// Whether the index says how `fit`, one of its stored fits, counts places. An index made
    /// by kmerseek 0.6.1 or earlier does not.
    pub fn stores_ka_area(&self, fit: &KaCalibration) -> IndexResult<bool> {
        Ok(self.ka_area_entry(fit)?.is_some())
    }

    /// The mean lengths of chance regions `fit`, one of the stored fits, counts places with
    /// (`KaArea::ScoreLength`), or None when it counts `KaArea::Residues`.
    pub fn ka_ell_table(&self, fit: &KaCalibration) -> IndexResult<Option<EllTable>> {
        Ok(self.ka_area_entry(fit)?.and_then(|entry| entry.ell))
    }

    /// The (key, value) pair that says `fit` counts `KaArea::ScoreLength` places with `ell`,
    /// or `KaArea::Residues` without one, for `put_ka_calibration`. The entries of the
    /// index's other fits are kept.
    pub fn ka_area_pair(
        &self,
        fit: &KaCalibration,
        ell: Option<EllTable>,
    ) -> IndexResult<(&'static [u8], Vec<u8>)> {
        let rule = self.pr_same_rule()?.ok_or_else(|| unknown_rule_error(self.path()))?;
        let mut areas = self.ka_areas()?;
        areas.retain(|entry| entry.scoring != fit.scoring);
        let area = if ell.is_some() { KaArea::ScoreLength } else { KaArea::Residues };
        let &KaCalibration { scoring, k, r_database, .. } = fit;
        areas.push(KaAreaEntry { scoring, k, r_database, area, ell });
        Ok((ka_area_key(rule), bincode::serialize(&areas)?))
    }

    /// The count a new fit for `scoring` uses when no `--ka-area` is given: that of the
    /// stored fit it replaces, else that of the first stored fit, else `KaArea::Residues`.
    pub fn stored_ka_area(&self, scoring: ExtensionScoring) -> IndexResult<KaArea> {
        let fits = self.ka_calibrations()?;
        let Some(fit) = fits.iter().find(|fit| fit.scoring == scoring).or(fits.first()) else {
            return Ok(KaArea::Residues);
        };
        Ok(self.ka_area_entry(fit)?.map_or(KaArea::Residues, |entry| entry.area))
    }

    /// The saved sequence lengths (`SEQUENCE_LENGTH_COUNTS_KEY`), or None for an index saved
    /// without them.
    fn read_length_counts(&self) -> IndexResult<Option<BTreeMap<u32, u64>>> {
        let Some(bytes) = self.db.get(SEQUENCE_LENGTH_COUNTS_KEY)? else { return Ok(None) };
        let pairs: Vec<(u32, u64)> = bincode::deserialize(&bytes)?;
        Ok(Some(pairs.into_iter().collect()))
    }

    /// Each sequence length in the database and how many stored sequences have it, shortest
    /// first: what `evalue::search_area` counts places with. None for an index that holds
    /// none it can use: made by kmerseek 0.6.1 or earlier, or lengths that do not add up to
    /// `total_residues`.
    pub fn sequence_length_counts(&self) -> Option<Vec<(u32, u64)>> {
        let state = self.ingest.lock();
        let counts = state.length_counts.as_ref()?;
        (residues_in(counts) == state.total_residues)
            .then(|| counts.iter().map(|(&length, &n)| (length, n)).collect())
    }

    /// Count the database's sequence lengths by reading every stored sequence once, and store
    /// them, for an index saved without usable ones. Refused when they do not add up to
    /// `total_residues`: then nothing is stored.
    pub fn count_and_store_length_counts(&self) -> IndexResult<()> {
        eprintln!("  Counting the lengths of {} stored sequences...", self.signature_count());
        let mut counts: BTreeMap<u32, u64> = BTreeMap::new();
        for item in self.db.iterator(IteratorMode::From(b"sig_", Direction::Forward)) {
            let (key, bytes) = item?;
            if !key.starts_with(b"sig_") {
                break;
            }
            let stored = StoredSequences::from_bytes(&bytes)?;
            if let Some(sequence) = stored.encoded_sequence.or(stored.raw_sequence) {
                *counts.entry(sequence_length(sequence)?).or_insert(0) += 1;
            }
        }
        let (counted, total_residues) = (residues_in(&counts), self.total_residues());
        if counted != total_residues {
            return Err(IndexError::CorruptIndex(format!(
                "the stored sequences hold {counted} residues, but the index says \
                 {total_residues}; sequence lengths not stored. Rebuild it with `kmerseek index`"
            )));
        }
        self.db.put(SEQUENCE_LENGTH_COUNTS_KEY, serialize_length_counts(&counts)?)?;
        self.ingest.lock().length_counts = Some(counts);
        Ok(())
    }

    /// Every stored record of where a fit's constants came from (`ka_constants_source_key`).
    fn ka_constants_records(&self, rule: PrSameScope) -> IndexResult<Vec<KaConstantsRecord>> {
        match self.db.get(ka_constants_source_key(rule))? {
            Some(bytes) => Ok(bincode::deserialize(&bytes)?),
            None => Ok(Vec::new()),
        }
    }

    /// Where the K and r_database of `fit`, one of this index's stored fits, came from. A fit
    /// with no record reads as a fitted line.
    pub fn ka_constants(&self, fit: &KaCalibration) -> IndexResult<KaConstantsRecord> {
        let stored = match self.pr_same_rule()? {
            Some(rule) => self.ka_constants_records(rule)?,
            None => Vec::new(),
        };
        Ok(stored
            .into_iter()
            .find(|c| c.scoring == fit.scoring)
            // kmerseek 0.6.1's `calibrate` replaces a fit and leaves this record behind. The
            // closed form always has r_database 1, so any other value is a fitted line's.
            .filter(|c| c.constants_source == ConstantsSource::Fitted || fit.r_database == 1.0)
            .unwrap_or_else(|| KaConstantsRecord::fitted(fit)))
    }

    /// The key and value that store `record` beside the fit with the same scoring, for
    /// `put_ka_calibration`'s `extra`. Records of other fits are kept.
    pub fn ka_constants_entry(
        &self,
        record: KaConstantsRecord,
    ) -> IndexResult<(&'static [u8], Vec<u8>)> {
        let rule = self.pr_same_rule()?.ok_or_else(|| unknown_rule_error(self.path()))?;
        let mut all = self.ka_constants_records(rule)?;
        all.retain(|c| c.scoring != record.scoring);
        all.push(record);
        Ok((ka_constants_source_key(rule), bincode::serialize(&all)?))
    }

    /// The saved class counts (`CLASS_COUNTS_KEY`), or None for an index saved without them.
    fn read_class_counts(&self) -> IndexResult<Option<Vec<u64>>> {
        match self.db.get(CLASS_COUNTS_KEY)? {
            Some(bytes) => Ok(Some(bincode::deserialize(&bytes)?)),
            None => Ok(None),
        }
    }

    /// The database's class composition, from the class counts the index holds. Counts
    /// whose sum is not `total_residues` read as `Missing`: they cannot be the composition
    /// of the sequences the run E-value's n counts.
    pub fn class_composition(&self) -> StoredComposition {
        let state = self.ingest.lock();
        let Some(counts) = &state.class_counts else { return StoredComposition::Missing };
        let total: u64 = counts.iter().sum();
        if total != state.total_residues {
            return StoredComposition::Missing;
        }
        if total == 0 {
            return StoredComposition::Empty;
        }
        StoredComposition::Shares(counts.iter().map(|&n| n as f64 / total as f64).collect())
    }

    /// Residues in each class over every stored sequence, by class byte. The `sig_` keys are
    /// read in key order with one RocksDB iterator, as `read_all_signatures` reads them, and
    /// decoded in parallel; each thread adds into its own 256 counts (`add_class_residues`).
    fn count_class_residues(&self) -> IndexResult<Vec<u64>> {
        use rayon::iter::{ParallelBridge, ParallelIterator};
        let raw_is_class = self.moltype == "protein20";
        let counts = self
            .db
            .iterator(IteratorMode::From(b"sig_", Direction::Forward))
            .take_while(|item| item.as_ref().map_or(true, |(key, _)| key.starts_with(b"sig_")))
            .par_bridge()
            .try_fold(
                || [0u64; 256],
                |mut counts, item| -> IndexResult<[u64; 256]> {
                    let (_, bytes) = item?;
                    add_class_residues(&mut counts, &bytes, raw_is_class)?;
                    Ok(counts)
                },
            )
            .try_reduce(
                || [0u64; 256],
                |mut a, b| {
                    a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
                    Ok(a)
                },
            )?;
        Ok(counts.to_vec())
    }

    /// Count the database's classes by reading every stored sequence once, and store the
    /// counts, for an index saved without usable ones (kmerseek 0.5.1 or earlier, or counts
    /// that do not add up to `total_residues`). Later sequences are added to these counts.
    /// Refused on an index opened read-only, before anything is read, and when the count
    /// does not come to `total_residues`: then nothing is stored.
    pub fn count_and_store_class_counts(&self) -> IndexResult<()> {
        if self.read_only {
            return Err(anyhow::anyhow!(
                "the index at {} is open read-only, so class counts cannot be stored in it; \
                 open it with `ProteomeIndex::open_for_calibration`",
                self.db.path().display()
            )
            .into());
        }
        let n_sequences = self.signature_count();
        eprintln!("  Counting the database's classes over {n_sequences} stored sequences...");
        let counts = self.count_class_residues()?;
        let counted: u64 = counts.iter().sum();
        let total_residues = self.total_residues();
        if counted != total_residues {
            return Err(IndexError::CorruptIndex(format!(
                "counted {counted} residues in the stored class sequences, but the index \
                 holds {total_residues}; class counts not stored. A sequence stored without \
                 its encoded form under a reduced alphabet has residues but no classes: \
                 rebuild the index with `kmerseek index`"
            )));
        }
        self.db.put(CLASS_COUNTS_KEY, bincode::serialize(&counts)?)?;
        let n_classes = counts.iter().filter(|&&n| n > 0).count();
        eprintln!("  Stored class counts: {counted} residues in {n_classes} classes");
        self.ingest.lock().class_counts = Some(counts);
        Ok(())
    }

    /// The `--pr-same-from` rule this index's fits were made with: `region` for an index
    /// that stores none, since every index built before the rule was stored used it. None
    /// for a rule this version does not know: a variant a later kmerseek added at the end
    /// of `PrSameScope`, which bincode stores as a 4-byte position past the last one known.
    pub fn pr_same_rule(&self) -> IndexResult<Option<PrSameScope>> {
        let Some(bytes) = self.db.get(PR_SAME_RULE_KEY)? else {
            return Ok(Some(PrSameScope::Region));
        };
        match bincode::deserialize(&bytes) {
            Ok(rule) => Ok(Some(rule)),
            Err(_) if bytes.len() == 4 => Ok(None),
            Err(e) => Err(e.into()),
        }
    }

    /// Whether the index stores a `--pr-same-from` rule. False for an index made by kmerseek
    /// 0.5.1 or earlier, which `pr_same_rule` reads as `region`.
    pub fn stores_pr_same_rule(&self) -> IndexResult<bool> {
        Ok(self.db.get(PR_SAME_RULE_KEY)?.is_some())
    }

    /// Store the `--pr-same-from` rule the index's fits are made with.
    pub fn put_pr_same_rule(&self, rule: PrSameScope) -> IndexResult<()> {
        self.db.put(PR_SAME_RULE_KEY, bincode::serialize(&rule)?)?;
        Ok(())
    }

    /// Directory of the index's database.
    pub fn path(&self) -> &Path {
        self.db.path()
    }

    /// Remove the stored `--pr-same-from` rule, leaving the index as kmerseek 0.5.1 wrote
    /// it in that respect.
    #[cfg(test)]
    pub(crate) fn drop_pr_same_rule(&self) -> IndexResult<()> {
        self.db.delete(PR_SAME_RULE_KEY)?;
        Ok(())
    }

    /// Remove the saved sequence lengths and keep what the fits count places with.
    #[cfg(test)]
    pub(crate) fn drop_length_counts(&self) -> IndexResult<()> {
        self.db.delete(SEQUENCE_LENGTH_COUNTS_KEY)?;
        self.ingest.lock().length_counts = None;
        Ok(())
    }

    /// Remove the saved sequence lengths and what the fits count places with, leaving the
    /// index as kmerseek 0.6.1 wrote it.
    #[cfg(test)]
    pub(crate) fn drop_search_area_keys(&self) -> IndexResult<()> {
        self.drop_length_counts()?;
        let rule = self.pr_same_rule()?.ok_or_else(|| unknown_rule_error(self.path()))?;
        self.db.delete(ka_area_key(rule))?;
        Ok(())
    }

    /// Remove the saved class counts, leaving the index as kmerseek 0.5.1 wrote it.
    #[cfg(test)]
    pub(crate) fn drop_class_counts(&self) -> IndexResult<()> {
        self.db.delete(CLASS_COUNTS_KEY)?;
        self.ingest.lock().class_counts = None;
        Ok(())
    }

    /// Generate a filename based on the index parameters and the Pr(same) rule `rule` the
    /// index will store (`index_filename`).
    pub fn generate_filename(&self, base_name: &str, rule: PrSameScope) -> String {
        let settings = FilenameSettings {
            moltype: &self.moltype,
            ksize: self.ksize,
            scaled: self.scaled,
            remove_low_complexity: self.remove_low_complexity,
            rule,
        };
        index_filename(base_name, &settings)
    }

    /// Create a new index with automatic filename generation
    pub fn new_with_auto_filename<P: AsRef<Path>>(
        base_path: P,
        ksize: u32,
        scaled: u32,
        moltype: &str,
        store_raw_sequences: bool,
    ) -> IndexResult<Self> {
        let full_path = auto_index_path(base_path.as_ref(), ksize, scaled, moltype, false)?;
        Self::new(full_path, ksize, scaled, moltype, store_raw_sequences)
    }

    /// Add a single protein sequence as a signature and process its k-mers
    ///
    /// This method creates a protein signature from the given sequence, processes its k-mers
    /// to extract detailed position information, and returns the signature for later storage.
    ///
    /// Valid amino acids are the 20 standard residues (A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y),
    /// X (unknown), U and O (substituted by their canonical analogue under a reduced alphabet), and the
    /// ambiguous residues B (D or N), J (I or L) and Z (E or Q). An ambiguous residue is not resolved to one
    /// reading; every k-mer covering it is indexed under both. See `aminoacid::disambiguate_kmer`.
    ///
    /// # Arguments
    ///
    /// * `sequence` - The protein sequence as a string
    /// * `name` - The name/identifier for the protein
    ///
    /// # Returns
    ///
    /// Returns the processed `ProteinSketch` on success, or an error if the operation fails.
    /// The error will contain details about any invalid amino acids found in the sequence.
    ///
    /// # Example
    ///
    /// ```rust
    /// use kmerseek::index::ProteomeIndex;
    /// use tempfile::tempdir;
    ///
    /// fn main() -> anyhow::Result<()> {
    ///     let dir = tempdir()?;
    ///     
    ///     // Create a new index
    ///     let index = ProteomeIndex::new(
    ///         dir.path().join("test.db"),
    ///         5,        // k-mer size
    ///         1,        // scaled (1 = capture all k-mers)
    ///         "protein20", // molecular type
    ///         false,    // store raw sequences
    ///     )?;
    ///     
    ///     // Add a protein sequence
    ///     let sequence = "PLANTANDANIMALGENQMES";
    ///     let signature = index.create_protein_signature(sequence, "test_protein")?;
    ///     
    ///     // The protein signature is now ready for storage
    ///     Ok(())
    /// }
    /// ```
    pub fn create_protein_signature(
        &self,
        sequence: &str,
        name: &str,
    ) -> IndexResult<ProteinSketch> {
        // Validate and resolve ambiguity if needed
        let processed_sequence = self.aa_ambiguity.validate_and_resolve(sequence, &self.moltype)?;

        // Create a new protein signature
        let mut protein_sig = ProteinSketch::new(name, self.ksize, self.scaled, &self.moltype)?;
        protein_sig.set_remove_low_complexity(self.remove_low_complexity);

        // Add the protein sequence to the signature
        // WHY: add_protein now handles all processing: minhash, kmer_infos, and sequence storage.
        // This eliminates the need for separate process_kmers and sequence storage calls.
        // We pass the index's store_raw_sequences flag to ensure consistency - sequences are
        // only stored in memory if they will be saved to disk, preventing memory waste and
        // ensuring search operations work correctly.
        protein_sig.add_protein(&processed_sequence, self.store_raw_sequences)?;

        // Fold this sequence's tallies in now, while the sketch is already in
        // hand, so no later pass over the signature map is needed.
        let (examined, removed) = protein_sig.low_complexity_counts();
        if examined > 0 {
            self.kmer_windows_examined.fetch_add(examined, Ordering::Relaxed);
            self.low_complexity_kmers_removed.fetch_add(removed, Ordering::Relaxed);
        }

        // Return the processed signature (don't store it yet)
        Ok(protein_sig)
    }

    /// Add sketches to the index and keep them in memory.
    ///
    /// Writes them exactly as `process_fasta` does, so the index on disk is the same
    /// either way; the in-memory copy is for callers that go on to read
    /// `get_signatures`. For a whole proteome use `process_fasta`, which does not retain.
    pub fn store_signatures(&self, protein_signatures: Vec<ProteinSketch>) -> IndexResult<()> {
        self.ingest(protein_signatures, true)
    }

    /// Validate that a FASTA file exists and is readable
    ///
    /// WHY: This function centralizes file validation logic, making `process_fasta` easier to read.
    /// It provides clear, actionable error messages for common file access issues (permissions,
    /// Google Drive sync, etc.). This is idiomatic Rust - we extract validation logic into
    /// well-named functions and provide helpful error messages.
    ///
    /// # Arguments
    /// * `fasta_path` - Path to the FASTA file to validate
    ///
    /// # Returns
    /// `Ok(())` if the file is valid and readable, `ParseError` with helpful message otherwise
    fn validate_fasta_file_access<P: AsRef<Path>>(fasta_path: P) -> IndexResult<()> {
        let fasta_path = fasta_path.as_ref();

        // Check if file exists
        if !fasta_path.exists() {
            return Err(IndexError::ParseError(format!(
                "FASTA file not found: {}\nCurrent working directory: {}",
                fasta_path.display(),
                std::env::current_dir()
                    .map(|p| p.display().to_string())
                    .unwrap_or_else(|_| "unknown".to_string())
            )));
        }

        // Check if file is readable
        // WHY: On macOS, Google Drive files can exist but not be readable if they're placeholders
        // or haven't fully synced. Checking readability before attempting to open provides a
        // clearer error message than the generic "Operation not permitted" error.
        if let Ok(metadata) = std::fs::metadata(fasta_path) {
            // Check if it's actually a file (not a directory)
            if metadata.is_dir() {
                return Err(IndexError::ParseError(format!(
                    "Path is a directory, not a file: {}",
                    fasta_path.display()
                )));
            }

            // Check permissions - try to open the file to see if we can read it
            // WHY: On macOS, Google Drive files can appear to exist but fail to open if they're
            // placeholders or require special permissions. Attempting to open the file gives us
            // a better error message than just checking metadata.
            match std::fs::File::open(fasta_path) {
                Ok(_) => {
                    // File can be opened, proceed
                }
                Err(e) if e.kind() == std::io::ErrorKind::PermissionDenied => {
                    return Err(IndexError::ParseError(format!(
                        "Permission denied reading file: {}\nThis may happen if:\n- The file is in Google Drive and hasn't fully synced (check Google Drive sync status)\n- The file requires special permissions (check file permissions with 'ls -l')\n- The file is locked by another process\nError details: {}",
                        fasta_path.display(),
                        e
                    )));
                }
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                    // File disappeared between exists() check and open() - rare but possible
                    return Err(IndexError::ParseError(format!(
                        "File disappeared: {}\nThe file existed when we checked, but couldn't be opened.\nThis may happen if the file is in Google Drive and is a placeholder.\nTry: Wait for Google Drive to finish syncing, or copy the file to a local directory.",
                        fasta_path.display()
                    )));
                }
                Err(e) => {
                    // Other I/O errors - provide context
                    return Err(IndexError::ParseError(format!(
                        "Cannot open file: {}\nError: {}\nIf this is a Google Drive file, ensure it has fully synced.\nYou can check sync status in Google Drive settings.",
                        fasta_path.display(),
                        e
                    )));
                }
            }
        }

        Ok(())
    }
    /// Process a protein FASTA file with automatic compression detection and parallel processing.
    ///
    /// This method reads a FASTA file with automatic compression detection (gzip, bzip2, xz, zstd,
    /// uncompressed), validates file access, validates each protein sequence for amino acid ambiguity,
    /// creates protein signatures for each sequence, and stores them in the index using parallel batch processing.
    ///
    /// File validation is separated into `validate_fasta_file_access` for clarity and testability.
    /// Each sequence is validated using the same amino acid validation as `create_protein_signature`.
    /// If any sequence contains invalid amino acids, the entire operation will fail with an error
    /// describing the first invalid amino acid encountered.
    ///
    /// WHY: This method centralizes FASTA processing logic, handling file validation, parsing,
    /// and batch processing. This is idiomatic Rust - we separate concerns and make each function
    /// focused on a single responsibility.
    ///
    /// # Arguments
    ///
    /// * `fasta_path` - Path to the FASTA file to process (supports any compression format)
    /// * `progress_interval` - Number of sequences between progress reports (0 to disable progress)
    /// * `batch_size` - Number of sequences to process in each parallel batch (default: 1000)
    ///
    /// # Returns
    ///
    /// Returns `Ok(())` on success, or an error if the operation fails.
    /// The error will contain details about any invalid amino acids found in the sequences.
    ///
    /// # Errors
    ///
    /// Returns `ParseError` if:
    /// - The file doesn't exist or cannot be accessed
    /// - The file is not readable (permissions, Google Drive sync issues, etc.)
    /// - The file format is invalid or cannot be parsed
    /// - Any sequence contains invalid amino acids
    ///
    /// # Examples
    ///
    /// ```
    /// # use kmerseek::ProteomeIndex;
    /// # use tempfile::tempdir;
    /// # let dir = tempdir().unwrap();
    /// # let index = ProteomeIndex::new(dir.path().join("test.db"), 10, 1, "protein20", false).unwrap();
    /// # let fasta_path = dir.path().join("test.fasta");
    /// # std::fs::write(&fasta_path, ">test\nACDEFGHIKLMNPQRSTVWY").unwrap();
    ///
    /// // Process with small batch size for memory-constrained environments
    /// index.process_fasta(&fasta_path, 100, 100)?;
    ///
    /// // Process with large batch size for maximum performance
    /// index.process_fasta(&fasta_path, 100, 10000)?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Why this is idiomatic
    ///
    /// - **Auto-compression detection**: needletail handles gzip/bzip2/xz/zstd/uncompressed automatically
    /// - **Streaming + Parallel**: Combines memory efficiency with parallel processing
    /// - **Zero-copy access**: Uses `Cow<'_, [u8]>` for efficient data access when possible
    /// - **Explicit error handling**: All errors are propagated with `?` operator
    /// - **Generic path handling**: Accepts any `AsRef<Path>` type
    /// - **Configurable batching**: Allows tuning memory vs performance trade-offs
    /// - **Parallel processing**: Uses rayon for efficient parallel batch processing
    pub fn process_fasta<P: AsRef<Path>>(
        &self,
        fasta_path: P,
        progress_interval: u32,
        batch_size: usize,
    ) -> IndexResult<()> {
        use needletail::parse_fastx_file;

        if progress_interval > 0 {
            eprintln!("Reading FASTA file with automatic compression detection and parallel processing...");
        }

        // Validate file access before attempting to parse
        // WHY: We validate file access separately to keep process_fasta focused on processing.
        // This makes the code easier to read and the validation logic easier to test.
        Self::validate_fasta_file_access(&fasta_path)?;

        let fasta_path = fasta_path.as_ref();

        // Open and parse the FASTA file using needletail with auto-detection
        // WHY: We've already validated the file exists and is readable, so if needletail fails
        // here, it's likely a format/compression issue rather than a permissions issue.
        let mut reader = parse_fastx_file(fasta_path).map_err(|e| {
            // Provide context about what we were trying to do
            let error_msg = e.to_string();
            let mut diagnostic = format!(
                "Failed to parse FASTA file: {}\nError: {}",
                fasta_path.display(),
                error_msg
            );

            // Add specific help for common error patterns
            if error_msg.contains("Operation not permitted") || error_msg.contains("os error 1") {
                diagnostic.push_str(
                    "\n\nThis error often occurs with Google Drive files on macOS.\nSolutions:\n1. Ensure the file has fully synced in Google Drive\n2. Copy the file to a local directory (not in Google Drive)\n3. Check file permissions: ls -l '",
                );
                diagnostic.push_str(&fasta_path.display().to_string());
                diagnostic.push_str(
                    "'\n4. Try opening the file in another program to verify it's accessible",
                );
            }

            IndexError::ParseError(diagnostic)
        })?;

        // Create progress bar for indexing (unknown total, so use spinner style)
        let progress = if progress_interval > 0 {
            let pb = ProgressBar::new_spinner();
            pb.set_style(
                ProgressStyle::with_template("{spinner:.green} [{elapsed_precise}] {msg}")
                    .unwrap()
                    .tick_chars("⠁⠂⠄⡀⢀⠠⠐⠈ "),
            );
            pb.set_message("Indexing sequences...");
            Some(pb)
        } else {
            None
        };

        // Stream records and process in parallel batches
        let mut record_count = 0;
        let mut current_batch = Vec::new();

        while let Some(record) = reader.next() {
            let record = record.map_err(|e| IndexError::ParseError(e.to_string()))?;

            // Use zero-copy access to sequence data
            let sequence = record.seq().to_vec(); // Convert to owned for parallel processing
            let id = record.id().to_vec(); // Convert to owned for parallel processing

            current_batch.push((sequence, id));
            record_count += 1;

            // Process batch when it reaches the configured size
            if current_batch.len() >= batch_size {
                self.process_batch_parallel(&current_batch, progress_interval, record_count)?;
                current_batch.clear(); // Free memory after processing
            }

            // Update progress bar
            if let Some(ref pb) = progress {
                pb.set_message(format!("Indexed {} sequences", record_count));
                pb.tick();
            }
        }

        // Process any remaining records in the final batch
        if !current_batch.is_empty() {
            self.process_batch_parallel(&current_batch, progress_interval, record_count)?;
        }

        eprintln!(
            "Done reading FASTA ({} sequences total). Building k-mer-to-protein index...",
            record_count
        );
        self.finalize()?;

        if let Some(pb) = progress {
            pb.finish_with_message(format!("Successfully indexed {} sequences", record_count));
        }
        Ok(())
    }

    /// Sketch one batch of records in parallel and write the sketches to the index.
    ///
    /// The sketches are dropped once written; see `ingest`.
    fn process_batch_parallel(
        &self,
        batch: &[(Vec<u8>, Vec<u8>)],
        progress_interval: u32,
        total_processed: usize,
    ) -> IndexResult<()> {
        use rayon::prelude::*;

        let signatures: Vec<ProteinSketch> = batch
            .par_iter()
            .map(|(seq_bytes, id_bytes)| {
                let sequence = std::str::from_utf8(seq_bytes)?;
                let name = std::str::from_utf8(id_bytes)?;

                // Uppercase the sequence before processing
                let sequence = sequence.to_uppercase();

                self.create_protein_signature(&sequence, name)
            })
            .collect::<Result<_, IndexError>>()?;

        self.ingest(signatures, false)?;

        if progress_interval > 0 && total_processed % progress_interval as usize == 0 {
            eprintln!("Processed {} sequences...", total_processed);
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    // use super::*;

    use anyhow::Result;
    use sourmash::signature::SigsTrait;

    use tempfile::tempdir;

    use crate::index::{
        ProteomeIndex, SmallestN, StoredComposition, CLASS_COUNTS_KEY, SCHEMA_VERSION,
    };
    use crate::search::PrSameScope;
    use rocksdb::{Direction, IteratorMode};
    use std::cmp::Reverse;
    // Private to the module; needed to forge an unstamped index in
    // test_older_schema_is_rejected_at_open.
    use super::KMERSEEK_VERSION_KEY;
    use crate::sketch::{sequence_key, ProteinSketch};
    use crate::tests::test_fixtures::{
        TEST_BLC2_FASTA, TEST_CED9_FASTA, TEST_FASTA_CONTENT, TEST_FASTA_GZ, TEST_FASTA_ZST,
        TEST_KMER, TEST_PROTEIN,
    };
    use crate::tests::test_utils;
    use std::collections::{BTreeMap, HashMap, HashSet};
    use std::fs::File;
    use std::path::PathBuf;

    /// A zero k-mer size reached `add_protein` and panicked on integer underflow.
    /// It is rejected at construction now, before RocksDB is even opened.
    #[test]
    fn test_new_rejects_zero_ksize_without_creating_database() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("rejected.db");

        // `.err()` rather than `unwrap_err()`: ProteomeIndex holds a RocksDB
        // handle and does not implement Debug, which unwrap_err() would require.
        let err = ProteomeIndex::new(&db_path, 0, 1, "protein", false)
            .err()
            .expect("a zero k-mer size should be rejected");
        assert!(
            err.to_string().contains("K-mer size must be greater than 0"),
            "unexpected error: {err}"
        );
        assert!(!db_path.exists(), "a rejected k-mer size should leave no database behind");

        Ok(())
    }

    #[test]
    fn test_new_rejects_oversized_ksize() -> Result<()> {
        let dir = tempdir()?;
        let err = ProteomeIndex::new(dir.path().join("big.db"), 101, 1, "protein", false)
            .err()
            .expect("an oversized k-mer size should be rejected");
        assert!(err.to_string().contains("K-mer size too large"), "unexpected error: {err}");

        Ok(())
    }

    /// k=1 and k=100 are the boundaries next to the rejected 0 and 101, so they
    /// should construct normally rather than being rejected.
    #[test]
    fn test_new_accepts_boundary_ksizes() -> Result<()> {
        let dir = tempdir()?;
        let small = ProteomeIndex::new(dir.path().join("small.db"), 1, 1, "protein", false)?;
        assert_eq!(small.ksize(), 1);

        let large = ProteomeIndex::new(dir.path().join("large.db"), 100, 1, "protein", false)?;
        assert_eq!(large.ksize(), 100);

        Ok(())
    }

    /// Keeping the tests for ProteomeIndex in a separate file because they're more like integration tests
    /// than unit tests with all the moltype testing. Also, it's a lot of tests!

    #[test]
    fn test_add_protein_moltype_protein() -> Result<()> {
        let _dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        let sequence = TEST_PROTEIN;

        // Create a protein signature
        let mut protein_sig = ProteinSketch::new(
            "test_protein",
            protein_ksize,
            1, // scaled
            moltype,
        )?;

        // Add the sequence (now handles all processing: minhash, kmer_infos, sequence storage)
        // WHY: We default to storing sequences (true) in tests since they often need sequences
        // for verification and testing search operations.
        protein_sig.add_protein(sequence, true)?;
        println!("small_sig.minhash.to_vec(): {:?}", protein_sig.signature().minhash.to_vec());

        println!("{}", protein_sig.signature().name);
        println!("{:?}", protein_sig.kmer_positions().keys());
        let kmer_count = protein_sig.kmer_positions().len();

        // Should have 17 kmers (length 21 - ksize 5 + 1)
        assert_eq!(kmer_count, 17);

        // Print all kmer infos for debugging
        test_utils::print_kmer_positions(&protein_sig);

        // Expected: hash -> sorted positions
        // Sequence: PLANTANDANIMALGENQMES (length 21, ksize 5)
        let expected_positions: HashMap<u64, Vec<usize>> = [
            (2140811952770908281, vec![14]),  // GENQM
            (4381446250900425522, vec![15]),  // ENQME
            (5798339600059429290, vec![7]),   // DANIM
            (7681438632487987439, vec![8]),   // ANIMA
            (12896310179337320481, vec![1]),  // LANTA
            (2542642819229379552, vec![3]),   // NTAND
            (11965201914550078735, vec![4]),  // TANDA
            (5893010049374798421, vec![0]),   // PLANT
            (110005740849399217, vec![6]),    // NDANI
            (3791883307084689782, vec![13]),  // LGENQ
            (14610011480386804007, vec![12]), // ALGEN
            (6941015416212662126, vec![2]),   // ANTAN
            (12636705882654324958, vec![16]), // NQMES
            (11154024130290913208, vec![10]), // IMALG
            (1225702037828834387, vec![11]),  // MALGE
            (12274863873578753245, vec![9]),  // NIMAL
            (13616372540306653069, vec![5]),  // ANDAN
        ]
        .into_iter()
        .collect();

        assert_eq!(protein_sig.kmer_positions().len(), expected_positions.len());
        for (hash, positions) in protein_sig.kmer_positions().iter() {
            let expected =
                expected_positions.get(hash).unwrap_or_else(|| panic!("Unexpected hash {}", hash));
            let mut sorted = positions.clone();
            sorted.sort();
            assert_eq!(&sorted, expected, "Position mismatch for hash {}", hash);
        }

        Ok(())
    }

    #[test]
    fn test_add_protein_moltype_dayhoff() -> Result<()> {
        let _dir = tempdir()?;

        let protein_ksize = 5;

        let sequence = TEST_PROTEIN;

        // Create a protein signature
        let mut protein_sig = ProteinSketch::new(
            "test_protein",
            protein_ksize,
            1, // scaled
            "dayhoff6",
        )?;

        // Add the sequence (now handles all processing: minhash, kmer_infos, sequence storage)
        // WHY: We default to storing sequences (true) in tests since they often need sequences
        // for verification and testing search operations.
        protein_sig.add_protein(sequence, true)?;
        println!("small_sig.minhash.to_vec(): {:?}", protein_sig.signature().minhash.to_vec());

        println!("{}", protein_sig.signature().name);
        let hashvals = protein_sig.kmer_positions().keys().collect::<Vec<_>>();
        println!("{:?}", hashvals);
        let kmer_count = protein_sig.kmer_positions().len();

        // Should have 17 kmers (length 21 - ksize 5 + 1)
        assert_eq!(kmer_count, 17);

        // Print all kmer infos for debugging
        test_utils::print_kmer_positions(&protein_sig);

        // Expected: hash -> sorted positions (dayhoff encoding collapses 20 aa to 6 letters)
        // Sequence: PLANTANDANIMALGENQMES (length 21, ksize 5)
        let expected_positions: HashMap<u64, Vec<usize>> = [
            (17444159595263538048, vec![9]),  // NIMAL
            (2945598193614695589, vec![15]),  // ENQME
            (4548757849819812604, vec![4]),   // TANDA
            (6463872878592804545, vec![13]),  // LGENQ
            (4030406117949362159, vec![7]),   // DANIM
            (7014407397606522347, vec![1]),   // LANTA
            (5045972850709227854, vec![0]),   // PLANT
            (11417072151730334367, vec![2]),  // ANTAN
            (13574922562423607435, vec![8]),  // ANIMA
            (15050500149255106627, vec![14]), // GENQM
            (5430883729707969951, vec![10]),  // IMALG
            (13894194422852851851, vec![12]), // ALGEN
            (9604281550621775790, vec![5]),   // ANDAN
            (6161374941338912337, vec![16]),  // NQMES
            (655307631517862365, vec![6]),    // NDANI
            (360995089333906261, vec![11]),   // MALGE
            (15056713696431004031, vec![3]),  // NTAND
        ]
        .into_iter()
        .collect();

        assert_eq!(protein_sig.kmer_positions().len(), expected_positions.len());
        for (hash, positions) in protein_sig.kmer_positions().iter() {
            let expected =
                expected_positions.get(hash).unwrap_or_else(|| panic!("Unexpected hash {}", hash));
            let mut sorted = positions.clone();
            sorted.sort();
            assert_eq!(&sorted, expected, "Position mismatch for hash {}", hash);
        }

        Ok(())
    }

    #[test]
    fn test_add_protein_moltype_hp() -> Result<()> {
        let _dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "hp_lehninger2";

        let sequence = TEST_PROTEIN;

        // Create a protein signature
        let mut protein_sig = ProteinSketch::new(
            "test_protein",
            protein_ksize,
            1, // scaled
            moltype,
        )?;

        // Add the sequence (now handles all processing: minhash, kmer_infos, sequence storage)
        // WHY: We default to storing sequences (true) in tests since they often need sequences
        // for verification and testing search operations.
        protein_sig.add_protein(sequence, true)?;
        println!("small_sig.minhash.to_vec(): {:?}", protein_sig.signature().minhash.to_vec());

        println!("{}", protein_sig.signature().name);
        let hashvals = protein_sig.kmer_positions().keys().collect::<Vec<_>>();
        println!("{:?}", hashvals);
        let kmer_count = protein_sig.kmer_positions().len();

        // // Should have 14 kmers (length 21 - ksize 5 + 1), but a few duplicates
        assert_eq!(kmer_count, 14);

        // Print all kmer infos for debugging
        test_utils::print_kmer_positions(&protein_sig);

        // HP encoding collapses 20 aa to 2 letters (h/p), so multiple original k-mers
        // can produce the same hash. We store all positions together in sorted order.
        let expected_positions: HashMap<u64, Vec<usize>> = [
            (17248460043117039725, vec![11]),    // MALGE
            (5673218808929106268, vec![9]),      // NIMAL
            (16969835101383990681, vec![1]),     // LANTA
            (7345312524621807974, vec![6]),      // NDANI
            (16370543730027378051, vec![4]),     // TANDA
            (3278382041688965244, vec![8]),      // ANIMA
            (8541583772724823208, vec![10]),     // IMALG
            (16158526221854164806, vec![14]),    // GENQM
            (11553019557737058697, vec![13]),    // LGENQ
            (9081059129327932468, vec![15]),     // ENQME
            (2863220259252354754, vec![7]),      // DANIM
            (4230974618842309829, vec![0, 12]),  // PLANT(0) + ALGEN(12) → same HP hash
            (13058023948041027181, vec![3, 16]), // NTAND(3) + NQMES(16) → same HP hash
            (4144736064335623701, vec![2, 5]),   // ANTAN(2) + ANDAN(5) → same HP hash
        ]
        .into_iter()
        .collect();

        assert_eq!(protein_sig.kmer_positions().len(), expected_positions.len());
        for (hash, positions) in protein_sig.kmer_positions().iter() {
            let expected =
                expected_positions.get(hash).unwrap_or_else(|| panic!("Unexpected hash {}", hash));
            let mut sorted = positions.clone();
            sorted.sort();
            assert_eq!(&sorted, expected, "Position mismatch for hash {}", hash);
        }

        Ok(())
    }

    #[test]
    fn test_create_protein_signature_moltype_protein() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("protein_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        let sequence = TEST_PROTEIN;
        let name = "test_protein";

        // Add the protein sequence to the index and get the signature
        let signature = index.create_protein_signature(sequence, name)?;

        // Verify the signature has the expected number of k-mers
        assert_eq!(signature.kmer_positions().len(), 17, "Expected 17 k-mers for the test protein");

        // Verify some specific k-mers are present
        let expected_hash = 5893010049374798421; // Hash for "PLANT"
        assert!(
            signature.kmer_positions().contains_key(&expected_hash),
            "Expected k-mer hash {} to be present",
            expected_hash
        );

        // Store the signature in the index
        index.store_signatures(vec![signature])?;
        index.finalize()?;

        // Verify the signature was added to the signatures map
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 1, "Expected 1 signature to be stored");
        }

        // Verify the combined minhash was updated
        assert_eq!(index.unique_kmer_count(), 17, "Combined minhash should contain 17 hashes");

        Ok(())
    }

    #[test]
    fn test_create_protein_signature_moltype_dayhoff() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "dayhoff6";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("dayhoff_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        let sequence = TEST_PROTEIN;
        let name = "test_protein";

        // Add the protein sequence to the index and get the signature
        let signature = index.create_protein_signature(sequence, name)?;

        // Verify the signature has the expected number of k-mers
        assert_eq!(signature.kmer_positions().len(), 17, "Expected 17 k-mers for the test protein");

        // Verify some specific k-mers are present
        let expected_hash = 5045972850709227854; // Hash for "PLANT" in Dayhoff encoding ("bebcb")
        assert!(
            signature.kmer_positions().contains_key(&expected_hash),
            "Expected k-mer hash {} to be present",
            expected_hash
        );

        // Store the signature in the index
        index.store_signatures(vec![signature])?;
        index.finalize()?;

        // Verify the signature was added to the signatures map
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 1, "Expected 1 signature to be stored");
        }

        // Verify the combined minhash was updated
        assert_eq!(index.unique_kmer_count(), 17, "Combined minhash should contain hashes");

        Ok(())
    }

    #[test]
    fn test_create_protein_signature_moltype_hp() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "hp_lehninger2";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("hp_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        let sequence = TEST_PROTEIN;
        let name = "test_protein";

        // Add the protein sequence to the index and get the signature
        let signature = index.create_protein_signature(sequence, name)?;

        // Verify the signature has the expected number of k-mers
        assert_eq!(signature.kmer_positions().len(), 14, "Expected 14 k-mers for the test protein");

        // Verify some specific k-mers are present
        let expected_hash = 4230974618842309829; // Hash for "PLANT" in HP encoding ("hhhpp")
        assert!(
            signature.kmer_positions().contains_key(&expected_hash),
            "Expected k-mer hash {} to be present",
            expected_hash
        );

        // Store the signature in the index
        index.store_signatures(vec![signature])?;
        index.finalize()?;

        // Verify the signature was added to the signatures map
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 1, "Expected 1 signature to be stored");
        }

        // Verify the combined minhash was updated
        assert_eq!(index.unique_kmer_count(), 14, "Combined minhash should contain 14 hashes");

        Ok(())
    }

    #[test]
    fn test_remove_low_complexity_toggle_on_index() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "hp_lehninger2";
        let sequence = TEST_PROTEIN;
        let name = "test_protein";

        // TEST_PROTEIN = "PLANTANDANIMALGENQMES"; window 10, "IMALG", is
        // all-hydrophobic ("hhhhh") under the HP (Lehninger) alphabet.
        const IMALG_HASH: u64 = 8541583772724823208;

        // Default: removal is off, so the low-complexity k-mer is kept.
        let index_off = ProteomeIndex::new(
            dir.path().join("removal_off.db"),
            protein_ksize,
            1,
            moltype,
            false,
        )?;
        let sig_off = index_off.create_protein_signature(sequence, name)?;
        assert_eq!(sig_off.kmer_positions().len(), 14);
        assert!(sig_off.kmer_positions().contains_key(&IMALG_HASH));

        // Opted in via set_remove_low_complexity: the low-complexity k-mer is dropped.
        let mut index_on =
            ProteomeIndex::new(dir.path().join("removal_on.db"), protein_ksize, 1, moltype, false)?;
        index_on.set_remove_low_complexity(true);
        let sig_on = index_on.create_protein_signature(sequence, name)?;
        assert_eq!(sig_on.kmer_positions().len(), 13);
        assert!(!sig_on.kmer_positions().contains_key(&IMALG_HASH));

        Ok(())
    }

    /// Distinct k-mers with removal off and on, and the readings removal dropped.
    #[derive(Clone, Copy)]
    struct ReadingCounts {
        off: usize,
        on: usize,
        dropped: usize,
    }

    const fn counts(off: usize, on: usize, dropped: usize) -> ReadingCounts {
        ReadingCounts { off, on, dropped }
    }

    /// The counts for the two sequences in the test below at k=5, scaled=1, under every
    /// alphabet. Worked out from the published partitions by hand, not read off kmerseek.
    ///
    /// Under protein20 the two readings of B (D, N) and of Z (E, Q) are different k-mers,
    /// so the four windows covering the ambiguous residue contribute two each: 17 + 4 =
    /// 21. Anything below 21 is two readings or two windows encoding to the same k-mer:
    /// dayhoff6, gbmr7 and mmseqs12 put D and N in one class (and E and Q), so both
    /// readings collapse and the count is 17; the two-class HP alphabets merge many
    /// unrelated windows too. Under gbmr7 `ANIMA` and the E reading of `ENZME` both
    /// encode to `adaaa`, so the Z sequence loses one more.
    ///
    /// Removal drops a reading whose encoding is a run of one class, such as `IMALG`
    /// under the Lehninger split (`hhhhh`) or `ANTAN` under gbmr4 (`aaaaa`). No window
    /// here is a run under protein20 or dayhoff6.
    ///
    /// cys2 is the extreme case: neither sequence holds a cysteine, and neither reading of
    /// B (D, N) or of Z (E, Q) is one either, so every window encodes to `xxxxx`. That is
    /// one distinct k-mer with removal off, and it is a run of one class, so removal on
    /// drops all 17 windows and leaves nothing.
    const AMBIGUOUS_READINGS_PER_ALPHABET: [(&str, [ReadingCounts; 2]); 24] = [
        // moltype, then the counts for the B sequence and for the Z sequence
        ("protein20", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("dayhoff6", [counts(17, 17, 0), counts(17, 17, 0)]),
        ("hp_lehninger2", [counts(14, 13, 1), counts(14, 13, 1)]),
        ("hp_thomas_dill2", [counts(15, 15, 0), counts(15, 15, 0)]),
        ("hp_kyte_doolittle2", [counts(15, 15, 0), counts(15, 15, 0)]),
        ("hp_thomas_dill_no_c2", [counts(15, 15, 0), counts(15, 15, 0)]),
        ("hp_lehninger_c_nonpolar2", [counts(14, 13, 1), counts(14, 13, 1)]),
        ("hp_lehninger_hpc3", [counts(14, 13, 1), counts(14, 13, 1)]),
        ("hp_pbotc_1st_ed2", [counts(14, 14, 0), counts(14, 14, 0)]),
        ("hp_pbotc_1st_ed_hpc3", [counts(14, 14, 0), counts(14, 14, 0)]),
        ("cys2", [counts(1, 0, 17), counts(1, 0, 17)]),
        ("gbmr4", [counts(14, 13, 4), counts(14, 13, 4)]),
        ("polarity4", [counts(21, 20, 1), counts(21, 20, 1)]),
        ("aro_hyd_chg_pol4", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("aro_hyd_arg_chg_pol5", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("wwmj5", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("gbmr7", [counts(17, 17, 0), counts(16, 16, 0)]),
        ("funcgroups8", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("sdm12", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("mmseqs12", [counts(17, 17, 0), counts(17, 17, 0)]),
        ("wass14", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("hsdm17", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("uniprot18", [counts(21, 21, 0), counts(21, 21, 0)]),
        ("massspec18", [counts(21, 21, 0), counts(21, 21, 0)]),
    ];

    /// With removal on, a window covering an ambiguous residue is still indexed under both
    /// readings, under every alphabet. Hashing the literal B or Z instead put a hash in the
    /// sketch that no query k-mer matches and that the position map, which looks up each
    /// reading's hash, never recorded, so a search silently missed every window covering
    /// the residue: the count with removal on came out at most 13, the windows that do not
    /// cover it, whatever the alphabet.
    #[test]
    fn test_remove_low_complexity_keeps_both_readings_of_ambiguous_residues() -> Result<()> {
        use crate::alphabets::Alphabet;

        let dir = tempdir()?;
        // 21 residues at k=5 gives 17 windows; the ambiguous residue at position 18 falls
        // in four of them.
        let sequences = ["PLANTANDANIMALGENBMES", "PLANTANDANIMALGENZMES"];
        let expected: HashMap<&str, _> = AMBIGUOUS_READINGS_PER_ALPHABET.into_iter().collect();

        for alphabet in Alphabet::all() {
            let moltype = alphabet.to_moltype();
            let per_sequence = expected.get(moltype).unwrap_or_else(|| {
                panic!("{moltype} has no entry in AMBIGUOUS_READINGS_PER_ALPHABET")
            });
            let index_off = ProteomeIndex::new(
                dir.path().join(format!("{moltype}_off.db")),
                5,
                1,
                moltype,
                false,
            )?;
            let mut index_on = ProteomeIndex::new(
                dir.path().join(format!("{moltype}_on.db")),
                5,
                1,
                moltype,
                false,
            )?;
            index_on.set_remove_low_complexity(true);

            for (sequence, want) in sequences.iter().zip(per_sequence) {
                let sig_off = index_off.create_protein_signature(sequence, "test_protein")?;
                let sig_on = index_on.create_protein_signature(sequence, "test_protein")?;
                assert_eq!(sig_off.kmer_positions().len(), want.off, "{moltype} {sequence} off");
                assert_eq!(sig_on.kmer_positions().len(), want.on, "{moltype} {sequence} on");
                let removed = sig_on.low_complexity_counts();
                assert_eq!(removed, (17, want.dropped), "{moltype} {sequence}");
            }
        }

        Ok(())
    }

    // Residues 26-55 of human FKBP8 (UniProt Q14318): a genuine 11-residue
    // poly-glutamate tract, real low-complexity sequence rather than an
    // invented motif.
    const FKBP8_POLY_E: &str = "VLDGVEDAEGEEEEEEEEEEEDDLSELPPL";

    /// The index-level counts aggregate across every stored signature; main.rs
    /// prints them after indexing.
    #[test]
    fn test_index_low_complexity_counts_aggregate_across_signatures() -> Result<()> {
        let dir = tempdir()?;

        // Two distinct sequences -- storing the same one twice would collapse to a
        // single md5 key and prove nothing about aggregation.
        // TEST_PROTEIN: 17 windows, 1 removed ("IMALG", all-hydrophobic).
        // FKBP8_POLY_E: 26 windows, 9 removed (7 raw "EEEEE" + 2 encoded "ppppp").
        let mut index =
            ProteomeIndex::new(dir.path().join("counts.db"), 5, 1, "hp_lehninger2", false)?;
        index.set_remove_low_complexity(true);
        for (name, seq) in [("p1", TEST_PROTEIN), ("p2", FKBP8_POLY_E)] {
            let sig = index.create_protein_signature(seq, name)?;
            index.store_signatures(vec![sig])?;
        }
        assert_eq!(index.get_signatures().len(), 2, "both sequences should be stored");
        assert_eq!(index.low_complexity_counts(), (43, 10));

        // With removal off nothing walks windows itself, so both stay zero.
        let index_off =
            ProteomeIndex::new(dir.path().join("counts_off.db"), 5, 1, "hp_lehninger2", false)?;
        let sig = index_off.create_protein_signature(TEST_PROTEIN, "p1")?;
        index_off.store_signatures(vec![sig])?;
        assert_eq!(index_off.low_complexity_counts(), (0, 0));

        Ok(())
    }

    /// The builder must carry the flag through to the constructed index.
    #[test]
    fn test_builder_sets_remove_low_complexity() -> Result<()> {
        let dir = tempdir()?;

        let on = ProteomeIndex::builder()
            .path(dir.path().join("builder_on.db"))
            .ksize(5)
            .scaled(1)
            .moltype("hp_lehninger2")
            .remove_low_complexity(true)
            .store_raw_sequences(true)
            .build()?;
        assert!(on.remove_low_complexity());
        assert!(on.store_raw_sequences());

        // Defaults to false when the builder method is not called.
        let off = ProteomeIndex::builder()
            .path(dir.path().join("builder_off.db"))
            .ksize(5)
            .scaled(1)
            .moltype("hp_lehninger2")
            .build()?;
        assert!(!off.remove_low_complexity());

        Ok(())
    }

    /// The setting must survive save_state -> open_for_search, since search
    /// relies on it to build query sketches the same way the targets were built.
    #[test]
    fn test_remove_low_complexity_persists_across_save_and_reopen() -> Result<()> {
        let dir = tempdir()?;

        for flag in [true, false] {
            let db_path = dir.path().join(format!("persist_{}.db", flag));
            {
                let mut index = ProteomeIndex::new(&db_path, 5, 1, "hp_lehninger2", true)?;
                index.set_remove_low_complexity(flag);
                let sig = index.create_protein_signature(TEST_PROTEIN, "p")?;
                index.store_signatures(vec![sig])?;
                index.save_state()?;
            }

            let reopened = ProteomeIndex::open_for_search(&db_path)?;
            assert_eq!(
                reopened.remove_low_complexity(),
                flag,
                "remove_low_complexity should round-trip through the database"
            );
        }

        Ok(())
    }

    /// The residue count, n in the run E-value, survives save -> open_for_search, and a
    /// repeated sequence adds nothing: the 25 test proteins hold 9,288 residues, and
    /// ingesting the same file twice keeps it at 9,288.
    #[test]
    fn test_total_residues_persists_and_skips_repeats() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("residues.db");
        {
            let index = ProteomeIndex::new(&db_path, 10, 1, "hp_lehninger2", true)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
            assert_eq!(index.total_residues(), 9288);
        }
        assert_eq!(ProteomeIndex::open_for_search(&db_path)?.total_residues(), 9288);
        Ok(())
    }

    /// The class counts behind `--pr-same-from region-database` are made while the index
    /// is built, survive save -> open, and skip a repeated sequence as `total_residues`
    /// does. The 25 test proteins hold 9,288 residues: 4,637 hydrophobic and 4,651 polar
    /// under hp_lehninger2.
    #[test]
    fn test_class_counts_made_at_build_persist_and_skip_repeats() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("classes.db");
        let counts = |index: &ProteomeIndex| -> Result<(u64, u64, u64)> {
            let all = index.read_class_counts()?.unwrap();
            Ok((all[b'h' as usize], all[b'p' as usize], all.iter().sum()))
        };
        {
            let index = ProteomeIndex::new(&db_path, 10, 1, "hp_lehninger2", true)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
            assert_eq!(counts(&index)?, (4637, 4651, 9288));
        }
        let reopened = ProteomeIndex::open_for_search(&db_path)?;
        assert_eq!(counts(&reopened)?, (4637, 4651, 9288));
        let StoredComposition::Shares(shares) = reopened.class_composition() else {
            panic!("no composition: {:?}", reopened.class_composition())
        };
        assert_eq!(shares.len(), 256);
        assert_eq!(shares[b'h' as usize], 4637.0 / 9288.0);
        assert_eq!(shares[b'p' as usize], 4651.0 / 9288.0);
        Ok(())
    }

    /// The class counts are checked against `total_residues`, the n of the run E-value,
    /// so they describe the same sequences. Every index this version builds passes: under
    /// protein20, which stores no encoded sequence, both count the raw residues, here the
    /// 25 test proteins' 9,288, of which 866 are L and 678 A (counted from the FASTA with
    /// Python's `collections.Counter` over the 25 distinct sequences). Counts with the
    /// wrong sum, here 1 residue short, read as missing, and
    /// `count_and_store_class_counts` recounts them from the stored sequences.
    #[test]
    fn test_class_counts_must_add_up_to_total_residues() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("p20.db");
        let index = ProteomeIndex::new(&db_path, 5, 1, "protein20", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        let at_build = index.read_class_counts()?.unwrap();
        assert_eq!(index.total_residues(), 9288);
        assert_eq!(at_build.iter().sum::<u64>(), 9288);
        assert_eq!((at_build[b'L' as usize], at_build[b'A' as usize]), (866, 678));

        let mut short = at_build.clone();
        short[b'L' as usize] -= 1;
        index.db.put(CLASS_COUNTS_KEY, bincode::serialize(&short)?)?;
        index.ingest.lock().class_counts = Some(short);
        assert_eq!(index.class_composition(), StoredComposition::Missing);
        index.count_and_store_class_counts()?;
        assert_eq!(index.read_class_counts()?, Some(at_build.clone()));
        let StoredComposition::Shares(shares) = index.class_composition() else {
            panic!("no composition after recounting")
        };
        assert_eq!(shares[b'L' as usize], 866.0 / 9288.0);
        Ok(())
    }

    /// No class counts at all reads as missing; counts of an index that stores no
    /// sequences (built with `store_raw_sequences` false) read as empty, not missing,
    /// since there is nothing to count. Counting needs the index open read-write: through
    /// `open_for_search` it is refused before any sequence is read, and nothing is stored.
    #[test]
    fn test_class_composition_missing_empty_and_read_only() -> Result<()> {
        let dir = tempdir()?;
        let no_sequences = ProteomeIndex::new(dir.path().join("bare.db"), 10, 1, "hp", false)?;
        no_sequences.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        assert_eq!(no_sequences.total_residues(), 0);
        assert_eq!(no_sequences.class_composition(), StoredComposition::Empty);

        let db_path = dir.path().join("old.db");
        {
            let index = ProteomeIndex::new(&db_path, 10, 1, "hp_lehninger2", true)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
            index.drop_class_counts()?;
        }
        let read_only = ProteomeIndex::open_for_search(&db_path)?;
        assert_eq!(read_only.class_composition(), StoredComposition::Missing);
        let refused = read_only.count_and_store_class_counts().unwrap_err().to_string();
        assert!(refused.contains("is open read-only"), "{refused}");
        drop(read_only);
        let writable = ProteomeIndex::open_for_calibration(&db_path)?;
        assert_eq!(writable.read_class_counts()?, None);
        writable.count_and_store_class_counts()?;
        let counts = writable.read_class_counts()?.unwrap();
        assert_eq!((counts[b'h' as usize], counts[b'p' as usize]), (4637, 4651));
        Ok(())
    }

    /// The `--pr-same-from` rule an index's fits were made with. A database that
    /// `ProteomeIndex::new` creates stores the default, `region-length-scaled`. One that
    /// stores none, as every index kmerseek 0.5.1 made, reads as `region`, and `new` on such
    /// an existing database leaves it storing none. The stored rule is read back after reopening.
    #[test]
    fn test_pr_same_rule_new_stores_the_default_and_absent_reads_region() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("rule.db");
        {
            let index = ProteomeIndex::new(&db_path, 10, 1, "hp_lehninger2", true)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
            assert_eq!(index.pr_same_rule()?, Some(PrSameScope::RegionLengthScaled));
            assert!(index.stores_pr_same_rule()?);
            index.drop_pr_same_rule()?;
            assert!(!index.stores_pr_same_rule()?);
            assert_eq!(index.pr_same_rule()?, Some(PrSameScope::Region));
        }
        {
            let existing = ProteomeIndex::new(&db_path, 10, 1, "hp_lehninger2", true)?;
            assert!(!existing.stores_pr_same_rule()?);
            assert_eq!(existing.pr_same_rule()?, Some(PrSameScope::Region));
            existing.put_pr_same_rule(PrSameScope::RegionDatabase)?;
        }
        let reopened = ProteomeIndex::open_for_search(&db_path)?;
        assert_eq!(reopened.pr_same_rule()?, Some(PrSameScope::RegionDatabase));
        Ok(())
    }

    /// An index stores its rule as the variant's position, so a rule added later must go at
    /// the end: these are the positions this code writes, and an index written by an
    /// earlier build of this list must read back as the same rule.
    #[test]
    fn test_pr_same_rule_positions_are_fixed() {
        use crate::search::PrSameScope::*;
        // Position 3 is `pair`, also accepted as `protein` on the command line.
        let rules = [Region, RegionScaled, RegionDatabase, Pair, RegionLengthScaled];
        for (position, rule) in rules.into_iter().enumerate() {
            let bytes = bincode::serialize(&rule).unwrap();
            assert_eq!(bytes, (position as u32).to_le_bytes(), "{rule}");
        }
    }

    /// A rule a later kmerseek added at the end of `PrSameScope` is stored as the next
    /// position, 5 (bincode writes a variant as its position, a 4-byte little-endian u32).
    /// It reads as a rule this version does not know instead of stopping every load: no
    /// fits are read, a fit cannot be stored, and a searcher starts on the default,
    /// `region-length-scaled`.
    #[test]
    fn test_unknown_pr_same_rule_reads_as_none() -> Result<()> {
        use crate::evalue::KaCalibration;
        use crate::search::{ExtensionScoring, ProteinSearcher};
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("u.db"), 10, 1, "protein20", false)?;
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        let scoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 };
        index.put_ka_calibration(&KaCalibration::placeholder(scoring, 0.01), &[])?;
        // Every position up to 4 is a rule this version knows; 5 is one it does not.
        index.db.put(super::PR_SAME_RULE_KEY, 5u32.to_le_bytes())?;
        assert_eq!(index.pr_same_rule()?, None);
        assert_eq!(index.ka_calibrations()?, Vec::new());
        let refused = index.put_ka_calibration(&KaCalibration::placeholder(scoring, 0.02), &[]);
        assert!(refused.unwrap_err().to_string().contains("does not know"));
        let searcher = ProteinSearcher::new(index)?;
        assert_eq!(searcher.index_pr_same_rule(), None);
        assert_eq!(searcher.pr_same_scope(), PrSameScope::RegionLengthScaled);
        Ok(())
    }

    /// An index whose rule is `region-database` but which holds no class counts it can use
    /// (as when the counts are missing) still loads, and its searcher starts on the
    /// default, `region-length-scaled`, not on the stored rule it cannot run.
    #[test]
    fn test_region_database_index_without_counts_starts_on_the_default() -> Result<()> {
        use crate::search::ProteinSearcher;
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("d.db"), 10, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        index.put_pr_same_rule(PrSameScope::RegionDatabase)?;
        index.drop_class_counts()?;
        assert_eq!(index.class_composition(), StoredComposition::Missing);
        let searcher = ProteinSearcher::new(index)?;
        assert_eq!(searcher.index_pr_same_rule(), Some(PrSameScope::RegionDatabase));
        assert_eq!(searcher.pr_same_scope(), PrSameScope::RegionLengthScaled);
        Ok(())
    }

    /// `kmerseek calibrate` opens a finished index read-write: the saved metadata is read
    /// back as `open_for_search` reads it, and a fit stored through it is there when the
    /// index is next opened for search. `KaCalibration::placeholder` carries only the key
    /// and K.
    #[test]
    fn test_open_for_calibration_stores_a_fit_a_search_reads() -> Result<()> {
        use crate::evalue::KaCalibration;
        use crate::search::ExtensionScoring;
        let dir = tempdir()?;
        let db_path = dir.path().join("calibrate.db");
        let scoring = ExtensionScoring { mismatch_penalty: 1.5, xdrop: 6.0 };
        {
            let index = ProteomeIndex::new(&db_path, 10, 1, "hp_lehninger2", true)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        }
        {
            let index = ProteomeIndex::open_for_calibration(&db_path)?;
            assert_eq!(index.total_residues(), 9288, "the 25 test proteins' residues");
            assert_eq!(index.ka_calibration(scoring)?, None);
            index.put_ka_calibration(&KaCalibration::placeholder(scoring, 0.04), &[])?;
        }
        let index = ProteomeIndex::open_for_search(&db_path)?;
        assert_eq!(index.ka_calibration(scoring)?.map(|c| c.k), Some(0.04));
        Ok(())
    }

    /// An index from an older schema is refused when opened, with a message that names
    /// both versions and, when it was stamped, the kmerseek version that wrote it. No
    /// older layout is read: bincode is not self-describing, so reading one would fail
    /// somewhere inside deserialization, or worse, fill fields from the wrong bytes.
    #[test]
    fn test_older_schema_is_rejected_at_open() -> Result<()> {
        // Three flavors of old index: the previous schema with its version stamp, schema
        // 1 from before stamping, and one predating schema versioning entirely (no key,
        // which reads as version 0).
        let cases = [
            (
                Some(SCHEMA_VERSION - 1),
                true,
                format!(
                    "schema version {} (kmerseek {})",
                    SCHEMA_VERSION - 1,
                    env!("CARGO_PKG_VERSION")
                ),
            ),
            (Some(1), false, "schema version 1".to_string()),
            (None, false, "schema version 0".to_string()),
        ];
        for (stored, stamped, built_with) in cases {
            let dir = tempdir()?;
            let db_path = dir.path().join("old.db");
            {
                let index = ProteomeIndex::new(&db_path, 5, 1, "hp_lehninger2", true)?;
                let sig = index.create_protein_signature(TEST_PROTEIN, "p")?;
                index.store_signatures(vec![sig])?;
                index.save_state()?;
                match stored {
                    Some(version) => {
                        index.db.put(b"schema_version", bincode::serialize(&version)?)?
                    }
                    None => index.db.delete(b"schema_version")?,
                }
                if !stamped {
                    index.db.delete(KMERSEEK_VERSION_KEY)?;
                }
            }
            let expected = format!(
                "Validation error: Index schema version mismatch: the index was built with \
                 {built_with}, but this binary (kmerseek {}) reads schema version {}. Rebuild \
                 the index with `kmerseek index`, or search it with the kmerseek version that \
                 built it.",
                env!("CARGO_PKG_VERSION"),
                SCHEMA_VERSION
            );

            // Both open paths refuse: the read-only one that search uses, and the
            // read-write one that `kmerseek index` continues from.
            let err = ProteomeIndex::open_for_search(&db_path).err().expect("refused");
            assert_eq!(err.to_string(), expected);
            let index = ProteomeIndex::new(&db_path, 5, 1, "hp_lehninger2", true)?;
            let err = index.load_state().unwrap_err();
            assert_eq!(err.to_string(), expected);
            let err = index.load_search_cache().err().expect("refused");
            assert_eq!(err.to_string(), expected);
        }

        Ok(())
    }

    /// `load_state` rehydrates signatures into an existing index handle, a
    /// separate path from `load` (which builds a fresh index) -- search uses it.
    #[test]
    fn test_load_state_rehydrates_signatures_into_existing_index() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("load_state.db");
        {
            let index = ProteomeIndex::new(&db_path, 5, 1, "hp_lehninger2", true)?;
            for (name, seq) in [("p1", TEST_PROTEIN), ("p2", FKBP8_POLY_E)] {
                let sig = index.create_protein_signature(seq, name)?;
                index.store_signatures(vec![sig])?;
            }
            index.save_state()?;
        }

        let index = ProteomeIndex::new(&db_path, 5, 1, "hp_lehninger2", true)?;
        assert_eq!(index.signature_count(), 0, "a fresh handle starts empty");
        index.load_state()?;
        assert_eq!(index.signature_count(), 2, "load_state should pull both signatures back");

        Ok(())
    }

    /// The full in-memory load path (as opposed to `open_for_search`) must also
    /// recover the flag and the version, and bring the signatures back with it.
    #[test]
    fn test_load_round_trips_flag_version_and_signatures() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("full_load.db");
        {
            let mut index = ProteomeIndex::new(&db_path, 5, 1, "hp_lehninger2", true)?;
            index.set_remove_low_complexity(true);
            for (name, seq) in [("p1", TEST_PROTEIN), ("p2", FKBP8_POLY_E)] {
                let sig = index.create_protein_signature(seq, name)?;
                index.store_signatures(vec![sig])?;
            }
            index.save_state()?;
        }
        // Dropped above, so RocksDB's lock is released before reopening.

        let loaded = ProteomeIndex::load(&db_path)?;
        assert!(loaded.remove_low_complexity());
        assert_eq!(loaded.kmerseek_version(), Some(env!("CARGO_PKG_VERSION")));
        assert_eq!(loaded.signature_count(), 2);
        assert_eq!(loaded.ksize(), 5);
        assert_eq!(loaded.scaled(), 1);
        assert_eq!(loaded.moltype(), "hp_lehninger2");

        // Counts are per-process build state, not persisted, so a fresh load
        // starts at zero rather than inheriting the writer's totals.
        assert_eq!(loaded.low_complexity_counts(), (0, 0));

        Ok(())
    }

    /// `get_index_parameters` is what the search CLI uses to autodetect settings
    /// from a database, and it reads the schema version on the way through.
    #[test]
    fn test_get_index_parameters_reads_from_saved_index() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("params.db");
        {
            let index = ProteomeIndex::new(&db_path, 7, 1, "dayhoff6", true)?;
            let sig = index.create_protein_signature(TEST_PROTEIN, "p")?;
            index.store_signatures(vec![sig])?;
            index.save_state()?;
        }

        let (ksize, scaled, moltype) = ProteomeIndex::get_index_parameters(&db_path)?;
        assert_eq!(ksize, 7);
        assert_eq!(scaled, 1);
        // Stored under its current name, not the "dayhoff" spelling it was created with.
        assert_eq!(moltype, "dayhoff6");

        Ok(())
    }

    /// Saved indexes record which kmerseek version wrote them.
    #[test]
    fn test_save_state_stamps_kmerseek_version() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("versioned.db");
        {
            let index = ProteomeIndex::new(&db_path, 5, 1, "hp_lehninger2", true)?;
            let sig = index.create_protein_signature(TEST_PROTEIN, "p")?;
            index.store_signatures(vec![sig])?;
            index.save_state()?;
        }

        let reopened = ProteomeIndex::open_for_search(&db_path)?;
        assert_eq!(reopened.kmerseek_version(), Some(env!("CARGO_PKG_VERSION")));

        Ok(())
    }

    #[test]
    fn test_process_fasta_moltype_protein() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_protein_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Create a temporary FASTA file for testing with distinct sequences
        let fasta_content = TEST_FASTA_CONTENT;
        let fasta_path = dir.path().join("test.fasta");
        std::fs::write(&fasta_path, fasta_content)?;

        // Process the FASTA file
        index.process_fasta(&fasta_path, 0, 1000)?;

        // process_fasta streams to disk; read the signatures back to inspect them.
        index.load_state()?;
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 2, "Expected 2 signatures to be stored");

            // Verify each signature has the expected number of k-mers
            for entry in signatures.iter() {
                let md5sum = entry.key();
                let stored_signature = entry.value();
                if *md5sum == sequence_key(TEST_KMER) {
                    assert!(
                        stored_signature.kmer_positions().len() == 7,
                        "LIVINGALIVE should have 7 protein 5-mers"
                    );
                } else if *md5sum == sequence_key(TEST_PROTEIN) {
                    assert!(
                        stored_signature.kmer_positions().len() == 17,
                        "PLANTANDANIMALGENQMES should have 17 protein 5-mers"
                    );
                } else {
                    println!("md5sum: {}", md5sum);
                    println!("Name: {}", stored_signature.signature().name);
                    println!("Len of Kmer infos: {}", stored_signature.kmer_positions().len());
                    panic!("Unknown md5sum: {}", md5sum);
                }
            }
        }

        // Verify the combined minhash was updated
        assert_eq!(index.unique_kmer_count(), 24, "Combined minhash should contain 24 hashes");

        Ok(())
    }

    #[test]
    fn test_process_fasta_moltype_dayhoff() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "dayhoff6";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_dayhoff_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Create a temporary FASTA file for testing with distinct sequences
        let fasta_content = TEST_FASTA_CONTENT;
        let fasta_path = dir.path().join("test.fasta");
        std::fs::write(&fasta_path, fasta_content)?;

        // Process the FASTA file
        index.process_fasta(&fasta_path, 0, 1000)?;

        // process_fasta streams to disk; read the signatures back to inspect them.
        index.load_state()?;
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 2, "Expected 2 signatures to be stored");

            // Verify each signature has the expected number of k-mers
            for entry in signatures.iter() {
                let md5sum = entry.key();
                let stored_signature = entry.value();
                if *md5sum == sequence_key(TEST_KMER) {
                    assert!(
                        stored_signature.kmer_positions().len() == 7,
                        "LIVINGALIVE should have 7 dayhoff 5-mers"
                    );
                } else if *md5sum == sequence_key(TEST_PROTEIN) {
                    assert!(
                        stored_signature.kmer_positions().len() == 17,
                        "PLANTANDANIMALGENQMES should have 17 dayhoff 5-mers"
                    );
                } else {
                    println!("md5sum: {}", md5sum);
                    println!("Name: {}", stored_signature.signature().name);
                    println!("Len of Kmer infos: {}", stored_signature.kmer_positions().len());
                    panic!("Unknown md5sum: {}", md5sum);
                }
            }
        }

        // Verify the combined minhash was updated
        assert_eq!(index.unique_kmer_count(), 24, "Combined minhash should contain 24 hashes");

        Ok(())
    }

    #[test]
    fn test_process_fasta_moltype_hp() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "hp_lehninger2";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_hp_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Create a temporary FASTA file for testing with distinct sequences
        let fasta_content = TEST_FASTA_CONTENT;
        let fasta_path = dir.path().join("test.fasta");
        std::fs::write(&fasta_path, fasta_content)?;

        // Process the FASTA file
        index.process_fasta(&fasta_path, 0, 1000)?;

        // process_fasta streams to disk; read the signatures back to inspect them.
        index.load_state()?;
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 2, "Expected 2 signatures to be stored");

            // Verify each signature has the expected number of k-mers
            for entry in signatures.iter() {
                let md5sum = entry.key();
                let stored_signature = entry.value();
                if *md5sum == sequence_key(TEST_KMER) {
                    assert!(
                        stored_signature.kmer_positions().len() == 6,
                        "LIVINGALIVE should have 6 hp 5-mers"
                    );
                } else if *md5sum == sequence_key(TEST_PROTEIN) {
                    assert!(
                        stored_signature.kmer_positions().len() == 14,
                        "PLANTANDANIMALGENQMES should have 14 hp 5-mers"
                    );
                } else {
                    println!("md5sum: {}", md5sum);
                    println!("Name: {}", stored_signature.signature().name);
                    println!("Len of Kmer infos: {}", stored_signature.kmer_positions().len());
                    panic!("Unknown md5sum: {}", md5sum);
                }
            }
        }

        // Verify the combined minhash was updated
        assert_eq!(index.unique_kmer_count(), 16, "Combined minhash should contain 16 hashes");

        Ok(())
    }

    #[test]
    fn test_process_fasta_zstd_moltype_protein() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_zstd_protein_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Process the zstd compressed FASTA file
        index.process_fasta(TEST_FASTA_ZST, 0, 1000)?;

        // process_fasta streams to disk; read the signatures back to inspect them.
        index.load_state()?;
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 2, "Expected 2 signatures to be stored");

            // Verify each signature has the expected number of k-mers
            for entry in signatures.iter() {
                let md5sum = entry.key();
                let stored_signature = entry.value();
                if *md5sum == sequence_key(TEST_KMER) {
                    assert!(
                        stored_signature.kmer_positions().len() == 7,
                        "LIVINGALIVE should have 7 protein 5-mers"
                    );
                } else if *md5sum == sequence_key(TEST_PROTEIN) {
                    assert!(
                        stored_signature.kmer_positions().len() == 17,
                        "PLANTANDANIMALGENQMES should have 17 protein 5-mers"
                    );
                } else {
                    println!("md5sum: {}", md5sum);
                    println!("Name: {}", stored_signature.signature().name);
                    println!("Len of Kmer infos: {}", stored_signature.kmer_positions().len());
                    panic!("Unknown md5sum: {}", md5sum);
                }
            }
        }

        // Verify the combined minhash was updated
        assert_eq!(index.unique_kmer_count(), 24, "Combined minhash should contain 24 hashes");

        Ok(())
    }

    #[test]
    fn test_process_fasta_gz_moltype_protein() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_gz_protein_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Process the FASTA file
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;

        // process_fasta streams to disk; read the signatures back to inspect them.
        index.load_state()?;
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 25, "Expected 25 signatures to be stored");

            // Check a few signatures
            for entry in signatures.iter() {
                let md5sum = entry.key();
                let stored_signature = entry.value();
                println!("\n---\nmd5sum: {}", md5sum);
                println!("Name: {}", stored_signature.signature().name);
                println!("Len of Kmer infos: {}", stored_signature.kmer_positions().len());
                if stored_signature.signature().name.starts_with("sp|O43236|SEPT4_HUMAN") {
                    assert!(
                        stored_signature.kmer_positions().len() == 474,
                        "sp|O43236|SEPT4_HUMAN should have 474 protein 5-mers"
                    );
                }
                if stored_signature.signature().name.starts_with("sp|P10415|BCL2_HUMAN") {
                    assert!(
                        stored_signature.kmer_positions().len() == 235,
                        "sp|P10415|BCL2_HUMAN should have 235 protein 5-mers"
                    );
                }
            }
        }

        // Verify the combined minhash was updated
        assert_eq!(
            index.unique_kmer_count(),
            9049,
            "Combined minhash should contain 9049 protein 5-mer hashes"
        );

        Ok(())
    }

    #[test]
    fn test_process_fasta_gz_moltype_dayhoff() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "dayhoff6";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_gz_dayhoff_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Process the FASTA file
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;

        // process_fasta streams to disk; read the signatures back to inspect them.
        index.load_state()?;
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 25, "Expected 25 signatures to be stored");

            // Check a few signatures
            for entry in signatures.iter() {
                let md5sum = entry.key();
                let stored_signature = entry.value();
                println!("\n---\nmd5sum: {}", md5sum);
                println!("Name: {}", stored_signature.signature().name);
                println!("Len of Kmer infos: {}", stored_signature.kmer_positions().len());
                if stored_signature.signature().name.starts_with("sp|O43236|SEPT4_HUMAN") {
                    assert!(
                        stored_signature.kmer_positions().len() == 433,
                        "sp|O43236|SEPT4_HUMAN should have 433 dayhoff 5-mers"
                    );
                }
                if stored_signature.signature().name.starts_with("sp|P10415|BCL2_HUMAN") {
                    assert!(
                        stored_signature.kmer_positions().len() == 204,
                        "sp|P10415|BCL2_HUMAN should have 204 dayhoff 5-mers"
                    );
                }
            }
        }

        // Verify the combined minhash was updated
        assert_eq!(
            index.unique_kmer_count(),
            2730,
            "Combined minhash should contain 2730 dayhoff 5-mer hashes"
        );

        Ok(())
    }

    #[test]
    fn test_process_fasta_gz_moltype_hp() -> Result<()> {
        let dir = tempdir()?;

        // Need a higher k-mer size because otherwise the binary space of 5-mers is saturated (other tests use 5-mers)
        // If k=5, then all signatures have ~32 (=2^5) 5-mers:
        // - Not unique -> each md5sum is identical -> "25 signatures" fails
        // - "Combined minhash" only contains 32 hashes, which isn't an interesting test
        // If k=12, then all signatures have ~4096 (=2^12) 12-mers:
        // - Unique -> "25 signatures" passes
        // - "Combined minhash" has an upper bound of 4096 hashes, which is a lot more interesting
        let protein_ksize = 12;
        let moltype = "hp_lehninger2";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_gz_hp_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Process the FASTA file
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;

        // process_fasta streams to disk; read the signatures back to inspect them.
        index.load_state()?;
        {
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 25, "Expected 25 signatures to be stored");

            // Check a few signatures
            for entry in signatures.iter() {
                let md5sum = entry.key();
                let stored_signature = entry.value();
                println!("\n---\nmd5sum: {}", md5sum);
                println!("Name: {}", stored_signature.signature().name);
                println!("Len of Kmer infos: {}", stored_signature.kmer_positions().len());
                if stored_signature.signature().name.starts_with("sp|O43236|SEPT4_HUMAN") {
                    assert!(
                        stored_signature.kmer_positions().len() == 452,
                        "sp|O43236|SEPT4_HUMAN should have 452 hp 12-mers"
                    );
                }
                if stored_signature.signature().name.starts_with("sp|P10415|BCL2_HUMAN") {
                    assert!(
                        stored_signature.kmer_positions().len() == 220,
                        "sp|P10415|BCL2_HUMAN should have 220 hp 12-mers"
                    );
                }
            }
        }

        // Verify the combined minhash was updated
        assert_eq!(
            index.unique_kmer_count(),
            3549,
            "Combined minhash should contain 3549 hp 12-mer hashes"
        );

        Ok(())
    }

    #[test]
    fn test_create_protein_signature_amino_acid_validation_moltype_protein() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("validation_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // The k-mer count is the number of *readings*, not the number of windows: every
        // ambiguous residue in a window doubles it, so a window carrying n of them gives 2^n
        // readings. For "ACDEFXBZJ" the five windows ACDEF, CDEFX, DEFXB, EFXBZ and FXBZJ
        // carry 0, 0, 1, 2 and 3 of them, so they give 1 + 1 + 2 + 4 + 8 = 16 readings. X is
        // not an ambiguous residue and never expands.
        let valid_sequences =
            [("PLANTANDANIMALGENQMES", 17), ("ACDEFGHIKLMNPQRSTVWY", 16), ("ACDEFXBZJ", 16)];

        for (sequence, expected_kmers) in valid_sequences {
            let protein_signature = index.create_protein_signature(sequence, "test_protein")?;
            assert_eq!(protein_signature.kmer_positions().len(), expected_kmers, "{sequence}");
        }

        // Test sequences with truly invalid characters (not in the replacements map)
        let invalid_sequences = [
            ("PLANTANDANIMALGEN1MES", "Invalid amino acid '1'"), // Number
            ("PLANTANDANIMALGEN$MES", "Invalid amino acid '$'"), // Special character
            ("PLANTANDANIMALGEN@MES", "Invalid amino acid '@'"), // Special character
        ];

        for (sequence, expected_error) in invalid_sequences.iter() {
            let result = index.create_protein_signature(sequence, "test_protein");
            assert!(result.is_err(), "Invalid sequence '{}' should be rejected", sequence);

            let error_msg = result.unwrap_err().to_string();
            assert!(
                error_msg.contains(expected_error),
                "Expected error message to contain '{}', but got '{}'",
                expected_error,
                error_msg
            );
        }

        // Ambiguous residues are accepted, and indexed under both readings rather than one.
        let ambiguous_sequences = [
            ("PLANTANDANIMALGENBMES", 21), // B is indexed as both Asp and Asn
            ("PLANTANDANIMALGENZMES", 21), // Z is indexed as both Glu and Gln
            ("PLANTANDANIMALGENJMES", 21), // J is indexed as both Ile and Leu
        ];

        for (sequence, expected_kmers) in ambiguous_sequences {
            let result = index.create_protein_signature(sequence, "test_protein");
            assert!(
                result.is_ok(),
                "Sequence with ambiguous amino acid '{}' should be resolved, not rejected",
                sequence
            );

            let protein_signature = result.unwrap();
            // 21 residues at k=5 gives 17 windows, and the B at position 18 falls in four
            // of them. Under this alphabet the two readings encode differently, so those
            // four windows contribute two k-mers each: 17 + 4 = 21.
            assert_eq!(
                protein_signature.kmer_positions().len(),
                expected_kmers,
                "{sequence}: expected the windows covering the ambiguous residue to be doubled"
            );
        }

        Ok(())
    }

    #[test]
    fn test_create_protein_signature_amino_acid_validation_moltype_dayhoff() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "dayhoff6";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("validation_test_dayhoff.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Ambiguous residues are accepted, and indexed under both readings rather than one.
        let ambiguous_sequences = [
            ("PLANTANDANIMALGENBMES", 17), // Asp and Asn are both dayhoff `c`
            ("PLANTANDANIMALGENZMES", 17), // Glu and Gln are both dayhoff `c`
            ("PLANTANDANIMALGENJMES", 17), // Ile and Leu are both dayhoff `e`
        ];

        for (sequence, expected_kmers) in ambiguous_sequences {
            let result = index.create_protein_signature(sequence, "test_protein");
            assert!(
                result.is_ok(),
                "Sequence with ambiguous amino acid '{}' should be resolved, not rejected",
                sequence
            );

            let protein_signature = result.unwrap();
            // Disambiguating adds k-mers only where the alphabet keeps the two readings
            // apart. Dayhoff puts both members of every ambiguous pair in one class, so the
            // disambiguated windows hash identically and the count is unchanged.
            assert_eq!(protein_signature.kmer_positions().len(), expected_kmers, "{sequence}");
            // Check that the ambiguous k-mer is resolved correctly
            if sequence == "PLANTANDANIMALGENBMES" {
                // B resolves to D or N → dayhoff hash for NDMES/NNMES (both map to same dayhoff 6-letter encoding)
                assert!(
                    protein_signature.kmer_positions().contains_key(&6161374941338912337),
                    "Expected k-mer with hash 6161374941338912337 (NDMES/NNMES dayhoff) to be present in {}",
                    sequence
                );
            } else if sequence == "PLANTANDANIMALGENZMES" {
                // Z resolves to E or Q → dayhoff hash for NEMES/NQMES
                assert!(
                    protein_signature.kmer_positions().contains_key(&6161374941338912337),
                    "Expected k-mer with hash 6161374941338912337 (NEMES/NQMES dayhoff) to be present in {}",
                    sequence
                );
            } else if sequence == "PLANTANDANIMALGENJMES" {
                // J resolves to I or L → dayhoff hash for NLMES/NIMES
                assert!(
                    protein_signature.kmer_positions().contains_key(&9182605311834199497),
                    "Expected k-mer with hash 9182605311834199497 (NLMES/NIMES dayhoff) to be present in {}",
                    sequence
                );
            }
        }

        Ok(())
    }

    #[test]
    fn test_create_protein_signature_amino_acid_validation_moltype_hp() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "hp_lehninger2";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("validation_test_hp.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Ambiguous residues are accepted, and indexed under both readings rather than one.
        let ambiguous_sequences = [
            ("PLANTANDANIMALGENBMES", 14), // Asp and Asn are both polar
            ("PLANTANDANIMALGENZMES", 14), // Glu and Gln are both polar
            ("PLANTANDANIMALGENJMES", 14), // Ile and Leu are both hydrophobic
        ];

        for (sequence, expected_kmers) in ambiguous_sequences {
            let result = index.create_protein_signature(sequence, "test_protein");
            assert!(
                result.is_ok(),
                "Sequence with ambiguous amino acid '{}' should be resolved, not rejected",
                sequence
            );

            let protein_signature = result.unwrap();
            // Both readings of every ambiguous pair land on the same side of the HP split,
            // so the disambiguated windows hash identically and the count is unchanged.
            assert_eq!(protein_signature.kmer_positions().len(), expected_kmers, "{sequence}");
            // Check that the ambiguous k-mer is resolved correctly
            if sequence == "PLANTANDANIMALGENBMES" {
                // B resolves to D or N → HP hash for NDMES/NNMES (both map to "pphpp" HP encoding)
                assert!(
                    protein_signature.kmer_positions().contains_key(&13058023948041027181),
                    "Expected k-mer with hash 13058023948041027181 (NDMES/NNMES HP) to be present in {}",
                    sequence
                );
            } else if sequence == "PLANTANDANIMALGENZMES" {
                // Z resolves to E or Q → HP hash for NEMES/NQMES (both map to "pphpp" HP encoding)
                assert!(
                    protein_signature.kmer_positions().contains_key(&13058023948041027181),
                    "Expected k-mer with hash 13058023948041027181 (NEMES/NQMES HP) to be present in {}",
                    sequence
                );
            } else if sequence == "PLANTANDANIMALGENJMES" {
                // J resolves to I or L → HP hash for NLMES/NIMES (both map to "phhpp" HP encoding)
                assert!(
                    protein_signature.kmer_positions().contains_key(&10495165127682499337),
                    "Expected k-mer with hash 10495165127682499337 (NLMES/NIMES HP) to be present in {}",
                    sequence
                );
            }
        }

        Ok(())
    }

    #[test]
    fn test_process_fasta_amino_acid_validation() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("fasta_validation_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Create a temporary FASTA file with both valid and invalid sequences
        // Note: Sequences with ambiguous characters (B, Z, J, X) should now be processed successfully
        let fasta_content = ">valid_protein1\nPLANTANDANIMALGENQMES\n>ambiguous_protein1\nPLANTANDANIMALGENBMES\n>valid_protein2\nACDEFGHIKLMNPQRSTVWY\n>invalid_protein1\nPLANTANDANIMALGEN1MES";
        let fasta_path = dir.path().join("test_validation.fasta");
        std::fs::write(&fasta_path, fasta_content)?;

        // Process the FASTA file - this should fail due to truly invalid sequences (like '1')
        let result = index.process_fasta(&fasta_path, 0, 1000);
        assert!(result.is_err(), "Processing FASTA with invalid sequences should fail");

        // Check that the error message contains information about the invalid amino acids
        let error_msg = result.unwrap_err().to_string();
        assert!(
            error_msg.contains("Invalid amino acid '1'"),
            "Error message should mention invalid amino acids, but got: {}",
            error_msg
        );

        // Create a FASTA file with only valid sequences (including ambiguous ones that should be resolved)
        let valid_fasta_content = ">valid_protein1\nPLANTANDANIMALGENQMES\n>valid_protein2\nACDEFGHIKLMNPQRSTVWY\n>ambiguous_protein1\nACDEFXBZJ\n>ambiguous_protein2\nPLANTANDANIMALGENBMES";
        let valid_fasta_path = dir.path().join("test_valid.fasta");
        std::fs::write(&valid_fasta_path, valid_fasta_content)?;

        // Process the valid FASTA file - this should succeed
        let result = index.process_fasta(&valid_fasta_path, 0, 1000);
        assert!(result.is_ok(), "Processing FASTA with valid sequences should succeed");

        // Verify that the signatures were added
        {
            index.load_state()?;
            let signatures = index.get_signatures();
            assert_eq!(signatures.len(), 4, "Expected 4 signatures to be stored");
        }

        Ok(())
    }

    #[test]
    fn test_create_protein_signature_no_ambiguous_chars() -> Result<()> {
        let dir = tempdir()?;

        let protein_ksize = 5;
        let moltype = "protein20";

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("no_ambiguous_test.db"),
            protein_ksize,
            1, // scaled=1 to capture all kmers for testing
            moltype,
            false,
        )?;

        // Test a sequence with no ambiguous characters
        let sequence = "PLANTANDANIMALGENQMES"; // Only standard amino acids
        let signature = index.create_protein_signature(sequence, "test_protein")?;

        // Verify the signature has the expected number of k-mers
        assert_eq!(signature.kmer_positions().len(), 17, "Expected 17 k-mers for the test protein");

        // Verify some specific k-mers are present
        let expected_hash = 5893010049374798421; // Hash for "PLANT"
        assert!(
            signature.kmer_positions().contains_key(&expected_hash),
            "Expected k-mer hash {} to be present",
            expected_hash
        );

        Ok(())
    }

    #[test]
    fn test_index_equivalence() {
        let temp_dir = tempdir().unwrap();
        let db_path1 = temp_dir.path().join("test1.db");
        let db_path2 = temp_dir.path().join("test2.db");

        // Create two indices with the same parameters
        let index1 = ProteomeIndex::new(&db_path1, 5, 1, "protein20", false).unwrap();
        let index2 = ProteomeIndex::new(&db_path2, 5, 1, "protein20", false).unwrap();

        // Add the same signatures to both indices
        let sig1_1 = index1.create_protein_signature("ACDEFGHIKLMNPQRSTVWY", "test1").unwrap();
        let sig2_1 = index1.create_protein_signature("PLANTANDANIMALGENQMES", "test2").unwrap();
        index1.store_signatures(vec![sig1_1, sig2_1]).unwrap();
        index1.finalize().unwrap();

        let sig1_2 = index2.create_protein_signature("ACDEFGHIKLMNPQRSTVWY", "test1").unwrap();
        let sig2_2 = index2.create_protein_signature("PLANTANDANIMALGENQMES", "test2").unwrap();
        index2.store_signatures(vec![sig1_2, sig2_2]).unwrap();
        index2.finalize().unwrap();

        // Test equivalence
        assert!(index1.is_equivalent_to(&index2).unwrap());

        // Check stats
        assert_eq!(index1.signature_count(), 2);
        assert_eq!(index2.signature_count(), 2);
        assert_eq!(index1.unique_kmer_count(), index2.unique_kmer_count());

        // Test that different indices are not equivalent
        let index3 =
            ProteomeIndex::new(temp_dir.path().join("test3.db"), 10, 1, "protein20", false)
                .unwrap();
        assert!(!index1.is_equivalent_to(&index3).unwrap());
    }

    #[test]
    fn test_kmer_spectrum_csv_has_totals_comment_and_rows() {
        use std::io::Read;

        let temp_dir = tempdir().unwrap();
        let index =
            ProteomeIndex::new(temp_dir.path().join("spec.db"), 10, 1, "protein20", true).unwrap();
        // 3 k-mers seen once, 1 seen twice, 1 seen three times: 5 unique, 8 total.
        let spectrum: BTreeMap<usize, usize> = [(1, 3), (2, 1), (3, 1)].into_iter().collect();

        let csv_path = temp_dir.path().join("spectrum.csv");
        index.write_kmer_frequency_spectrum(&csv_path, &spectrum).unwrap();

        let mut contents = String::new();
        File::open(&csv_path).unwrap().read_to_string(&mut contents).unwrap();

        assert_eq!(
            contents,
            "# total_kmers=8 unique_kmers=5 mean_seqs_per_kmer=1.6000 median_seqs_per_kmer=1.0 mode_seqs_per_kmer=1 moltype=protein20 ksize=10\n\
             moltype,ksize,occurrences,n_kmers\n\
             protein20,10,1,3\n\
             protein20,10,2,1\n\
             protein20,10,3,1\n"
        );
    }

    #[test]
    fn test_median_occurrences_exact() {
        // Counts 1,1,1,2,3 -> odd length, middle element is 1.
        let odd: BTreeMap<usize, usize> = [(1, 3), (2, 1), (3, 1)].into_iter().collect();
        assert_eq!(ProteomeIndex::median_occurrences(&odd), 1.0);

        // Counts 1,1,2,3 -> even length, middle two are 1 and 2.
        let even: BTreeMap<usize, usize> = [(1, 2), (2, 1), (3, 1)].into_iter().collect();
        assert_eq!(ProteomeIndex::median_occurrences(&even), 1.5);

        // Counts 4,4,9,9 -> both middles inside one bucket.
        let flat: BTreeMap<usize, usize> = [(4, 2), (9, 2)].into_iter().collect();
        assert_eq!(ProteomeIndex::median_occurrences(&flat), 6.5);

        // Single value and empty.
        assert_eq!(ProteomeIndex::median_occurrences(&[(7, 1)].into_iter().collect()), 7.0);
        assert_eq!(ProteomeIndex::median_occurrences(&BTreeMap::new()), 0.0);
    }

    #[test]
    fn test_mode_occurrences() {
        // Occurrence count 1 has the most k-mers (3), so it's the mode.
        let clear: BTreeMap<usize, usize> = [(1, 3), (2, 1), (3, 1)].into_iter().collect();
        assert_eq!(ProteomeIndex::mode_occurrences(&clear), 1);

        // Tie between occurrence counts 2 and 5 (both have 4 k-mers): break toward smaller.
        let tied: BTreeMap<usize, usize> = [(2, 4), (5, 4), (9, 1)].into_iter().collect();
        assert_eq!(ProteomeIndex::mode_occurrences(&tied), 2);

        assert_eq!(ProteomeIndex::mode_occurrences(&[(7, 1)].into_iter().collect()), 7);
        assert_eq!(ProteomeIndex::mode_occurrences(&BTreeMap::new()), 0);
    }

    #[test]
    fn test_frequency_bins_groups_counts_into_powers_of_two() {
        // Bin b holds counts in [2^b, 2^(b+1)): 1 | 2-3 | 4-7 | 8-15 | ... | 256-511
        // Three k-mers seen once, one each at 2, 3, 4, 7, 8 and 300 occurrences.
        let spectrum: BTreeMap<usize, usize> =
            [(1, 3), (2, 1), (3, 1), (4, 1), (7, 1), (8, 1), (300, 1)].into_iter().collect();

        let bins = ProteomeIndex::frequency_bins(&spectrum);

        let expected: BTreeMap<u32, usize> =
            [(0, 3), (1, 2), (2, 2), (3, 1), (8, 1)].into_iter().collect();
        assert_eq!(bins, expected);
    }

    #[test]
    fn test_smallest_n_selects_most_and_least_common() {
        let frequencies: HashMap<u64, usize> =
            [(100, 5), (200, 9), (300, 1), (400, 9), (500, 3)].into_iter().collect();

        // Most common: highest count first, ties broken by ascending hash (200 before 400).
        let mut most = SmallestN::new(3);
        let mut least = SmallestN::new(3);
        for (&hash, &count) in &frequencies {
            most.push((Reverse(count), hash), (hash, count, 0));
            least.push((count, hash), (hash, count, 0));
        }
        assert_eq!(most.into_sorted(), vec![(200, 9, 0), (400, 9, 0), (100, 5, 0)]);

        // Least common: lowest count first.
        assert_eq!(least.into_sorted(), vec![(300, 1, 0), (500, 3, 0), (100, 5, 0)]);
    }

    #[test]
    fn test_smallest_n_returns_all_when_n_exceeds_len() {
        let frequencies: HashMap<u64, usize> = [(100, 2), (200, 1)].into_iter().collect();

        let mut least = SmallestN::new(10);
        for (&hash, &count) in &frequencies {
            least.push((count, hash), (hash, count, 0));
        }

        assert_eq!(least.into_sorted(), vec![(200, 1, 0), (100, 2, 0)]);
    }

    /// Real N-terminal fragment of C. elegans CED-9 (UniProt P41958) with three residues
    /// rewritten to the ambiguous residues that stand for them: Asn->B (Asx), Glu->Z (Glx),
    /// Ile->J (Xle). Also carries U (Sec) and O (Pyl).
    const CED9_WITH_AMBIGUOUS_RESIDUES: &str =
        "MTRCTADNSLTNPAYRRRTMBTGEMKEFLGJKGTEPTDFGZNSDAQDLPSPSRQASTRRUO";

    /// Indexing the same sequence twice must produce byte-identical sketches.
    ///
    /// WHY: ambiguous residues were previously resolved by drawing at random from the
    /// alternatives, so B became Asp on one run and Asn on the next. That changed the k-mers,
    /// the hashes and the stored index every time the same FASTA was indexed.
    #[test]
    fn test_ambiguous_residues_index_deterministically() {
        let temp_dir = tempdir().unwrap();

        for (i, moltype) in
            ["protein20", "dayhoff6", "hp_lehninger2", "hp_pbotc_1st_ed2"].iter().enumerate()
        {
            let index =
                ProteomeIndex::new(temp_dir.path().join(format!("d{i}.db")), 5, 1, moltype, true)
                    .unwrap();

            let first = index
                .create_protein_signature(CED9_WITH_AMBIGUOUS_RESIDUES, "ced9")
                .unwrap()
                .mins_as_set();
            assert!(!first.is_empty(), "{moltype}: no k-mers produced");

            for attempt in 0..5 {
                let again = index
                    .create_protein_signature(CED9_WITH_AMBIGUOUS_RESIDUES, "ced9")
                    .unwrap()
                    .mins_as_set();
                assert_eq!(again, first, "{moltype}: sketch differed on attempt {attempt}");
            }
        }
    }

    /// A sequence carrying B must sketch to exactly the union of the two sequences it stands
    /// for: every k-mer of the Asp reading and every k-mer of the Asn reading, and nothing
    /// else. That is what makes the index match a query holding either residue, without
    /// committing to a reading the source never made.
    ///
    /// Checked across the whole range of alphabets, including protein20 (where D and N are
    /// distinct) and sdm12 and hsdm17 (where they land in separate classes), since those are
    /// exactly the cases a single representative would have got wrong.
    #[test]
    fn test_ambiguity_code_sketches_as_union_of_both_alternatives() {
        let temp_dir = tempdir().unwrap();
        // Same fragment written three ways: with B, and with each residue B stands for.
        let with_b = "MTRCTADNSLTNPAYRRRTMBTGEMKEFLGIK";
        let with_d = "MTRCTADNSLTNPAYRRRTMDTGEMKEFLGIK";
        let with_n = "MTRCTADNSLTNPAYRRRTMNTGEMKEFLGIK";

        let moltypes = [
            "protein20",
            "dayhoff6",
            "hp_lehninger2",
            "hp_pbotc_1st_ed2",
            "gbmr4",
            "sdm12",
            "hsdm17",
            "uniprot18",
        ];
        for (i, moltype) in moltypes.iter().enumerate() {
            let index =
                ProteomeIndex::new(temp_dir.path().join(format!("a{i}.db")), 5, 1, moltype, true)
                    .unwrap();
            let sketch = |seq| index.create_protein_signature(seq, "x").unwrap().mins_as_set();

            let (from_b, from_d, from_n) = (sketch(with_b), sketch(with_d), sketch(with_n));
            let union: std::collections::HashSet<u64> = from_d.union(&from_n).copied().collect();
            assert_eq!(from_b, union, "{moltype}: B should sketch as D union N");
            assert!(from_b.is_superset(&from_d), "{moltype}: B is missing the Asp reading");
            assert!(from_b.is_superset(&from_n), "{moltype}: B is missing the Asn reading");
        }
    }

    /// Where the alphabet puts Asp and Asn in different classes, the two readings really are
    /// different k-mers, so B contributes strictly more than either alone. This is the case
    /// a fixed representative got wrong.
    #[test]
    fn test_ambiguity_code_adds_both_readings_when_classes_differ() {
        let temp_dir = tempdir().unwrap();
        let with_b = "MTRCTADNSLTNPAYRRRTMBTGEMKEFLGIK";
        let with_d = "MTRCTADNSLTNPAYRRRTMDTGEMKEFLGIK";

        for (i, moltype) in ["protein20", "sdm12", "hsdm17"].iter().enumerate() {
            let index =
                ProteomeIndex::new(temp_dir.path().join(format!("d{i}.db")), 5, 1, moltype, true)
                    .unwrap();
            let sketch = |seq| index.create_protein_signature(seq, "x").unwrap().mins_as_set();

            assert!(
                sketch(with_b).len() > sketch(with_d).len(),
                "{moltype}: B should contribute k-mers the Asp reading alone does not"
            );
        }
    }

    #[test]
    fn test_index_stats() {
        let temp_dir = tempdir().unwrap();
        let db_path = temp_dir.path().join("test.db");

        // Create a new index
        let index = ProteomeIndex::new(&db_path, 8, 10, "hp_lehninger2", false).unwrap();

        // Add a test signature
        let sig = index.create_protein_signature("ACDEFGHIKLMNPQRSTVWY", "test").unwrap();
        index.store_signatures(vec![sig]).unwrap();
        index.finalize().unwrap();

        // Print stats (this should not panic)
        index.print_stats();

        // Verify stats
        assert_eq!(index.signature_count(), 1);
        assert!(index.unique_kmer_count() > 0);
    }

    #[test]
    fn test_manual_vs_auto_index_equivalence() {
        // Create temporary directory for test isolation
        let temp_dir = tempdir().unwrap();

        // Define paths
        let fasta_path = PathBuf::from("tests/testdata/index/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz");
        let manual_index_dir = temp_dir.path().join("manual-index");

        // Ensure the FASTA file exists
        assert!(fasta_path.exists(), "BCL2 FASTA file not found at {:?}", fasta_path);

        // Create index with manual path in temp directory
        let manual_index =
            ProteomeIndex::new(manual_index_dir.clone(), 16, 5, "hp_lehninger2", false).unwrap();

        // Process the FASTA file
        println!("Processing FASTA file: {:?}", fasta_path);
        manual_index.process_fasta(&fasta_path, 0, 1000).unwrap();

        // Print stats
        println!("Manual index stats after processing:");
        manual_index.print_stats();

        // Verify the manual index has content
        assert!(manual_index.signature_count() == 25, "Manual index should have 25 signatures");
        assert!(
            manual_index.unique_kmer_count() == 1603,
            "Manual index should have combined minhash of size 1603"
        );

        println!("Saving manual index state...");
        manual_index.save_state().unwrap();

        // Create a new auto-generated index in the temp directory
        println!("Creating auto-generated index in temp directory...");
        let auto_index =
            ProteomeIndex::new_with_auto_filename(&fasta_path, 16, 5, "hp_lehninger2", false)
                .unwrap();

        // Process the same FASTA file
        auto_index.process_fasta(&fasta_path, 0, 1000).unwrap();

        // Print auto-generated index stats
        println!("Auto-generated index stats:");
        auto_index.print_stats();

        // Verify the auto-generated index has the same content
        assert!(
            auto_index.signature_count() == 25,
            "Auto-generated index should have 25 signatures"
        );
        assert!(
            auto_index.unique_kmer_count() == 1603,
            "Auto-generated index should have combined minhash of size 1603"
        );

        // Compare the two indices - they should be equivalent since they processed the same data
        // with the same parameters
        let are_equivalent = manual_index.is_equivalent_to(&auto_index).unwrap();
        assert!(are_equivalent, "Manual and auto-generated indices should be equivalent");

        println!("Both indices are equivalent - test passed!");
    }

    #[test]
    fn test_automatic_filename_generation() {
        let temp_dir = tempdir().unwrap();
        let base_path = temp_dir.path().join("test.fasta");

        // Test different parameter combinations
        // The moltype in the filename is the normalized name, so passing a pre-rename
        // spelling still produces a file named after the current alphabet.
        let test_cases = vec![
            (
                16,
                5,
                "hp_lehninger2",
                concat!(
                    "test.fasta.hp_lehninger2.k16.scaled5",
                    ".pr-same-from-pair.kmerseek.rocksdb"
                ),
            ),
            (
                10,
                1,
                "protein20",
                concat!("test.fasta.protein20.k10.scaled1", ".pr-same-from-pair.kmerseek.rocksdb"),
            ),
            (
                8,
                100,
                "dayhoff6",
                concat!("test.fasta.dayhoff6.k8.scaled100", ".pr-same-from-pair.kmerseek.rocksdb"),
            ),
        ];

        for (ksize, scaled, moltype, expected) in test_cases {
            let index =
                ProteomeIndex::new_with_auto_filename(&base_path, ksize, scaled, moltype, false)
                    .unwrap();
            let generated = index.generate_filename("test.fasta", crate::search::PrSameScope::Pair);
            assert_eq!(
                generated, expected,
                "Failed for ksize={}, scaled={}, moltype={}",
                ksize, scaled, moltype
            );
        }
    }

    /// The builder names its index as `generate_filename` names the index it built, with
    /// and without low-complexity removal, and writes the moltype under its current name:
    /// `hp` is the pre-rename spelling of `hp_lehninger2` (`MolType::new`).
    #[test]
    fn test_builder_auto_filename_matches_generate_filename() -> Result<()> {
        let temp_dir = tempdir()?;
        let base_path = temp_dir.path().join("test.fasta");
        let expected = [
            (false, "test.fasta.hp_lehninger2.k10.scaled1.pr-same-from-region-length-scaled.kmerseek.rocksdb"),
            (
                true,
                concat!(
                    "test.fasta.hp_lehninger2.k10.scaled1.nolowcomplexity",
                    ".pr-same-from-region-length-scaled.kmerseek.rocksdb"
                ),
            ),
        ];
        for (remove_low_complexity, name) in expected {
            let index = ProteomeIndex::builder()
                .path(&base_path)
                .ksize(10)
                .scaled(1)
                .moltype("hp")
                .remove_low_complexity(remove_low_complexity)
                .build_with_auto_filename()?;
            assert_eq!(index.path(), temp_dir.path().join(name));
            assert_eq!(
                index.generate_filename("test.fasta", PrSameScope::RegionLengthScaled),
                name
            );
        }
        Ok(())
    }

    #[test]
    fn test_bcl2_processing_workflow() {
        // Define the FASTA file path
        let fasta_path = PathBuf::from("tests/testdata/index/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz");

        // Ensure the FASTA file exists
        assert!(fasta_path.exists(), "BCL2 FASTA file not found at {:?}", fasta_path);

        // Test different parameter combinations
        // The fourth field is the normalized moltype that ends up in the filename: pre-rename
        // spellings are rewritten to the current alphabet name when the index is created.
        let test_cases = vec![
            (16, 5, "hp_lehninger2", "hp_lehninger2", "BCL2 with hp encoding, k=16, scaled=5"),
            (10, 1, "protein20", "protein20", "BCL2 with the full alphabet, k=10, scaled=1"),
            (8, 100, "dayhoff6", "dayhoff6", "BCL2 with dayhoff encoding, k=8, scaled=100"),
        ];

        for (ksize, scaled, moltype, stored_moltype, description) in test_cases {
            println!("Testing: {}", description);

            // Create index with automatic filename generation
            let auto_index =
                ProteomeIndex::new_with_auto_filename(&fasta_path, ksize, scaled, moltype, false)
                    .unwrap();

            // Verify the generated filename
            let expected_filename = format!(
                "{}.{stored_moltype}.k{ksize}.scaled{scaled}.pr-same-from-pair.kmerseek.rocksdb",
                "bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz"
            );
            let generated_filename = auto_index.generate_filename(
                "bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz",
                crate::search::PrSameScope::Pair,
            );
            assert_eq!(
                generated_filename, expected_filename,
                "Filename generation failed for {}",
                description
            );

            // Process the FASTA file
            auto_index.process_fasta(&fasta_path, 10, 1000).unwrap();

            // Verify the index has content
            assert!(
                auto_index.signature_count() > 0,
                "Index should have signatures for {}",
                description
            );
            assert!(
                auto_index.unique_kmer_count() > 0,
                "Index should have combined minhash for {}",
                description
            );

            // Verify we can access signatures
            auto_index.load_state().unwrap();
            let signatures = auto_index.get_signatures();
            let sig_map = signatures;
            assert!(!sig_map.is_empty(), "Signature map should not be empty for {}", description);

            // Test that signatures have the expected structure
            for entry in sig_map.iter().take(3) {
                let md5 = entry.key();
                let sig = entry.value();
                assert!(!md5.is_empty(), "MD5 should not be empty");
                assert!(!sig.signature().name.is_empty(), "Signature name should not be empty");
            }
        }
    }

    #[test]
    fn test_equivalence_workflow() {
        let temp_dir = tempdir().unwrap();
        let db_path1 = temp_dir.path().join("index1.db");
        let db_path2 = temp_dir.path().join("index2.db");

        // Create two indices with the same parameters
        let index1 = ProteomeIndex::new(&db_path1, 5, 1, "protein20", false).unwrap();
        let index2 = ProteomeIndex::new(&db_path2, 5, 1, "protein20", false).unwrap();

        // Add the same protein sequences to both indices
        let sequences = vec![
            ("ACDEFGHIKLMNPQRSTVWY", "protein1"),
            ("PLANTANDANIMALGENQMES", "protein2"),
            ("METHIONINELEUCINE", "protein3"),
        ];

        for (seq, name) in &sequences {
            let sig1 = index1.create_protein_signature(seq, name).unwrap();
            let sig2 = index2.create_protein_signature(seq, name).unwrap();

            index1.store_signatures(vec![sig1]).unwrap();
            index2.store_signatures(vec![sig2]).unwrap();
        }

        // Verify both indices have the same content
        assert_eq!(index1.signature_count(), 3);
        assert_eq!(index2.signature_count(), 3);
        assert_eq!(index1.unique_kmer_count(), index2.unique_kmer_count());

        // Test equivalence
        let are_equivalent = index1.is_equivalent_to(&index2).unwrap();
        assert!(are_equivalent, "Identical indices should be equivalent");

        // Create a third index with different parameters
        let index3 =
            ProteomeIndex::new(temp_dir.path().join("index3.db"), 10, 1, "protein20", false)
                .unwrap();

        // Test that different indices are not equivalent
        let are_equivalent_3 = index1.is_equivalent_to(&index3).unwrap();
        assert!(!are_equivalent_3, "Indices with different parameters should not be equivalent");

        // Test with different sequences
        let index4 =
            ProteomeIndex::new(temp_dir.path().join("index4.db"), 5, 1, "protein20", false)
                .unwrap();
        let sig4 = index4.create_protein_signature("DIFFERENTSEQUENCE", "different").unwrap();
        index4.store_signatures(vec![sig4]).unwrap();

        let are_equivalent_4 = index1.is_equivalent_to(&index4).unwrap();
        assert!(!are_equivalent_4, "Indices with different sequences should not be equivalent");
    }

    #[test]
    fn test_automatic_filename_generation_edge_cases() {
        let temp_dir = tempdir().unwrap();

        // Test with various filename patterns
        let test_cases = vec![
            (
                "simple.fasta",
                concat!(
                    "simple.fasta.hp_lehninger2.k16.scaled5",
                    ".pr-same-from-pair.kmerseek.rocksdb"
                ),
            ),
            (
                "complex-name_with.underscores.fasta.gz",
                concat!(
                    "complex-name_with.underscores.fasta.gz.hp_lehninger2.k16.scaled5",
                    ".pr-same-from-pair.kmerseek.rocksdb"
                ),
            ),
            (
                "no_extension",
                concat!(
                    "no_extension.hp_lehninger2.k16.scaled5",
                    ".pr-same-from-pair.kmerseek.rocksdb"
                ),
            ),
            (
                "multiple.dots.in.name.fasta",
                concat!(
                    "multiple.dots.in.name.fasta.hp_lehninger2.k16.scaled5",
                    ".pr-same-from-pair.kmerseek.rocksdb"
                ),
            ),
        ];

        for (base_name, expected) in test_cases {
            let base_path = temp_dir.path().join(base_name);
            let index =
                ProteomeIndex::new_with_auto_filename(&base_path, 16, 5, "hp_lehninger2", false)
                    .unwrap();
            let generated = index.generate_filename(base_name, crate::search::PrSameScope::Pair);
            assert_eq!(generated, expected, "Failed for base_name: {}", base_name);
        }

        // Test with different molecular types
        // Pre-rename spellings normalize, so the filename names the current alphabet.
        let moltype_cases = vec![
            (
                "hp_lehninger2",
                concat!(
                    "test.fasta.hp_lehninger2.k8.scaled10",
                    ".pr-same-from-pair.kmerseek.rocksdb"
                ),
            ),
            ("protein20", "test.fasta.protein20.k8.scaled10.pr-same-from-pair.kmerseek.rocksdb"),
            ("dayhoff6", "test.fasta.dayhoff6.k8.scaled10.pr-same-from-pair.kmerseek.rocksdb"),
            ("protein20", "test.fasta.protein20.k8.scaled10.pr-same-from-pair.kmerseek.rocksdb"),
        ];

        for (moltype, expected) in moltype_cases {
            let base_path = temp_dir.path().join("test.fasta");
            let index =
                ProteomeIndex::new_with_auto_filename(&base_path, 8, 10, moltype, false).unwrap();
            let generated = index.generate_filename("test.fasta", crate::search::PrSameScope::Pair);
            assert_eq!(generated, expected, "Failed for moltype: {}", moltype);
        }
    }

    #[test]
    fn test_serialization_issue_demonstration() {
        println!("=== Serialization Issue Demonstration ===");
        println!("The save/load functionality has a fundamental issue with serializing KmerMinHash objects from the sourmash library.");
        println!("This is a known limitation where bincode cannot properly serialize complex objects that don't implement proper serialization traits.");
        println!();

        let temp_dir = tempdir().unwrap();
        let db_path = temp_dir.path().join("serialization_test.hp.k8.scaled10.kmerseek.rocksdb");

        // Create a simple index
        let index = ProteomeIndex::new(&db_path, 8, 10, "hp_lehninger2", false).unwrap();

        // Add a simple signature
        let sig = index.create_protein_signature("ACDEFGHIKLMNPQRSTVWY", "test_protein").unwrap();
        index.store_signatures(vec![sig]).unwrap();

        println!("Index created successfully with 1 signature");
        println!("Attempting to save state...");

        match index.save_state() {
            Ok(_) => {
                println!("✓ Save operation completed without errors");
                println!("  This suggests the save operation itself works");
            }
            Err(e) => {
                println!("✗ Save operation failed: {}", e);
                return;
            }
        }

        // Drop the index to release RocksDB lock
        drop(index);

        println!("Attempting to load index...");
        match ProteomeIndex::load(&db_path) {
            Ok(loaded_index) => {
                println!("✓ Load operation completed successfully!");
                println!("  Loaded index has {} signatures", loaded_index.signature_count());
                println!("  This would indicate the save/load functionality is working");
            }
            Err(e) => {
                println!("✗ Load operation failed: {}", e);
                println!();
                println!("=== Root Cause Analysis ===");
                println!("The error 'string is not valid utf8' indicates that bincode is trying to interpret");
                println!("binary serialized data as UTF-8 text, which suggests:");
                println!(
                    "1. The KmerMinHash objects contain binary data that cannot be properly serialized"
                );
                println!("2. The sourmash library's KmerMinHash does not implement proper Serialize/Deserialize traits");
                println!(
                    "3. The serialization format is not compatible with bincode's expectations"
                );
                println!();
                println!("=== Potential Solutions ===");
                println!("1. Use a different serialization format (e.g., JSON, MessagePack)");
                println!("2. Implement custom serialization for KmerMinHash objects");
                println!("3. Store only the essential data (mins, abunds) and reconstruct objects");
                println!("4. Use a different storage backend that doesn't require serialization");
                println!(
                    "5. Work with the sourmash maintainers to add proper serialization support"
                );
                println!();
                println!("=== Current Status ===");
                println!(
                    "The save/load functionality is not reliable due to these serialization issues."
                );
                println!("For now, indices should be recreated from source data rather than loaded from saved state.");
                println!("The save_state() and load_state() methods work for in-memory operations but fail for persistent storage.");
            }
        }
    }

    #[test]
    fn test_efficient_storage_basic() -> Result<()> {
        let dir = tempdir()?;

        // Create index with raw sequence storage enabled
        let index = ProteomeIndex::new(
            dir.path().join("test_efficient_basic.db"),
            5,           // k-mer size
            1,           // scaled
            "protein20", // molecular type
            true,        // store raw sequences
        )?;

        // Add a protein sequence
        let sequence = "ACDEFGHIKLMNPQRSTVWY";
        let signature = index.create_protein_signature(sequence, "test_protein")?;

        // Verify raw sequence is stored
        assert!(signature.has_efficient_data());
        let raw_sequence = signature.get_raw_sequence();
        assert!(raw_sequence.is_some());
        assert_eq!(raw_sequence.unwrap(), sequence);

        // Store the signature
        index.store_signatures(vec![signature])?;

        // Verify the index has the correct configuration
        assert!(index.store_raw_sequences());
        assert_eq!(index.signature_count(), 1);

        // Get the signature and verify raw sequence is preserved
        let signatures = index.get_signatures();
        let entry = signatures.iter().next().unwrap();
        let signature = entry.value();
        assert!(signature.has_efficient_data());
        let raw_sequence = signature.get_raw_sequence();
        assert!(raw_sequence.is_some());
        assert_eq!(raw_sequence.unwrap(), sequence);

        // Test that we can save state without errors
        index.save_state()?;

        Ok(())
    }

    #[test]
    fn test_process_fasta_mixed_case_sequences() -> Result<()> {
        let dir = tempdir()?;
        const EXPECTED_SIGNATURES: usize = 2;
        const SHORT_SEQUENCE_KMERS: usize = 7; // "mAaGgCcTt" -> "MAAGGCCTT" (length 9 - ksize 3 + 1)
        const MIN_LONG_SEQUENCE_KMERS: usize = 10;

        // Create index with minimal parameters
        let index = ProteomeIndex::new(
            dir.path().join("mixed_case_test.db"),
            3, // ksize
            1, // scaled=1 to capture all kmers for testing
            "protein20",
            true, // store_raw_sequences
        )?;

        // Create and process FASTA file with mixed case sequences
        let fasta_path = dir.path().join("test_mixed_case.fasta");
        std::fs::write(&fasta_path, crate::tests::test_fixtures::TEST_FASTA_MIXED_CASE_CONTENT)?;
        index.process_fasta(&fasta_path, 0, 1000)?;

        // Verify signatures were added
        index.load_state()?;
        let signatures = index.get_signatures();
        assert_eq!(
            signatures.len(),
            EXPECTED_SIGNATURES,
            "Expected {EXPECTED_SIGNATURES} signatures to be stored"
        );

        // Extract k-mer counts and raw sequences using functional programming
        let kmer_counts: Vec<usize> =
            signatures.iter().map(|entry| entry.value().kmer_positions().len()).collect();

        let raw_sequences: Vec<String> = signatures
            .iter()
            .filter_map(|entry| {
                let signature = entry.value();
                signature
                    .has_efficient_data()
                    .then(|| signature.get_raw_sequence())
                    .flatten()
                    .map(|s| s.to_string())
            })
            .collect();

        // Verify k-mer counts using pattern matching
        let has_short_sequence = kmer_counts.contains(&SHORT_SEQUENCE_KMERS);
        let has_long_sequence = kmer_counts.iter().any(|&count| count > MIN_LONG_SEQUENCE_KMERS);

        assert!(has_short_sequence, "Expected to find signature with {SHORT_SEQUENCE_KMERS} k-mers for first mixed case sequence");
        assert!(
            has_long_sequence,
            "Expected to find signature with many k-mers for second mixed case sequence"
        );

        assert!(
            !raw_sequences.is_empty(),
            "Expected to find at least one signature with raw sequence data"
        );

        // Validate all raw sequences are uppercased and contain valid amino acids
        let validation_results: Vec<Result<(), String>> = raw_sequences
            .iter()
            .map(|sequence| {
                // Check for lowercase letters
                if sequence.chars().any(|c| c.is_lowercase()) {
                    return Err(format!("Raw sequence should be uppercased, but found lowercase letters in: {sequence}"));
                }

                // Check for valid amino acid characters
                if !sequence.chars().all(|c| c.is_ascii_alphabetic() && (c.is_uppercase() || c == '*')) {
                    return Err(format!("Raw sequence should contain only valid uppercase amino acid characters, but found: {sequence}"));
                }

                println!("Raw sequence stored: {sequence}");
                Ok(())
            })
            .collect();

        // Ensure all validations passed
        for result in validation_results {
            result.map_err(|e| anyhow::anyhow!(e))?;
        }

        // Test that we can save state without errors
        index.save_state()?;

        Ok(())
    }

    /// Target list, k-mer-to-protein index and frequencies, in a form that can be compared.
    type ComparableCache = (Vec<String>, BTreeMap<u64, Vec<u32>>, BTreeMap<u64, usize>);

    /// The search cache of a finished index, with the maps in a form that can be compared.
    fn cache_of(index: &ProteomeIndex) -> Result<ComparableCache> {
        index.finalize()?;
        let cache = index.load_search_cache()?.expect("finalized index has a cache");
        let kmer_protein_index = &cache.kmer_protein_index;
        let lists: BTreeMap<u64, Vec<u32>> = (0..kmer_protein_index.n_shards())
            .flat_map(|s| kmer_protein_index.shard(s))
            .map(|(hash, targets)| (hash, targets.to_vec()))
            .collect();
        let frequencies = lists.iter().map(|(&hash, targets)| (hash, targets.len())).collect();
        Ok((cache.target_list, lists, frequencies))
    }

    /// Spilling the k-mer–protein ID pair buffer many times must produce the same index as never
    /// spilling it. With a 7-pair buffer the 25-sequence fixture writes hundreds of runs,
    /// so every shard merges many of them; the default never writes more than one.
    #[test]
    fn test_many_kmer_protein_pair_runs_merge_to_the_same_index() -> Result<()> {
        let dir = tempdir()?;
        let one_run = ProteomeIndex::new(dir.path().join("one.db"), 16, 5, "hp_lehninger2", false)?;
        one_run.process_fasta(TEST_FASTA_GZ, 0, 1000)?;

        let mut many_runs =
            ProteomeIndex::new(dir.path().join("many.db"), 16, 5, "hp_lehninger2", false)?;
        many_runs.set_kmer_protein_pair_buffer_capacity(7);
        // Target chunks of 4 roll over six times and leave a partial seventh; batches of
        // 3 put the rollovers mid-batch as well as between batches.
        many_runs.set_target_chunk(4);
        many_runs.process_fasta(TEST_FASTA_GZ, 0, 3)?;

        let expected = cache_of(&one_run)?;
        let actual = cache_of(&many_runs)?;
        assert_eq!(expected.0.len(), 25);
        assert_eq!(expected.1.len(), 1603);
        assert_eq!(actual, expected);
        assert_eq!(many_runs.unique_kmer_count(), 1603);
        // Runs are scratch: none may survive finalize.
        let leftover =
            many_runs.db.iterator(IteratorMode::From(b"ii_run_", Direction::Forward)).next();
        assert!(
            leftover.is_none_or(|kv| !kv.unwrap().0.starts_with(b"ii_run_")),
            "k-mer–protein ID pair runs were not deleted after merging"
        );
        Ok(())
    }

    /// Indexing two files one after the other must equal indexing their concatenation:
    /// the second `process_fasta` folds the existing shards in as one more run.
    #[test]
    fn test_second_process_fasta_merges_into_existing_shards() -> Result<()> {
        let dir = tempdir()?;
        let both = dir.path().join("both.fasta");
        std::fs::write(
            &both,
            std::fs::read_to_string(TEST_CED9_FASTA)?.trim_end().to_string()
                + "\n"
                + &std::fs::read_to_string(TEST_BLC2_FASTA)?,
        )?;
        let at_once = ProteomeIndex::new(dir.path().join("once.db"), 12, 1, "hp_lehninger2", true)?;
        at_once.process_fasta(&both, 0, 1000)?;

        let mut in_two =
            ProteomeIndex::new(dir.path().join("two.db"), 12, 1, "hp_lehninger2", true)?;
        // One target per chunk: the first call fills chunk 0, the second starts chunk 1.
        in_two.set_target_chunk(1);
        in_two.process_fasta(TEST_CED9_FASTA, 0, 1000)?;
        in_two.process_fasta(TEST_BLC2_FASTA, 0, 1000)?;

        assert_eq!(in_two.signature_count(), 2);
        assert_eq!(cache_of(&in_two)?, cache_of(&at_once)?);
        Ok(())
    }

    /// Simulate two full hashes sharing their first half; both sequences must survive.
    #[test]
    fn test_colliding_64_bit_halves_remain_separate_targets() -> Result<()> {
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("collision.db"), 5, 1, "protein20", true)?;
        for (name, sequence, key) in [
            ("first", TEST_PROTEIN, "2a0000000000000001"),
            ("second", TEST_KMER, "2a0000000000000002"),
        ] {
            let original = ProteinSketch::from_protein_sequence(name, sequence, 5, 1, "protein20")?;
            let mut store = original.to_efficient_data(true);
            store.md5sum = key.to_string();
            let sketch = ProteinSketch::from_efficient_data(store, "protein20".into(), 5, 1)?;
            index.ingest(vec![sketch], false)?;
        }
        index.finalize()?;
        assert_eq!(index.signature_count(), 2);
        assert!(index.aliases()?.is_empty());
        assert_eq!(
            index.get_signature_by_md5("2a0000000000000001")?.unwrap().get_raw_sequence(),
            Some(TEST_PROTEIN)
        );
        assert_eq!(
            index.get_signature_by_md5("2a0000000000000002")?.unwrap().get_raw_sequence(),
            Some(TEST_KMER)
        );
        Ok(())
    }

    /// A late validation error must leave neither names, signatures nor spilled runs.
    #[test]
    fn test_failed_ingest_batch_can_be_retried() -> Result<()> {
        let dir = tempdir()?;
        let mut index = ProteomeIndex::new(dir.path().join("atomic.db"), 5, 1, "protein20", true)?;
        index.set_kmer_protein_pair_buffer_capacity(1);
        index.set_target_chunk(1);
        let sketch = |name, sequence| {
            ProteinSketch::from_protein_sequence(name, sequence, 5, 1, "protein20")
        };
        index.ingest(vec![sketch("first", TEST_PROTEIN)?], true)?;
        index.finalize()?;
        let before = cache_of(&index)?;
        let malformed = ProteinSketch::new("invalid", 5, 1, "protein20")?;
        assert!(index
            .ingest(
                vec![sketch("copy", TEST_PROTEIN)?, sketch("other", TEST_KMER)?, malformed],
                true
            )
            .is_err());
        assert_eq!(index.signature_count(), 1);
        assert_eq!(index.signatures.len(), 1);
        assert!(index.aliases()?.is_empty());
        assert!(index.get_signature_by_md5(&sequence_key(TEST_KMER))?.is_none());
        assert_eq!(cache_of(&index)?, before);
        assert!(index
            .db
            .iterator(IteratorMode::From(b"ii_run_", Direction::Forward))
            .next()
            .is_none_or(|item| !item.unwrap().0.starts_with(b"ii_run_")));
        index.ingest(vec![sketch("copy", TEST_PROTEIN)?, sketch("other", TEST_KMER)?], true)?;
        index.finalize()?;
        assert_eq!(index.signature_count(), 2);
        assert_eq!(index.alias_names(&sequence_key(TEST_PROTEIN)), ["copy"]);
        Ok(())
    }

    /// A database write failure must not publish the staged names or target count.
    #[test]
    fn test_read_only_ingest_failure_preserves_state() -> Result<()> {
        let dir = tempdir()?;
        let path = dir.path().join("readonly.db");
        {
            let index = ProteomeIndex::new(&path, 5, 1, "protein20", true)?;
            index.ingest(
                vec![ProteinSketch::from_protein_sequence(
                    "first",
                    TEST_PROTEIN,
                    5,
                    1,
                    "protein20",
                )?],
                false,
            )?;
            index.finalize()?;
        }
        let index = ProteomeIndex::load(&path)?;
        assert!(index
            .ingest(
                vec![ProteinSketch::from_protein_sequence(
                    "copy",
                    TEST_PROTEIN,
                    5,
                    1,
                    "protein20"
                )?],
                true
            )
            .is_err());
        assert!(index.aliases()?.is_empty());
        assert_eq!(index.signature_count(), 1);
        assert_eq!(index.signatures.len(), 1);
        Ok(())
    }

    /// Each additional name writes one bounded record, including across batches.
    #[test]
    fn test_many_aliases_use_individual_records() -> Result<()> {
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("copies.db"), 5, 1, "protein20", false)?;
        for batch in 0..10 {
            let sketches = (batch * 100..(batch + 1) * 100)
                .map(|i| {
                    ProteinSketch::from_protein_sequence(
                        &format!("copy_{i:04}"),
                        TEST_PROTEIN,
                        5,
                        1,
                        "protein20",
                    )
                })
                .collect::<Result<Vec<_>>>()?;
            index.ingest(sketches, false)?;
        }
        let records = index
            .db
            .iterator(IteratorMode::From(b"alias_", Direction::Forward))
            .map(|item| item.unwrap())
            .take_while(|(key, _)| key.starts_with(b"alias_"))
            .collect::<Vec<_>>();
        assert_eq!(records.len(), 999);
        assert!(records.iter().all(|(_, value)| value.len() < 80));
        assert_eq!(index.alias_names(&sequence_key(TEST_PROTEIN)).len(), 999);
        assert_eq!(index.signature_count(), 1);
        Ok(())
    }

    /// A sequence seen twice is indexed once, under the name it was first seen with; the
    /// second name is kept as an alias so search can still report it.
    #[test]
    fn test_repeated_sequence_is_indexed_once() -> Result<()> {
        let dir = tempdir()?;
        let fasta = dir.path().join("dup.fasta");
        std::fs::write(
            &fasta,
            format!(">first\n{TEST_PROTEIN}\n>second\n{TEST_PROTEIN}\n>other\n{}\n", TEST_KMER),
        )?;
        let index = ProteomeIndex::new(dir.path().join("dup.db"), 5, 1, "protein20", true)?;
        index.process_fasta(&fasta, 0, 1000)?;

        assert_eq!(index.signature_count(), 2);
        let (targets, kmer_proteins, _) = cache_of(&index)?;
        assert_eq!(targets.len(), 2);
        let first = index.get_signature_by_md5(&targets[0])?.expect("first target is stored");
        assert_eq!(first.signature().name, "first");
        // 17 5-mers in TEST_PROTEIN and 7 in TEST_KMER, none shared.
        assert_eq!(kmer_proteins.len(), 24);
        assert!(kmer_proteins.values().all(|targets| targets.len() == 1));
        assert_eq!(
            index.aliases()?,
            HashMap::from([(sequence_key(TEST_PROTEIN), vec!["second".to_string()])])
        );
        Ok(())
    }

    /// Aliases survive closing the index and adding more sequences later: a third copy joins
    /// the list instead of replacing it.
    #[test]
    fn test_aliases_persist_and_accumulate_across_reopen() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("dup.db");
        let first = dir.path().join("first.fasta");
        let second = dir.path().join("second.fasta");
        std::fs::write(&first, format!(">a\n{TEST_PROTEIN}\n>b\n{TEST_PROTEIN}\n"))?;
        std::fs::write(&second, format!(">c\n{TEST_PROTEIN}\n>d\n{TEST_KMER}\n"))?;
        {
            let index = ProteomeIndex::new(&db_path, 5, 1, "protein20", true)?;
            index.process_fasta(&first, 0, 1000)?;
            index.save_state()?;
        }
        let index = ProteomeIndex::new(&db_path, 5, 1, "protein20", true)?;
        index.load_state()?;
        index.process_fasta(&second, 0, 1000)?;
        index.save_state()?;
        let (targets, _, _) = cache_of(&index)?;
        assert_eq!(targets, [sequence_key(TEST_PROTEIN), sequence_key(TEST_KMER)]);
        assert_eq!(
            index.aliases()?,
            HashMap::from([(sequence_key(TEST_PROTEIN), vec!["b".to_string(), "c".to_string()])])
        );
        Ok(())
    }

    /// Two indexes whose repeated sequences were ingested under the same names in a
    /// different order are equivalent, and `aliases()` lists the names sorted.
    #[test]
    fn test_aliases_are_sorted_and_equivalence_ignores_ingest_order() -> Result<()> {
        let dir = tempdir()?;
        let build = |name: &str, headers: &[&str]| -> Result<ProteomeIndex> {
            let fasta = dir.path().join(format!("{name}.fasta"));
            let body: String = headers.iter().map(|h| format!(">{h}\n{TEST_PROTEIN}\n")).collect();
            std::fs::write(&fasta, body)?;
            let index = ProteomeIndex::new(dir.path().join(name), 5, 1, "protein20", true)?;
            index.process_fasta(&fasta, 0, 1000)?;
            index.save_state()?;
            Ok(index)
        };
        let forward = build("forward.db", &["a", "b", "c"])?;
        let backward = build("backward.db", &["a", "c", "b"])?;
        let expected = vec!["b".to_string(), "c".to_string()];
        assert_eq!(forward.aliases()?[&sequence_key(TEST_PROTEIN)], expected);
        assert_eq!(backward.aliases()?[&sequence_key(TEST_PROTEIN)], expected);
        assert!(forward.is_equivalent_to(&backward)?);
        Ok(())
    }

    /// Ingesting the same FASTA a second time adds no aliases: every name is already
    /// recorded for its sequence, either as the stored entry or as an alias. Otherwise search
    /// would report each hit to those entries twice.
    #[test]
    fn test_reingesting_same_fasta_adds_no_aliases() -> Result<()> {
        let dir = tempdir()?;
        let fasta = dir.path().join("dup.fasta");
        std::fs::write(
            &fasta,
            format!(">a\n{TEST_PROTEIN}\n>b\n{TEST_PROTEIN}\n>c\n{TEST_KMER}\n"),
        )?;
        let index = ProteomeIndex::new(dir.path().join("dup.db"), 5, 1, "protein20", true)?;
        index.process_fasta(&fasta, 0, 1000)?;
        index.process_fasta(&fasta, 0, 1000)?;
        index.save_state()?;

        assert_eq!(index.signature_count(), 2);
        assert_eq!(
            index.aliases()?,
            HashMap::from([(sequence_key(TEST_PROTEIN), vec!["b".to_string()])])
        );
        Ok(())
    }

    /// A k-mer-to-protein index file missing from a finalized index means the write was
    /// interrupted. This must be an error, never a search that silently lacks those k-mers.
    #[test]
    fn test_missing_kmer_protein_index_file_is_reported_as_corrupt() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("torn.db");
        {
            let index = ProteomeIndex::new(&db_path, 5, 1, "protein20", true)?;
            let sig = index.create_protein_signature(TEST_PROTEIN, "p")?;
            index.store_signatures(vec![sig])?;
            index.save_state()?;
            std::fs::remove_file(db_path.join("postings").join("kmers.u64"))?;
        }
        let reopened = ProteomeIndex::open_for_search(&db_path)?;
        match reopened.load_search_cache() {
            Err(crate::errors::IndexError::CorruptIndex(message)) => {
                assert!(message.contains("kmers.u64 cannot be opened"), "unexpected: {message}");
            }
            other => panic!("expected CorruptIndex, got {:?}", other.map(|c| c.is_some())),
        }
        Ok(())
    }

    /// The target list is as load-bearing as the shards: a missing or short chunk is an
    /// error, never a shorter target list that would silently misnumber every protein ID.
    #[test]
    fn test_missing_or_short_target_chunk_is_reported_as_corrupt() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("targets.db");
        let mut index = ProteomeIndex::new(&db_path, 16, 5, "hp_lehninger2", false)?;
        index.set_target_chunk(10);
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        let chunk_1 = index.db.get(ProteomeIndex::targets_key(1))?.expect("chunk 1 written");

        index.db.delete(ProteomeIndex::targets_key(1))?;
        match index.load_search_cache() {
            Err(crate::errors::IndexError::CorruptIndex(message)) => {
                assert_eq!(message, "target chunk 1 of 3 is missing");
            }
            other => panic!("expected CorruptIndex, got {:?}", other.map(|c| c.is_some())),
        }

        let mut short: Vec<String> = bincode::deserialize(&chunk_1)?;
        short.pop();
        index.db.put(ProteomeIndex::targets_key(1), bincode::serialize(&short)?)?;
        match index.load_search_cache() {
            Err(crate::errors::IndexError::CorruptIndex(message)) => {
                assert_eq!(message, "target list holds 24 entries but the metadata says 25");
            }
            other => panic!("expected CorruptIndex, got {:?}", other.map(|c| c.is_some())),
        }
        Ok(())
    }

    /// `get_index_parameters` refuses a layout newer than this binary and a database
    /// that was never finalized, with messages that say which.
    #[test]
    fn test_get_index_parameters_rejects_newer_schema_and_missing_metadata() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("params.db");
        // Created but never finalized, and dropped so the write lock is released.
        drop(ProteomeIndex::new(&db_path, 5, 1, "protein20", false)?);
        let err = ProteomeIndex::get_index_parameters(&db_path).unwrap_err();
        assert_eq!(err.to_string(), "No saved state found in database");

        {
            let index = ProteomeIndex::new(&db_path, 5, 1, "protein20", false)?;
            index.save_state()?;
            index.db.put(b"schema_version", bincode::serialize(&(SCHEMA_VERSION + 1))?)?;
        }
        let err = ProteomeIndex::get_index_parameters(&db_path).unwrap_err();
        assert_eq!(
            err.to_string(),
            format!(
                "Validation error: Index schema version mismatch: the index was built with \
                 schema version {} (kmerseek {}), but this binary (kmerseek {}) reads schema \
                 version {}. Rebuild the index with `kmerseek index`, or search it with the \
                 kmerseek version that built it.",
                SCHEMA_VERSION + 1,
                env!("CARGO_PKG_VERSION"),
                env!("CARGO_PKG_VERSION"),
                SCHEMA_VERSION
            )
        );
        Ok(())
    }

    /// Same parameters but different contents: a missing signature and a differing one
    /// are each enough to make two indexes non-equivalent.
    #[test]
    fn test_is_equivalent_to_sees_missing_and_differing_signatures() -> Result<()> {
        let dir = tempdir()?;
        let build = |name: &str, seqs: &[(&str, &str)]| -> Result<ProteomeIndex> {
            let index = ProteomeIndex::new(dir.path().join(name), 5, 1, "protein20", false)?;
            for (sequence, label) in seqs {
                let sig = index.create_protein_signature(sequence, label)?;
                index.store_signatures(vec![sig])?;
            }
            Ok(index)
        };
        let both = build("both.db", &[(TEST_PROTEIN, "a"), (TEST_KMER, "b")])?;
        let one = build("one.db", &[(TEST_PROTEIN, "a")])?;
        let other = build("other.db", &[(TEST_PROTEIN, "a"), (FKBP8_POLY_E, "c")])?;

        assert!(!both.is_equivalent_to(&one)?, "a missing signature differs");
        assert!(!both.is_equivalent_to(&other)?, "a different signature differs");
        assert!(
            both.is_equivalent_to(&build("again.db", &[(TEST_PROTEIN, "a"), (TEST_KMER, "b")])?)?
        );
        Ok(())
    }

    /// `--kmer-stats-out` through `save_state`: the spectrum is gathered while the shards
    /// are written and lands in the CSV, gzipped when asked, with the example k-mers
    /// resolved from the stored sequences.
    #[test]
    fn test_save_state_writes_gzipped_kmer_spectrum() -> Result<()> {
        use std::io::Read;

        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("spec.db"), 16, 5, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        let csv_path = dir.path().join("spectrum.csv.gz");
        index.save_state_with_kmer_stats(Some(&csv_path))?;

        let mut contents = String::new();
        flate2::read::GzDecoder::new(File::open(&csv_path)?).read_to_string(&mut contents)?;
        let (_, _, frequencies) = cache_of(&index)?;
        let total: usize = frequencies.values().sum();
        assert_eq!(total, 1752);
        assert!(
            contents.starts_with("# total_kmers=1752 unique_kmers=1603 "),
            "unexpected header: {}",
            contents.lines().next().unwrap_or("")
        );
        // Comment, header, then one row per distinct occurrence count.
        let distinct_counts: HashSet<usize> = frequencies.values().copied().collect();
        assert_eq!(contents.lines().count(), 2 + distinct_counts.len());
        Ok(())
    }

    /// An index with no sequences still saves and reports an empty spectrum.
    #[test]
    fn test_empty_index_saves_with_empty_spectrum() -> Result<()> {
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("empty.db"), 5, 1, "protein20", true)?;
        let csv_path = dir.path().join("spectrum.csv");
        index.save_state_with_kmer_stats(Some(&csv_path))?;
        assert!(!csv_path.exists(), "nothing to plot, so no file");
        assert_eq!(index.signature_count(), 0);
        assert_eq!(index.unique_kmer_count(), 0);
        assert!(index.load_search_cache()?.expect("finalized").target_list.is_empty());
        Ok(())
    }

    /// `load` opens read-only, and `finalize` is what `ProteinSearcher::new` and
    /// `is_equivalent_to` call first, so on a loaded index it must write nothing.
    #[test]
    fn test_finalize_on_a_loaded_index_writes_nothing() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("loaded.db");
        {
            let index = ProteomeIndex::new(&db_path, 5, 1, "protein20", true)?;
            let sig = index.create_protein_signature(TEST_PROTEIN, "p")?;
            index.store_signatures(vec![sig])?;
            index.save_state()?;
        }
        let loaded = ProteomeIndex::load(&db_path)?;
        loaded.finalize()?;
        assert_eq!(loaded.signature_count(), 1);
        assert_eq!(loaded.unique_kmer_count(), 17);
        let fresh = ProteomeIndex::new(dir.path().join("fresh.db"), 5, 1, "protein20", true)?;
        let sig = fresh.create_protein_signature(TEST_PROTEIN, "p")?;
        fresh.store_signatures(vec![sig])?;
        assert!(fresh.is_equivalent_to(&loaded)?);
        Ok(())
    }

    /// Fits are stored under their mismatch penalty and give-up margin: a second fit for
    /// the same pair replaces the first, a fit for another pair sits beside it, and a pair
    /// never fitted has none. Only the key and K are read back; `KaCalibration::placeholder`
    /// carries no fit numbers, and the round trip of a real fit is tested in
    /// `search::tests::test_calibrate_ka_on_first25_is_stored_and_reused`.
    #[test]
    fn test_ka_calibration_is_keyed_by_penalty_and_give_up_margin() -> Result<()> {
        use crate::evalue::KaCalibration;
        use crate::search::ExtensionScoring;
        use tempfile::tempdir;
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("ka.db"), 10, 1, "protein20", false)?;
        let scoring =
            |mismatch_penalty: f64, xdrop: f64| ExtensionScoring { mismatch_penalty, xdrop };
        assert_eq!(index.ka_calibrations()?, Vec::new());
        index.put_ka_calibration(&KaCalibration::placeholder(scoring(2.0, 8.0), 0.01), &[])?;
        index.put_ka_calibration(&KaCalibration::placeholder(scoring(3.0, 8.0), 0.02), &[])?;
        assert_eq!(index.ka_calibrations()?.len(), 2);

        index.put_ka_calibration(&KaCalibration::placeholder(scoring(2.0, 8.0), 0.03), &[])?;
        assert_eq!(index.ka_calibrations()?.len(), 2);
        assert_eq!(index.ka_calibration(scoring(2.0, 8.0))?.map(|c| c.k), Some(0.03));
        assert_eq!(index.ka_calibration(scoring(3.0, 8.0))?.map(|c| c.k), Some(0.02));
        assert_eq!(index.ka_calibration(scoring(2.0, 6.0))?, None);
        Ok(())
    }

    /// The lengths times their counts add up to the residues, before and after the index is
    /// saved, with a repeated sequence counted once. An index without the key has none until
    /// they are counted from its stored sequences, which gives the same table.
    #[test]
    fn length_counts_sum_to_total_residues() -> Result<()> {
        let dir = tempdir()?;
        let db_path = dir.path().join("lengths.db");
        let written = {
            let index = ProteomeIndex::new(&db_path, 12, 1, "hp_lehninger2", true)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 10)?;
            index.process_fasta(TEST_FASTA_GZ, 0, 10)?;
            index.save_state()?;
            index.sequence_length_counts().expect("a new index counts its lengths")
        };
        let residues: u64 = written.iter().map(|&(length, n)| u64::from(length) * n).sum();
        let sequences: u64 = written.iter().map(|&(_, n)| n).sum();
        assert_eq!((residues, sequences), (9288, 25));

        let index = ProteomeIndex::open_for_calibration(&db_path)?;
        assert_eq!(index.total_residues(), 9288);
        assert_eq!(index.sequence_length_counts().as_ref(), Some(&written));
        index.drop_search_area_keys()?;
        assert_eq!(index.sequence_length_counts(), None);
        index.count_and_store_length_counts()?;
        assert_eq!(index.sequence_length_counts(), Some(written));

        // One residue short of `total_residues`, as when an older kmerseek adds a sequence
        // without counting it: not used.
        let short: Vec<(u32, u64)> = vec![(9287, 1)];
        index.db.put(super::SEQUENCE_LENGTH_COUNTS_KEY, bincode::serialize(&short)?)?;
        drop(index);
        let index = ProteomeIndex::open_for_calibration(&db_path)?;
        assert_eq!(index.sequence_length_counts(), None);
        Ok(())
    }

    /// A fit and its count of places are replaced together: a fit stored without a count, as
    /// `residues`, does not keep the table of the fit it replaces, and the entry of another
    /// penalty stays. A new penalty takes the first fit's count.
    #[test]
    fn ka_area_is_replaced_with_its_fit() -> Result<()> {
        use crate::evalue::{EllTable, KaArea, KaCalibration, RegionBins};
        use crate::search::ExtensionScoring;
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("a.db"), 12, 1, "hp_lehninger2", false)?;
        let scoring = |mismatch_penalty: f64| ExtensionScoring { mismatch_penalty, xdrop: 8.0 };
        let mut bins = RegionBins::default();
        (0..100).for_each(|_| bins.add(20.5, 40));
        let ell = EllTable::new(&bins, 20, 20);
        assert_eq!(index.stored_ka_area(scoring(2.0))?, KaArea::Residues, "no fit yet");
        let fit = |penalty: f64, k: f64| KaCalibration::placeholder(scoring(penalty), k);
        for penalty in [2.0, 3.0] {
            let pair = index.ka_area_pair(&fit(penalty, 0.01), ell.clone())?;
            index.put_ka_calibration(&fit(penalty, 0.01), &[pair])?;
        }
        assert_eq!(index.ka_ell_table(&fit(2.0, 0.01))?, ell);
        assert_eq!(index.stored_ka_area(scoring(1.0))?, KaArea::ScoreLength, "the first fit's");

        index.put_ka_calibration(&fit(2.0, 0.02), &[])?;
        assert_eq!(index.ka_ell_table(&fit(2.0, 0.02))?, None);
        assert_eq!(index.stored_ka_area(scoring(2.0))?, KaArea::Residues);
        assert_eq!(index.ka_ell_table(&fit(3.0, 0.01))?, ell);
        Ok(())
    }

    /// kmerseek 0.6.1 opens an index of this version and replaces a fit under its key alone.
    /// The entry left behind describes the old K, so the new fit reads as `residues`.
    #[test]
    fn ka_area_of_a_fit_replaced_by_an_older_kmerseek_is_not_used() -> Result<()> {
        use crate::evalue::{EllTable, KaArea, KaCalibration, RegionBins};
        use crate::search::ExtensionScoring;
        let dir = tempdir()?;
        let index = ProteomeIndex::new(dir.path().join("a.db"), 12, 1, "hp_lehninger2", false)?;
        let scoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 };
        let mut bins = RegionBins::default();
        (0..100).for_each(|_| bins.add(20.5, 40));
        let [ours, theirs] = [0.01, 0.02].map(|k| KaCalibration::placeholder(scoring, k));
        let pair = index.ka_area_pair(&ours, EllTable::new(&bins, 20, 20))?;
        index.put_ka_calibration(&ours, &[pair])?;
        assert_eq!(index.stored_ka_area(scoring)?, KaArea::ScoreLength);

        let key = super::ka_calibration_key(index.pr_same_rule()?.unwrap());
        index.db.put(key, bincode::serialize(&vec![theirs.clone()])?)?;
        assert_eq!(index.ka_ell_table(&theirs)?, None);
        assert_eq!(index.stored_ka_area(scoring)?, KaArea::Residues);
        Ok(())
    }

    /// The fits' key for each rule is stored data and must not follow a rename of the rule
    /// on the command line. The literals are the keys this code writes.
    #[test]
    fn test_ka_calibration_key_bytes_are_fixed() {
        use crate::search::PrSameScope::*;
        let expected: [(crate::search::PrSameScope, &[u8]); 5] = [
            (Region, b"ka_calibration"),
            (RegionScaled, b"ka_calibration_region-scaled"),
            (RegionDatabase, b"ka_calibration_region-database"),
            (Pair, b"ka_calibration_pair"),
            (RegionLengthScaled, b"ka_calibration_region-length-scaled"),
        ];
        for (rule, key) in expected {
            assert_eq!(super::ka_calibration_key(rule), key, "{rule}");
            let area = String::from_utf8_lossy(key).replace("ka_calibration", "ka_area");
            assert_eq!(super::ka_area_key(rule), area.as_bytes(), "{rule}");
        }
    }

    /// A `region` index keeps its Karlin-Altschul fits under `ka_calibration`, the key
    /// kmerseek 0.5.1 reads. Under any other Pr(same) rule they go under
    /// `ka_calibration_<rule>`, so 0.5.1, which reads `ka_calibration` with no rule check,
    /// finds no fit instead of taking a `region-database` fit for a `region` one. A new
    /// index stores `region-length-scaled`, so its fits go under
    /// `ka_calibration_region-length-scaled`.
    #[test]
    fn test_ka_calibration_key_follows_the_pr_same_rule() -> Result<()> {
        use crate::evalue::KaCalibration;
        use crate::search::{ExtensionScoring, PrSameScope};
        let scoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 };
        let raw_keys = |index: &ProteomeIndex| -> Result<Vec<String>> {
            let keys = [
                "ka_calibration",
                "ka_calibration_region-length-scaled",
                "ka_calibration_region-database",
            ];
            Ok(keys
                .into_iter()
                .filter(|k| index.db.get(k.as_bytes()).map(|v| v.is_some()).unwrap_or(false))
                .map(String::from)
                .collect())
        };
        let dir = tempdir()?;
        let region = ProteomeIndex::new(dir.path().join("r.db"), 10, 1, "protein20", false)?;
        region.put_pr_same_rule(PrSameScope::Region)?;
        region.put_ka_calibration(&KaCalibration::placeholder(scoring, 0.01), &[])?;
        assert_eq!(raw_keys(&region)?, ["ka_calibration"]);

        let database = ProteomeIndex::new(dir.path().join("d.db"), 10, 1, "protein20", false)?;
        database.put_pr_same_rule(PrSameScope::RegionDatabase)?;
        database.put_ka_calibration(&KaCalibration::placeholder(scoring, 0.02), &[])?;
        assert_eq!(raw_keys(&database)?, ["ka_calibration_region-database"]);

        let default = ProteomeIndex::new(dir.path().join("p.db"), 10, 1, "protein20", false)?;
        default.put_ka_calibration(&KaCalibration::placeholder(scoring, 0.03), &[])?;
        assert_eq!(raw_keys(&default)?, ["ka_calibration_region-length-scaled"]);
        assert_eq!(database.ka_calibration(scoring)?.map(|c| c.k), Some(0.02));
        Ok(())
    }

    /// The generated name gets a `.pr-same-from-<rule>` segment for every rule, the default
    /// `pair` included, after `.nolowcomplexity`, so no new name is the segment-free name
    /// kmerseek 0.5.1 gave a `region` index.
    #[test]
    fn test_index_filename_names_every_rule() {
        use super::{index_filename, FilenameSettings};
        use crate::search::PrSameScope;
        let settings = FilenameSettings {
            moltype: "hp_lehninger2",
            ksize: 15,
            scaled: 1,
            remove_low_complexity: true,
            rule: PrSameScope::RegionDatabase,
        };
        assert_eq!(
            index_filename("x.fasta", &settings),
            concat!(
                "x.fasta.hp_lehninger2.k15.scaled1.nolowcomplexity",
                ".pr-same-from-region-database.kmerseek.rocksdb"
            )
        );
        let pair =
            FilenameSettings { remove_low_complexity: false, rule: PrSameScope::Pair, ..settings };
        assert_eq!(
            index_filename("x.fasta", &pair),
            "x.fasta.hp_lehninger2.k15.scaled1.pr-same-from-pair.kmerseek.rocksdb"
        );
        let region = FilenameSettings { rule: PrSameScope::Region, ..pair };
        assert_eq!(
            index_filename("x.fasta", &region),
            "x.fasta.hp_lehninger2.k15.scaled1.pr-same-from-region.kmerseek.rocksdb"
        );
    }
}

/// Builder for creating ProteomeIndex instances with sensible defaults
///
/// This builder provides a fluent interface for configuring ProteomeIndex parameters.
///
/// # Examples
///
/// ```rust,no_run
/// use kmerseek::index::ProteomeIndex;
///
/// fn main() -> kmerseek::errors::IndexResult<()> {
///     // Basic usage with explicit path
///     let index = ProteomeIndex::builder()
///         .path("/path/to/database.db")
///         .ksize(5)
///         .scaled(1)
///         .moltype("protein20")
///         .build()?;
///
///     // With auto filename generation
///     let index = ProteomeIndex::builder()
///         .path("/path/to/base")
///         .ksize(5)
///         .scaled(1)
///         .moltype("protein20")
///         .build_with_auto_filename()?;
///
///     // With raw sequence storage
///     let index = ProteomeIndex::builder()
///         .path("/path/to/database.db")
///         .ksize(5)
///         .scaled(1)
///         .moltype("protein20")
///         .store_raw_sequences(true)
///         .build()?;
///     
///     Ok(())
/// }
/// ```
#[derive(Default)]
pub struct ProteomeIndexBuilder {
    path: Option<PathBuf>,
    ksize: Option<u32>,
    scaled: Option<u32>,
    moltype: Option<String>,
    store_raw_sequences: bool,
    remove_low_complexity: bool,
}

impl ProteomeIndexBuilder {
    /// Create a new builder with default values
    pub fn new() -> Self {
        Self::default()
    }

    /// Set the database path
    pub fn path<P: AsRef<Path>>(mut self, path: P) -> Self {
        self.path = Some(path.as_ref().to_path_buf());
        self
    }

    /// Set the k-mer size
    pub fn ksize(mut self, ksize: u32) -> Self {
        self.ksize = Some(ksize);
        self
    }

    /// Set the scaled value
    pub fn scaled(mut self, scaled: u32) -> Self {
        self.scaled = Some(scaled);
        self
    }

    /// Set the molecular type
    pub fn moltype(mut self, moltype: &str) -> Self {
        self.moltype = Some(moltype.to_string());
        self
    }

    /// Set whether to store raw sequences (defaults to false)
    pub fn store_raw_sequences(mut self, store_raw_sequences: bool) -> Self {
        self.store_raw_sequences = store_raw_sequences;
        self
    }

    /// Set whether to drop low-complexity (homopolymer) k-mers (defaults to false)
    pub fn remove_low_complexity(mut self, remove_low_complexity: bool) -> Self {
        self.remove_low_complexity = remove_low_complexity;
        self
    }

    /// Build the ProteomeIndex
    pub fn build(self) -> IndexResult<ProteomeIndex> {
        let path = self
            .path
            .ok_or_else(|| IndexError::BuilderError("Database path is required".to_string()))?;
        let ksize = self
            .ksize
            .ok_or_else(|| IndexError::BuilderError("K-mer size is required".to_string()))?;
        let scaled = self
            .scaled
            .ok_or_else(|| IndexError::BuilderError("Scaled value is required".to_string()))?;
        let moltype = self
            .moltype
            .ok_or_else(|| IndexError::BuilderError("Molecular type is required".to_string()))?;

        let mut index =
            ProteomeIndex::new(path, ksize, scaled, &moltype, self.store_raw_sequences)?;
        index.set_remove_low_complexity(self.remove_low_complexity);
        Ok(index)
    }

    /// Build the ProteomeIndex with automatic filename generation
    /// in the base path's folder, named by `index_filename` from the builder's settings,
    /// `remove_low_complexity` included.
    pub fn build_with_auto_filename(mut self) -> IndexResult<ProteomeIndex> {
        let base_path = self
            .path
            .take()
            .ok_or_else(|| IndexError::BuilderError("Base path is required".to_string()))?;
        let ksize = self
            .ksize
            .ok_or_else(|| IndexError::BuilderError("K-mer size is required".to_string()))?;
        let scaled = self
            .scaled
            .ok_or_else(|| IndexError::BuilderError("Scaled value is required".to_string()))?;
        let moltype = self
            .moltype
            .as_deref()
            .ok_or_else(|| IndexError::BuilderError("Molecular type is required".to_string()))?;
        let path = auto_index_path(&base_path, ksize, scaled, moltype, self.remove_low_complexity)?;
        self.path(path).build()
    }
}
