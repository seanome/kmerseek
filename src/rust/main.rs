use clap::parser::ValueSource;
use clap::{ArgMatches, CommandFactory, FromArgMatches, Parser, Subcommand, ValueEnum};
use kmerseek::alphabets::Alphabet;
use kmerseek::errors::{IndexError, IndexResult};
use kmerseek::evalue::{
    calibrate_index, calibration_defaults, scoring_from_stored_fits, short_fit_warning, DecoyNull,
    FitFrom, KaArea, KaCalibration, KaConstants,
};
use kmerseek::index::{index_filename, FilenameSettings, StoredComposition};
use kmerseek::profile::{self, Step, Timer};
use kmerseek::search::{
    describe_index_rule, ExtensionParams, ExtensionScoring, KaCalibrationSettings, KaParams,
    KaSource, PrSameScope, DEFAULT_MISMATCH_PENALTY, DEFAULT_XDROP,
};
use kmerseek::types::{MolType, Scaled};
use kmerseek::{pair, search::ProteinSearcher, ProteomeIndex};
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(name = "kmerseek")]
#[command(about = "Efficient protein domain annotation search with reduced amino acid k-mers")]
#[command(version)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Index a FASTA file (supports all compression formats)
    Index {
        /// Input FASTA file path (supports gzip, bzip2, xz, zstd, and uncompressed)
        #[arg(short, long)]
        input: PathBuf,

        /// Output database path (optional - will auto-generate if not provided)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// K-mer size for indexing
        #[arg(short, long, default_value = "10")]
        ksize: u32,

        /// Keep only k-mers whose hash falls in the lowest 1/scaled of the hash space
        /// (FracMinHash). 1 keeps every k-mer. Indexing memory and index size fall
        /// almost linearly with this value. A match is found from any one kept k-mer
        /// and reported at its full length; a match none of whose k-mers were kept is
        /// missed, which is likelier the shorter it is. Stored in the index; search
        /// reads it back. Maximum 10.
        #[arg(short, long, default_value = "1")]
        scaled: u32,

        /// Reduced amino acid alphabet to index with
        #[arg(short = 'a', long, default_value = "protein20")]
        alphabet: ProteinAlphabet,

        /// Progress notification interval (number of sequences between progress reports)
        #[arg(short, long, default_value = "10000")]
        progress_interval: u32,

        /// Write the k-mer frequency spectrum to this CSV path for plotting across alphabets
        /// and k-sizes. Gzip-compressed when the path ends in .gz. Columns:
        /// moltype, ksize, occurrences, n_kmers.
        #[arg(long, value_name = "PATH")]
        kmer_stats_out: Option<PathBuf>,

        /// Do not keep a searchable index: build it in a scratch directory that is removed
        /// on exit, and write only --kmer-stats-out. Requires --kmer-stats-out. Use this
        /// when you only want the frequency spectrum, not a database to search later.
        #[arg(long, requires = "kmer_stats_out")]
        stats_only: bool,

        /// Remove low-complexity (homopolymer) k-mers from the index: any window
        /// that encodes to a run of one symbol, so raw runs like "AAAAA" under every
        /// alphabet, plus windows a reduced alphabet collapses to one class, like
        /// "LIVMA" (all h under hp_lehninger2) or "EEEDD" (all c under dayhoff6).
        /// The setting is stored in the index and reused automatically at search
        /// time, so you do not repeat it when searching.
        #[arg(long, default_value = "false")]
        remove_low_complexity: bool,

        /// Fit the r_database and K that `kmerseek search` uses for E-values, for this
        /// mismatch penalty (the `--extend-mismatch-penalty` a search will pass). They
        /// depend on the alphabet, the seed length, the penalty, the give-up margin and the
        /// database, so they are fitted here, on this index, and stored in it. A search
        /// with a different penalty or give-up margin refits on the fly.
        #[arg(long, default_value_t = DEFAULT_MISMATCH_PENALTY)]
        extend_mismatch_penalty: f64,

        /// The give-up margin (`--extend-xdrop`) the fit assumes.
        #[arg(long, default_value_t = DEFAULT_XDROP)]
        extend_xdrop: f64,

        /// How many database sequences to search against the index to fit r_database and
        /// K. ln(regions at score S) is a straight line in S; minus its slope is r_database
        /// and its height gives K. Related pairs bend it upward, and the fit stops below
        /// them. 0 skips the fit; a search then fits its own, is given --ka-k, or extends
        /// without a Karlin-Altschul E-value.
        #[arg(long, default_value = "200")]
        ka_queries: usize,

        /// Seed for picking the calibration sequences, so the fit is reproducible.
        #[arg(long, default_value = "1")]
        ka_seed: u64,

        /// The sequences the line is fitted to. `database` (default): the database
        /// sequences as they are, so the fit sees the hydrophobic runs and helix
        /// periodicity real proteins have. Some of them have relatives in the database, and
        /// the fit stops below the scores those relatives reach (see --ka-reference). The
        /// other three are decoys, database sequences changed so that they have no relative
        /// and every region they find is a chance match. `shuffled`: residues shuffled,
        /// which keeps composition only. `shuffled-dipeptide`: shuffled keeping every pair
        /// of neighbouring residues as often as in the original, which keeps hydrophobic
        /// runs. `reversed`: read back to front, which in a hydrophobic/polar alphabet
        /// still matches forward helices and strands.
        #[arg(long, value_enum, default_value_t = DecoyNull::Database)]
        ka_null: DecoyNull,

        /// Where the fits count each region's chance of two positions sharing a class
        /// from; see `kmerseek search --help`. Stored in the index: a search uses this rule
        /// unless given another, and `kmerseek calibrate` fits with it and refuses any
        /// other. Default: `region-length-scaled`, the region's own agreeing positions scaled
        /// by the overlap of the two proteins' compositions, less as the region grows. Without
        /// --output, the generated index name ends in `.pr-same-from-<rule>.kmerseek.rocksdb`.
        /// An index made by kmerseek 0.5.1 or earlier stores no rule and reads as `region`.
        #[arg(long, value_enum, default_value_t)]
        pr_same_from: PrSameScope,

        /// Used only with `--ka-null database`, to decide where the fit stops. The same
        /// calibration sequences are shuffled this way and searched too. Shuffled sequences
        /// have no relatives, so the score at which the real sequences' region counts rise
        /// above the shuffled ones' is where relatives begin, and bins from there up are
        /// left out of the fit. These sequences only mark that point; the line is not
        /// fitted to them. `shuffled-dipeptide` (default) keeps hydrophobic runs, so only
        /// relatives lift the real counts above it; `shuffled` keeps composition only.
        #[arg(long, value_enum, default_value_t = DecoyNull::default())]
        ka_reference: DecoyNull,

        /// How many times each reference query is shuffled when --ka-null is `database`.
        /// The fit needs at least 30 chance regions in a score bin before it can use that
        /// bin, and above about 40 bits per seed (k x log2 of the alphabet's class count)
        /// one shuffle per query does not reach that however many queries are searched.
        /// Each extra shuffle is another search of the same sequence, so this costs
        /// linearly; it is worth raising only for the alphabet and k where the fit is
        /// refused with plenty of real regions and almost no shuffled ones.
        #[arg(long, default_value = "1")]
        ka_reference_shuffles: usize,

        /// Where K and r_database come from. `fitted`: the height and slope of the line through
        /// the calibration sequences' regions. `closed-form`: K computed from the database's
        /// class composition (Karlin & Altschul 1990), with r_database 1. `auto`: the closed
        /// form when the fitted range, 4 nats, holds fewer than four whole raw scores, and the
        /// fitted line otherwise. A raw score is a whole number worth lambda nats, so under
        /// protein20 (lambda about 2.8) the range holds 1.4 of them and the slope is noise,
        /// while under two classes it holds 8. Left out, it is the alphabet's own default,
        /// `auto` unless the alphabet was measured to do better with one of the others. The
        /// closed form needs a whole-number mismatch penalty; without one the fitted line is
        /// kept, with a warning. The index log and the search log say which one is in use.
        /// This sets the constants of the one penalty and give-up margin fitted here: a search
        /// at another pair makes its own fit and takes the alphabet's default. To choose there
        /// too, run `kmerseek calibrate` with --ka-constants for that pair first.
        #[arg(long, value_enum)]
        ka_constants: Option<KaConstants>,
        /// How the fit and every E-value read from it count the places where a chance region
        /// could start. `residues`: every pair of a query position and a database position,
        /// which is too many for a short query, since a region cannot start where it no longer
        /// fits, and makes its E-values too high. `score-length`: only the pairs where a region
        /// of the mean length of chance regions with the same score fits. Default: the
        /// alphabet's own: `residues` for `hp_lehninger2`, `hp_lehninger_c_nonpolar2`,
        /// `hp_pbotc_1st_ed2` and `gbmr4`, where `score-length` made some E-values too low, else
        /// `score-length`. Stored in the index with the fit and printed; a search uses the
        /// count of the fit it uses. Not stored with --ka-queries 0, which makes no fit.
        #[arg(long, value_enum)]
        ka_area: Option<KaArea>,

        /// The lowest scores the line is fitted on. `every-score` (default): every score from
        /// the most common one up. `one-kmer`: only scores of at least one matching k-mer (k
        /// times the database's lambda, rounded down to a score bin). Below that, real
        /// sequences can have more regions than shuffled ones without being related, which can
        /// end the fit too low, as with `polarity4` at k = 12 on E. coli. Changes K and
        /// r_database, so also E-values. The index does not store which was used.
        #[arg(long, value_enum, default_value_t)]
        ka_fit_from: FitFrom,

        /// Write the survival curve the fit was read from (score, regions with score >= it,
        /// and the fit) to this CSV. scripts/plot_ka_survival.py plots it for a fit made with
        /// --ka-area residues.
        #[arg(long, value_name = "PATH")]
        ka_survival_out: Option<PathBuf>,
    },
    /// Fit and store the Karlin-Altschul r_database and K of an existing index for one more
    /// mismatch penalty and give-up margin. `kmerseek index` fits one pair when it builds
    /// the index. A search at another `--extend-mismatch-penalty` then reads the fit stored
    /// here instead of fitting its own on every run. With `--ka-queries 0` it fits nothing
    /// and only counts and stores the database's class composition, for an index made by
    /// kmerseek 0.5.1 or earlier that `--pr-same-from region-database` is to be used on.
    Calibrate {
        /// Index directory, as written by `kmerseek index`. Opened read-write, so no
        /// search may have it open at the same time.
        #[arg(short, long)]
        target: PathBuf,

        /// The `--extend-mismatch-penalty` the fit is for.
        #[arg(long, default_value_t = DEFAULT_MISMATCH_PENALTY)]
        extend_mismatch_penalty: f64,

        /// The `--extend-xdrop` (give-up margin) the fit is for.
        #[arg(long, default_value_t = DEFAULT_XDROP)]
        extend_xdrop: f64,

        /// How many database sequences to search against the index to fit r_database and
        /// K; see `kmerseek index --help`. 0 fits nothing: it counts the database's class
        /// composition and stores it if the index has none it can use, and changes nothing
        /// else. The flags that only set up a fit (--extend-mismatch-penalty,
        /// --extend-xdrop, --ka-seed, --ka-null, --ka-reference, --ka-reference-shuffles,
        /// --ka-constants, --ka-area, --ka-fit-from, --ka-survival-out) are then refused.
        #[arg(long, default_value = "200")]
        ka_queries: usize,

        /// Seed for picking the calibration sequences, so the fit is reproducible.
        #[arg(long, default_value = "1")]
        ka_seed: u64,

        /// The sequences the line is fitted to; see `kmerseek index --help`.
        #[arg(long, value_enum, default_value_t = DecoyNull::Database)]
        ka_null: DecoyNull,

        /// Where the fits count each region's chance of two positions sharing a class
        /// from. Omit it: the fits use the rule stored in the index (`region` for an index
        /// that stores none), and any other value is refused, since an index holds fits for
        /// one rule. An index built by this version stores its rule (`region-length-scaled` by
        /// default). To
        /// fit for another rule, build the index with that `--pr-same-from`.
        /// Not checked with --ka-queries 0, which makes no fit.
        #[arg(long, value_enum)]
        pr_same_from: Option<PrSameScope>,

        /// With `--ka-null database`, how the reference queries that mark where relatives
        /// begin are made; see `kmerseek index --help`.
        #[arg(long, value_enum, default_value_t = DecoyNull::default())]
        ka_reference: DecoyNull,

        /// How many times each reference query is shuffled; see `kmerseek index --help`.
        #[arg(long, default_value = "1")]
        ka_reference_shuffles: usize,

        /// Where K and r_database come from; see `kmerseek index --help`.
        #[arg(long, value_enum)]
        ka_constants: Option<KaConstants>,
        /// How the fit counts the places where a chance region could start; see `kmerseek
        /// index --help`. Left out, it stays as it is for the stored fit this one replaces, or
        /// for the index's first fit when it replaces none; `residues` for an index whose fits
        /// store no count, as kmerseek 0.6.1 or earlier made them, or that holds no fit. Given,
        /// it is stored with the new fit.
        #[arg(long, value_enum)]
        ka_area: Option<KaArea>,

        /// The lowest scores the line is fitted on; see `kmerseek index --help`.
        #[arg(long, value_enum, default_value_t)]
        ka_fit_from: FitFrom,

        /// Write the survival curve the fit was read from to this CSV, as
        /// `kmerseek index --ka-survival-out` does.
        #[arg(long, value_name = "PATH")]
        ka_survival_out: Option<PathBuf>,
    },
    /// Search query sequences against a protein database
    Search {
        /// Query FASTA file path
        #[arg(short, long)]
        query: PathBuf,

        /// Target database path
        #[arg(short, long)]
        target: PathBuf,

        /// Output CSV file path (optional - will output to stdout if not provided)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// K-mer size (must match the database; if not provided, will use database value)
        #[arg(short, long)]
        ksize: Option<u32>,

        /// Reduced amino acid alphabet (must match the database)
        #[arg(short = 'a', long, default_value = "protein20")]
        alphabet: ProteinAlphabet,

        /// Minimum containment threshold (0.0 = show all matches)
        #[arg(long, default_value = "0.0")]
        threshold: f64,

        /// Minimum number of shared k-mers required to report a match
        #[arg(long, default_value = "2")]
        min_shared_kmers: usize,

        /// Call a k-mer common when more than this many targets contain it, and report a
        /// match only if it shares at least one k-mer that is not common. Common k-mers still
        /// count towards --min-shared-kmers and still make up regions. Off by default.
        #[arg(long)]
        max_kmer_targets: Option<usize>,

        /// Report a match only if two unrelated proteins of the same sizes would share at least
        /// as many k-mers with probability at most this (the whole-protein Poisson tail). This
        /// is a minimum shared k-mer count that grows with the chance overlap of the two
        /// proteins, so it bites in small alphabets, where many k-mers are shared by chance.
        /// Off by default.
        #[arg(long, value_parser = parse_probability)]
        max_shared_kmer_pvalue: Option<f64>,

        /// Report a pair only if its lowest region_evalue is at most this: the number of
        /// regions at least this strong expected by chance for this query against the whole
        /// database. 10, the default, is BLAST's default. In an exact search (regions not
        /// extended past their runs of shared k-mers), 25 BCL-2-like proteins each searched
        /// against 500 shuffles, 20 of each of the 25 (keeping their counts of adjacent residue
        /// pairs), it let 157 to 210 of the 12,000 chance pairs through, depending on the
        /// alphabet; the 12,000 are each query against the 480 shuffles not made from it. With
        /// --chain-max-gap a chain worse than its strongest member is not made, so chaining
        /// never drops a pair that the same search without chaining reports. Pass inf to
        /// report every pair, including one whose regions have no E-value.
        #[arg(long, default_value = "10", value_parser = parse_max_evalue)]
        max_evalue: f64,

        /// Remove low-complexity (homopolymer) k-mers from query sketches.
        /// Omit this to follow whatever the target index was built with, which is
        /// almost always what you want. Pass it (or `--remove-low-complexity
        /// false`) only to override deliberately; a value that disagrees with the
        /// index is reported as a warning, because the two sides must match for
        /// containment to be comparable.
        #[arg(long, value_name = "BOOL", num_args = 0..=1, default_missing_value = "true")]
        remove_low_complexity: Option<bool>,

        /// Grow each matched region past its exact k-mer run, charging this much per
        /// encoded position where query and target disagree (+1 per agreeing position).
        /// A remote homolog conserves the HP pattern per position far better than it
        /// conserves any 23-residue stretch of it exactly, so an exact run is treated as a
        /// seed and extended until the give-up margin ends it (see --extend-xdrop).
        /// The region's shared k-mer count still counts exact k-mers only;
        /// `region_n_mismatches` reports how many positions inside the region disagree.
        /// Omit it to use the penalty the index's Karlin-Altschul fit was made for (2 unless
        /// the index was built with another), so every region gets an E-value with no fit
        /// at search time; with a --pr-same-from other than the index's, regions are still
        /// extended at that penalty, but K comes from a fit made now or --ka-k. An index with
        /// no fit keeps regions exact. 0 keeps them exact.
        /// Extended regions get `region_ka_evalue`, which becomes `region_evalue` when the
        /// region's own Pr(same) (the chance that a query position and a target position fall
        /// in the same class) gives a positive lambda and the search has a K (see --ka-k);
        /// other regions' `region_evalue` is
        /// `region_run_evalue` times (1 - Pr(same)) / ln(1 / Pr(same)), which corrects for run
        /// lengths being whole numbers: without it a cut at 10 passes on average 7.2 chance
        /// runs with two classes and 3.3 at protein20.
        #[arg(long)]
        extend_mismatch_penalty: Option<f64>,

        /// The give-up margin (BLAST's X-drop): stop extending once the running score has
        /// fallen this far below its best. Omit it to use the index fit's, or 8 when
        /// --extend-mismatch-penalty is given. Given alone, it extends at the penalty of the
        /// index's fit for this margin, or at 2 when the index has none. The index's fits
        /// choose the penalty and margin whatever --pr-same-from is, since neither depends on
        /// Pr(same); only their K does.
        #[arg(long)]
        extend_xdrop: Option<f64>,

        /// Karlin-Altschul K for `region_ka_evalue` and `region_ka_bits` on extended regions.
        /// Optional: without it, the r_database and K fitted when the index was built (for
        /// its penalty and give-up margin) are used, or, for another penalty or give-up
        /// margin, a fit on --ka-queries database sequences runs before the search. With
        /// it, no fit is read or run, and every pair's lambda is used as the closed form
        /// gives it (r_database 1). A K copied from a fit holds only for the --pr-same-from
        /// rule that fit was made with: search with the same rule.
        ///
        /// The closed form: with +1 for each position where query and target fall in the
        /// same class and -C for each where they differ, lambda is the positive root of
        /// u e^lambda + (1 - u) e^(-C lambda) = 1, where u is the chance that a query
        /// position and a target position fall in the same class: the row's
        /// `region_pr_same`, counted by --pr-same-from (Karlin & Altschul 1990). See
        /// https://seanome.github.io/kmerseek/karlin_altschul_explainer.html.
        /// Used only when regions are extended (--extend-mismatch-penalty or --extend-xdrop, or
        /// with no --extend-* flag the index's stored fit). The run E-value, which
        /// `region_evalue` falls back to on every other row (times (1 - u) / ln(1 / u), with
        /// the same u), needs no K.
        #[arg(long)]
        ka_k: Option<f64>,

        /// r_database to use with --ka-k: the factor on every pair's closed-form lambda,
        /// as a fit stores it. With --ka-k and --ka-r-database together a search uses a
        /// fit made on another index, so two indexes can be searched with one fit and
        /// differ only in their size n, if their class composition and length distribution
        /// match. Copy both numbers from the other index's
        /// `kmerseek index --ka-survival-out` CSV (columns `k` and `r_database`), and search
        /// with the `mismatch_penalty`, `xdrop` and `pr_same_from` from the same CSV, since a
        /// fit holds only for those. The CSV's `ka_area` must be `residues`: --ka-k comes with
        /// no count of places, so the search counts m x n, and the K of a `score-length` fit is
        /// wrong with that (build the other index with `--ka-area residues`). Without this option
        /// --ka-k uses r_database 1, the closed form.
        #[arg(long, requires = "ka_k")]
        ka_r_database: Option<f64>,

        /// Calibration queries to fit r_database and K on when --ka-k is unset and the index
        /// has no fit for this penalty and give-up margin, or has one made with another
        /// --pr-same-from. With 0, or when the fit is refused, regions are still extended
        /// but get no region_ka_bits or region_ka_evalue, and region_evalue is the
        /// run E-value times (1 - Pr(same)) / ln(1 / Pr(same)).
        #[arg(long, default_value = "200")]
        ka_queries: usize,

        /// Seed for picking the calibration sequences, so the fit is reproducible.
        #[arg(long, default_value = "1")]
        ka_seed: u64,

        /// What the calibration queries are when a fit runs here; see `kmerseek index --help`.
        #[arg(long, value_enum, default_value_t = DecoyNull::Database)]
        ka_null: DecoyNull,

        /// The reference for `--ka-null database` when a fit runs here; see `kmerseek index --help`.
        #[arg(long, value_enum, default_value_t = DecoyNull::default())]
        ka_reference: DecoyNull,

        /// How many times each reference query is shuffled when --ka-null is `database`.
        /// The fit needs at least 30 chance regions in a score bin before it can use that
        /// bin, and above about 40 bits per seed (k x log2 of the alphabet's class count)
        /// one shuffle per query does not reach that however many queries are searched.
        /// Each extra shuffle is another search of the same sequence, so this costs
        /// linearly; it is worth raising only for the alphabet and k where the fit is
        /// refused with plenty of real regions and almost no shuffled ones.
        #[arg(long, default_value = "1")]
        ka_reference_shuffles: usize,

        /// Where K and r_database come from when a fit runs here; see `kmerseek index --help`.
        /// A fit stored in the index keeps its own. Left out, it is the alphabet's default.
        #[arg(long, value_enum)]
        ka_constants: Option<KaConstants>,

        /// The lowest scores the line is fitted on when a fit runs here; see `kmerseek index --help`.
        #[arg(long, value_enum, default_value_t)]
        ka_fit_from: FitFrom,

        /// Chain colinear extended regions at most this many residues apart on the query
        /// (and within --chain-max-shift diagonals) into one region scored with Karlin-Altschul sum statistics (Karlin & Altschul 1993). A
        /// domain that a single gapless run cannot cover becomes one call, unless the chain's
        /// E-value would be higher than its strongest member's, which happens when a weak
        /// member costs the sum statistic more than it adds: then the weaker end member is
        /// written as its own row and the rest is chained again.
        /// A region whose own Pr(same) is 2/3 or more at mismatch penalty 2 (no positive lambda)
        /// never joins. 0 (default) keeps every region separate. Used only when regions are
        /// extended (--extend-mismatch-penalty or --extend-xdrop, or with no --extend-* flag
        /// the index's stored fit), and only when there is a Karlin-Altschul fit or --ka-k:
        /// the chain score needs K.
        #[arg(long, default_value = "0")]
        chain_max_gap: u32,

        /// Largest diagonal shift (net indel) of any chained region from the chain's first
        /// region. 0 chains only along one diagonal. Used with --chain-max-gap.
        #[arg(long, default_value = "0")]
        chain_max_shift: u32,

        /// Where each region's chance of two positions sharing a class (`region_pr_same`, which
        /// sets both E-values) is counted from. Default: the rule stored in the index (`kmerseek
        /// index --pr-same-from`, whose default is `region-length-scaled`; `region` for an index
        /// that stores none, as kmerseek 0.5.1 made them). `pair` (also accepted as `protein`): the
        /// two whole proteins of the query-target pair, one value for every region of the
        /// pair. On a long match between two low-complexity stretches, nearly all one class on
        /// both sides, its E-values are too small: 10 to 113 times for the run E-value on
        /// notebook 344's low-complexity proteins, and with extension far more (the DSPP decoy
        /// against TBC1D10B gets 3.6e-4 under `pair`, 6.4 under `region`). Add --seg-mask, or
        /// use `region`, when that matters. `region`: the region's own agreeing positions, so
        /// such a match is not called significant; it comes out above the whole proteins' value
        /// whenever the two proteins differ in composition, by 13% on SCOPe40 under protein20,
        /// which makes a 7-position run's E-value 2.3 times too large. `region-scaled`: `region`
        /// scaled so that an ordinary region gets the whole proteins' value; it too calls some
        /// low-complexity chance matches significant. `region-length-scaled`:
        /// `region-scaled` with the scaling fading as the region's agreeing positions grow, how
        /// fast set by the alphabet's classes: a short run in an alphabet of many classes keeps
        /// nearly `region-scaled`'s value (7 positions under protein20 keep 40/47 of the
        /// scaling), while under hp_lehninger2 a 15-position run keeps 4/19 and a long
        /// low-complexity match nearly `region`'s value; it keeps the DSPP decoy (3.3) and the
        /// elastin decoy against FMN2 (1.2 million) above E = 1. The default reporting cutoff
        /// of 10 still retains DSPP. `region-database`: the
        /// region's positions with the database's composition standing for both proteins, so an
        /// ordinary region gets the database's value, the same for every pair; an index made by
        /// kmerseek 0.5.1 or earlier needs `kmerseek calibrate --ka-queries 0` first. Chance pairs
        /// called at `region_evalue` <= 10 among the BCL-2-like test proteins' shuffles in an
        /// exact search under three alphabets, against a calibrated 240: `region-length-scaled`
        /// 157, 209 and 210; `pair` 216, 259 and 274; `region-scaled` 184, 238 and 231;
        /// `region` 156, 195 and 106. At E <= 1, where
        /// 24 is calibrated, every rule calls too many under gbmr4 (31 to 41) and every rule
        /// but `region` under protein20 (34 to 49; `pair` 42). Extension guards against
        /// low-complexity matches only for a region with a Karlin-Altschul E-value, which
        /// needs a fit and, at mismatch penalty 2, Pr(same) below 2/3; any other region's
        /// `region_evalue` is its run E-value times (1 - Pr(same)) / ln(1 / Pr(same)). A rule
        /// other than the index's is allowed, but the index's fits were made with its own rule
        /// and their K is not used: an extended region's Karlin-Altschul K comes from a fit
        /// made now (--ka-queries) or --ka-k. Regions are extended at the penalty and give-up
        /// margin of the index's fits, which do not depend on Pr(same). The rule used is
        /// written in the CSV's `pr_same_from` column.
        #[arg(long, value_enum)]
        pr_same_from: Option<PrSameScope>,

        /// Mask low-complexity residues of query and target with SEG (window 12, 2.2 and
        /// 2.5 bits) before regions are built: a shared k-mer touching a masked residue
        /// seeds nothing. Off by default, since it also hides real matches between
        /// low-complexity regions. Needs an index built at --scaled 1.
        #[arg(long, default_value = "false")]
        seg_mask: bool,

        /// Whether to output detailed match info to stderr (always extracts k-mers)
        #[arg(long, default_value = "false")]
        verbose: bool,

        /// Whether to treat query as a pre-indexed database instead of FASTA file
        #[arg(long, default_value = "false")]
        query_is_index: bool,

        /// Number of queries to process per parallel batch.
        /// Larger values use more memory but improve CPU utilization on many-core machines.
        /// Set to 1 to process queries one at a time (maximum streaming, minimum memory).
        #[arg(long, default_value = "500")]
        batch_size: usize,
    },
    /// Compare one query sequence with one target sequence: list every shared k-mer with
    /// its position in both, and the matched regions they chain into, as JSON. Plot the
    /// output with scripts/visualize_pair.py.
    Pair {
        /// Query FASTA file path; the first record is used unless --query-name is given
        #[arg(short, long)]
        query: PathBuf,

        /// Target FASTA file path; the first record is used unless --target-name is given
        #[arg(short, long)]
        target: PathBuf,

        /// Header of the query record to use, either the whole header or its first token
        /// (e.g. sp|P10415|BCL2_HUMAN)
        #[arg(long)]
        query_name: Option<String>,

        /// Header of the target record to use, either the whole header or its first token
        #[arg(long)]
        target_name: Option<String>,

        /// Output JSON path (optional - will output to stdout if not provided)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// K-mer size
        #[arg(short, long, default_value = "10")]
        ksize: u32,

        /// Reduced amino acid alphabet
        #[arg(short = 'a', long, default_value = "protein20")]
        alphabet: ProteinAlphabet,
    },
}

#[derive(ValueEnum, Clone, Copy, Debug, PartialEq)]
enum ProteinAlphabet {
    /// The full 20-letter amino acid alphabet: no reduction. Also accepts sourmash's
    /// name for it, `protein`
    #[value(name = "protein20", alias = "protein")]
    Protein,
    /// Dayhoff, 6 classes. Also accepts sourmash's name for it, `dayhoff`
    #[value(name = "dayhoff6", alias = "dayhoff")]
    Dayhoff,
    /// HP Lehninger, 2 classes. Also accepts sourmash's name for it, `hp`, which is the
    /// same partition hashed the same way
    #[value(name = "hp_lehninger2", aliases = ["hp-lehninger2", "hp"])]
    HpLehninger,
    /// HP Thomas-Dill 1996 (C=h, G=p, P=p)
    #[value(name = "hp_thomas_dill2", alias = "hp-thomas-dill2")]
    HpThomasDill,
    /// HP Kyte-Doolittle 1982 binarized at hydropathy > 0 (W=p, Y=p)
    #[value(name = "hp_kyte_doolittle2", alias = "hp-kyte-doolittle2")]
    HpKyteDoolittle,
    /// HP Thomas-Dill with C reassigned to polar (isolation variant)
    #[value(name = "hp_thomas_dill_no_c2", alias = "hp-thomas-dill-no-c2")]
    HpThomasDillNoC,
    /// HP Lehninger with C reassigned to hydrophobic (isolation variant)
    #[value(name = "hp_lehninger_c_nonpolar2", alias = "hp-lehninger-c-nonpolar2")]
    HpLehningerCNonpolar,
    /// HPC Lehninger 3-letter: hydrophobic/polar/cystine, C split into its own class
    #[value(name = "hp_lehninger_hpc3", alias = "hp-lehninger-hpc3")]
    HpLehningerHpc,
    /// HP Physical Biology of the Cell 1st ed (Phillips et al. 2008)
    #[value(name = "hp_pbotc_1st_ed2", alias = "hp-pbotc-1st-ed2")]
    HpPBotC1stEd,
    /// HPC Physical Biology of the Cell 1st ed 3-letter: hydrophobic/polar/cystine, C split
    /// into its own class
    #[value(name = "hp_pbotc_1st_ed_hpc3", aliases = ["hp-pbotc-1st-ed-hpc3", "cys_hp3"])]
    HpPBotC1stEdHpc,
    /// Cysteine against everything else, 2 classes: a k-mer records only the
    /// cysteine spacing. Not a hydrophobicity scheme
    #[value(name = "cys2")]
    Cys2,
    /// GBMR4, 4 classes (Solis & Rackovsky 2000; best recall in Peterson et al. 2009)
    #[value(name = "gbmr4")]
    ReducedGbmr4,
    /// POLARITY4, 4 classes on polarity and charge (Ball, Hill & Scott 2014)
    #[value(name = "polarity4")]
    ReducedPolarity4,
    /// ARO_HYD_CHG_POL4, 4 classes: aromatic, other hydrophobic, charged, polar (stickers
    /// and spacers of Martin et al. 2020)
    #[value(name = "aro_hyd_chg_pol4")]
    ReducedAroHydChgPol4,
    /// ARO_HYD_ARG_CHG_POL5, aro_hyd_chg_pol4 with arginine in its own class (Wang et al. 2018)
    #[value(name = "aro_hyd_arg_chg_pol5")]
    ReducedAroHydArgChgPol5,
    /// WWMJ5, 5 classes (Wang & Wang 1999, Miyazawa-Jernigan contact potentials)
    #[value(name = "wwmj5")]
    ReducedWwmj5,
    /// GBMR7, 7 classes (Solis & Rackovsky 2000)
    #[value(name = "gbmr7")]
    ReducedGbmr7,
    /// FUNCGROUPS8, 8 classes, one per side-chain functional group (Jain et al. 2014)
    #[value(name = "funcgroups8")]
    ReducedFuncGroups8,
    /// SDM12, 12 classes (Prlic et al. 2000; best AUC in Peterson et al. 2009)
    #[value(name = "sdm12")]
    ReducedSdm12,
    /// MMSEQS12, 12 classes (Steinegger & Soding 2018)
    #[value(name = "mmseqs12")]
    ReducedMmseqs12,
    /// WASS14, 14 classes, hydrophobicity-clustered (Ieremie et al. 2024)
    #[value(name = "wass14")]
    ReducedWass14,
    /// HSDM17, 17 classes (Prlic et al. 2000; best precision in Peterson et al. 2009)
    #[value(name = "hsdm17")]
    ReducedHsdm17,
    /// UNIPROT18, 18 classes, learned by a protein language model (Ieremie et al. 2024)
    #[value(name = "uniprot18")]
    ReducedUniprot18,
    /// MASSSPEC18, 18 classes: I with L and Q with K, the pairs mass spectrometry confuses
    #[value(name = "massspec18")]
    ReducedMassspec18,
}

impl From<ProteinAlphabet> for Alphabet {
    fn from(encoding: ProteinAlphabet) -> Self {
        match encoding {
            ProteinAlphabet::Protein => Alphabet::Protein20,
            ProteinAlphabet::Dayhoff => Alphabet::Dayhoff6,
            ProteinAlphabet::HpLehninger => Alphabet::HpLehninger2,
            ProteinAlphabet::HpThomasDill => Alphabet::HpThomasDill2,
            ProteinAlphabet::HpKyteDoolittle => Alphabet::HpKyteDoolittle2,
            ProteinAlphabet::HpThomasDillNoC => Alphabet::HpThomasDillNoC2,
            ProteinAlphabet::HpLehningerCNonpolar => Alphabet::HpLehningerCNonpolar2,
            ProteinAlphabet::HpLehningerHpc => Alphabet::HpLehningerHpc3,
            ProteinAlphabet::HpPBotC1stEd => Alphabet::HpPBotC1stEd2,
            ProteinAlphabet::HpPBotC1stEdHpc => Alphabet::HpPBotC1stEdHpc3,
            ProteinAlphabet::Cys2 => Alphabet::Cys2,
            ProteinAlphabet::ReducedGbmr4 => Alphabet::Gbmr4,
            ProteinAlphabet::ReducedPolarity4 => Alphabet::Polarity4,
            ProteinAlphabet::ReducedAroHydChgPol4 => Alphabet::AroHydChgPol4,
            ProteinAlphabet::ReducedAroHydArgChgPol5 => Alphabet::AroHydArgChgPol5,
            ProteinAlphabet::ReducedWwmj5 => Alphabet::Wwmj5,
            ProteinAlphabet::ReducedGbmr7 => Alphabet::Gbmr7,
            ProteinAlphabet::ReducedFuncGroups8 => Alphabet::FuncGroups8,
            ProteinAlphabet::ReducedSdm12 => Alphabet::Sdm12,
            ProteinAlphabet::ReducedMmseqs12 => Alphabet::Mmseqs12,
            ProteinAlphabet::ReducedWass14 => Alphabet::Wass14,
            ProteinAlphabet::ReducedHsdm17 => Alphabet::Hsdm17,
            ProteinAlphabet::ReducedUniprot18 => Alphabet::Uniprot18,
            ProteinAlphabet::ReducedMassspec18 => Alphabet::Massspec18,
        }
    }
}

impl From<Alphabet> for ProteinAlphabet {
    fn from(alphabet: Alphabet) -> Self {
        *ProteinAlphabet::value_variants()
            .iter()
            .find(|variant| Alphabet::from(**variant) == alphabet)
            .expect("every Alphabet has a --alphabet value")
    }
}

impl From<ProteinAlphabet> for &'static str {
    fn from(encoding: ProteinAlphabet) -> Self {
        Alphabet::from(encoding).to_moltype()
    }
}

/// `--max-evalue`: a number above 0. `inf` keeps every pair.
fn parse_max_evalue(text: &str) -> Result<f64, String> {
    let value: f64 = text.parse().map_err(|_| format!("`{text}` is not a number"))?;
    if value > 0.0 {
        Ok(value)
    } else {
        Err(format!("`{text}` must be above 0"))
    }
}

/// A probability cutoff above 0 and at most 1. Zero, negative, NaN and infinite values would
/// silently drop every pair, and a value above 1 would do nothing.
fn parse_probability(text: &str) -> Result<f64, String> {
    let value: f64 = text.parse().map_err(|_| format!("`{text}` is not a number"))?;
    if value > 0.0 && value <= 1.0 {
        Ok(value)
    } else {
        Err(format!("`{text}` must be above 0 and at most 1"))
    }
}

/// Checks the extension flags of `kmerseek search` before the index is opened, so a bad
/// value fails at once. Only a penalty of exactly 0 turns extension off; a negative, NaN or
/// infinite one is an error, as it is for `kmerseek index`. `--ka-k` and
/// `--ka-r-database` are checked next to it in `main`.
fn check_extension_flags(penalty: Option<f64>, xdrop: Option<f64>) -> IndexResult<()> {
    if let Some(x) = xdrop.filter(|x| x.is_nan() || *x < 0.0) {
        return Err(anyhow::anyhow!(
            "--extend-xdrop must be 0 or more (got {x}); a negative give-up margin would end \
             every extension at its first mismatch"
        )
        .into());
    }
    if let Some(p) = penalty.filter(|p| *p != 0.0) {
        ExtensionScoring::new(p, xdrop.unwrap_or(DEFAULT_XDROP))
            .map_err(|message| anyhow::anyhow!(message))?;
    }
    Ok(())
}

/// Stop `kmerseek index` before it writes into `path` when something is already there.
/// `kmerseek index` builds a new index and stores its fits; opened on an old one it would
/// keep that index's Karlin-Altschul fits beside the new sequences and store the new rule
/// over the one they were made with. An empty folder is fine.
fn refuse_existing_output(path: &Path) -> IndexResult<()> {
    let empty_dir = path.is_dir() && std::fs::read_dir(path)?.next().is_none();
    if path.exists() && !empty_dir {
        return Err(anyhow::anyhow!(
            "{} already exists. `kmerseek index` writes a new index and does not add to or \
             refit an existing one: delete it, or choose another --output. To add a fit to an \
             existing index, use `kmerseek calibrate`.",
            path.display()
        )
        .into());
    }
    Ok(())
}

/// The flags of `kmerseek calibrate` that only set up a fit, by argument id, as given on the
/// command line.
const CALIBRATE_FIT_ONLY_FLAGS: [(&str, &str); 10] = [
    ("extend_mismatch_penalty", "--extend-mismatch-penalty"),
    ("extend_xdrop", "--extend-xdrop"),
    ("ka_seed", "--ka-seed"),
    ("ka_null", "--ka-null"),
    ("ka_reference", "--ka-reference"),
    ("ka_reference_shuffles", "--ka-reference-shuffles"),
    ("ka_constants", "--ka-constants"),
    ("ka_area", "--ka-area"),
    ("ka_fit_from", "--ka-fit-from"),
    ("ka_survival_out", "--ka-survival-out"),
];

/// Refuse `kmerseek calibrate --ka-queries 0` given a flag that only sets up a fit: it makes
/// no fit, so the flag would be silently ignored. `calibrate` holds the subcommand's
/// matches, which say whether a flag came from the command line or its default.
fn refuse_fit_only_flags(calibrate: &ArgMatches) -> IndexResult<()> {
    let given: Vec<&str> = CALIBRATE_FIT_ONLY_FLAGS
        .iter()
        .filter(|(id, _)| calibrate.value_source(id) == Some(ValueSource::CommandLine))
        .map(|&(_, flag)| flag)
        .collect();
    if given.is_empty() {
        return Ok(());
    }
    Err(anyhow::anyhow!(
        "--ka-queries 0 makes no fit, so {} would do nothing; drop it, or give --ka-queries \
         above 0 to fit",
        given.join(", ")
    )
    .into())
}

/// Refuse `kmerseek calibrate --pr-same-from asked` when the index's fits are made with
/// another rule, `stored`, or with one this version does not know.
fn check_calibrate_rule(
    asked: Option<PrSameScope>,
    stored: Option<PrSameScope>,
) -> IndexResult<()> {
    let stored_name = describe_index_rule(stored);
    match (asked, stored) {
        (Some(asked), Some(stored)) if asked != stored => Err(anyhow::anyhow!(
            "--pr-same-from {asked}: this index's fits are made with --pr-same-from {stored}, \
             and an index holds fits for one rule. Omit the flag to fit with {stored}, or \
             build an index with `kmerseek index --pr-same-from {asked}`."
        )
        .into()),
        (_, None) => Err(anyhow::anyhow!(
            "this index's fits are made with {stored_name}, so no fit can be added to it; \
             rebuild it with `kmerseek index`"
        )
        .into()),
        _ => Ok(()),
    }
}

/// Printed by `kmerseek search` given no --pr-same-from on an index that stores no rule.
/// `has_fits`: the index holds Karlin-Altschul fits, which are read as `region` fits.
fn no_stored_rule_warning(has_fits: bool) -> String {
    let fits =
        if has_fits { ", and its Karlin-Altschul fits are read as `region` fits" } else { "" };
    let default = PrSameScope::default();
    format!(
        "  WARNING: this index stores no --pr-same-from rule, so it is searched as \
         `region`{fits}. New indexes default to `{default}`: pass --pr-same-from {default} to \
         search this one that way, or build it again with `kmerseek index`."
    )
}

/// Printed by `kmerseek search` given no --extend-* flag on an index whose stored rule
/// `rule` has no fit, so its regions stay exact runs.
fn no_fit_note(rule: PrSameScope) -> String {
    format!(
        "  NOTE: the index holds no Karlin-Altschul fit for --pr-same-from {rule}, so regions \
         stay exact runs; pass --extend-mismatch-penalty (with --ka-queries or --ka-k) or run \
         `kmerseek calibrate`."
    )
}

/// Print what `kmerseek search` falls back to when the index does not say how to search:
/// it stores no rule and none was given (searched as `region`), or it stores a rule with
/// no fit for it and no --extend-* flag was given (regions stay exact runs).
fn note_missing_rule_or_fit(
    searcher: &ProteinSearcher,
    rule_given: bool,
    extension_given: bool,
    stored_fits: &[KaCalibration],
) -> IndexResult<()> {
    if !searcher.index().stores_pr_same_rule()? {
        if !rule_given {
            eprintln!("{}", no_stored_rule_warning(!stored_fits.is_empty()));
        }
    } else if !extension_given && stored_fits.is_empty() {
        if let Some(rule) = searcher.index_pr_same_rule() {
            eprintln!("{}", no_fit_note(rule));
        }
    }
    Ok(())
}

/// Print why the index's stored fits are not fully used by this search, if they are not:
/// their rule is not `searched` (their K is unused, their penalty and give-up margin still
/// used), or this version does not know their rule (none of them is read). Silent when the
/// index holds no fit made with a rule it knows, since then there is nothing to warn about.
fn warn_on_rule_mismatch(searcher: &ProteinSearcher, stored_fits: &[KaCalibration]) {
    let searched = searcher.pr_same_scope();
    match searcher.index_pr_same_rule() {
        None => eprintln!(
            "  WARNING: this index's fits are made with {}, so none of them is used; \
             Pr(same class) is counted by --pr-same-from {searched}.",
            describe_index_rule(None)
        ),
        Some(index_rule) if index_rule != searched && !stored_fits.is_empty() => eprintln!(
            "  WARNING: --pr-same-from {searched} is not the rule this index's fits were made \
             with ({index_rule}), so their K is not used: an extended region's K comes from a \
             fit made now (--ka-queries) or --ka-k. Regions are still extended at the penalty \
             and give-up margin of the index's fits."
        ),
        Some(_) => {}
    }
}

/// The mismatch penalty and give-up margin `kmerseek search` extends with, or None to keep
/// regions exact. A penalty that is given decides on its own (0 is off); an omitted one
/// follows the index's stored Karlin-Altschul fits (`scoring_from_stored_fits`), whatever
/// the search's `--pr-same-from`: the penalty and give-up margin do not depend on Pr(same),
/// and `ProteinSearcher::resolve_ka` refuses the stored K when the rule differs. The flags
/// have passed `check_extension_flags`.
fn extension_scoring(
    penalty: Option<f64>,
    xdrop: Option<f64>,
    stored_fits: &[KaCalibration],
) -> IndexResult<Option<ExtensionScoring>> {
    match penalty {
        Some(p) if p != 0.0 => ExtensionScoring::new(p, xdrop.unwrap_or(DEFAULT_XDROP))
            .map(Some)
            .map_err(|message| anyhow::anyhow!(message).into()),
        Some(_) => Ok(None),
        // A give-up margin with no stored fit for it still asks for extension: extend at the
        // default penalty, and let the search fit K for it.
        None => Ok(scoring_from_stored_fits(stored_fits, xdrop).or_else(|| {
            xdrop.map(|x| ExtensionScoring { mismatch_penalty: DEFAULT_MISMATCH_PENALTY, xdrop: x })
        })),
    }
}

fn main() -> IndexResult<()> {
    // Parsed through ArgMatches, which `kmerseek calibrate` reads to tell a flag given on the
    // command line from its default (`refuse_fit_only_flags`).
    let matches = Cli::command().get_matches();
    let cli = Cli::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());

    eprintln!("kmerseek {}", env!("CARGO_PKG_VERSION"));

    match cli.command {
        Commands::Index {
            input,
            output,
            ksize,
            scaled,
            alphabet,
            progress_interval,
            kmer_stats_out,
            stats_only,
            remove_low_complexity,
            extend_mismatch_penalty,
            extend_xdrop,
            ka_queries,
            ka_seed,
            ka_null,
            pr_same_from,
            ka_reference,
            ka_reference_shuffles,
            ka_constants,
            ka_area,
            ka_fit_from,
            ka_survival_out,
        } => {
            eprintln!("Indexing FASTA file: {}", input.display());

            // Fail on a bad value here, before any database is created.
            let scoring = if ka_queries > 0 {
                Some(ExtensionScoring::new(extend_mismatch_penalty, extend_xdrop).map_err(
                    |message| IndexError::ConfigurationError {
                        field: "extend_mismatch_penalty / extend_xdrop".to_string(),
                        message,
                    },
                )?)
            } else {
                None
            };
            let scaled = Scaled::new(scaled)
                .map_err(|message| IndexError::ConfigurationError {
                    field: "scaled".to_string(),
                    message,
                })?
                .get();

            let effective_moltype: &'static str = alphabet.into();

            // --stats-only builds in a scratch directory that is removed on exit. The
            // index is still written there: the streaming indexer sorts k-mers on disk,
            // so there is no in-memory path that could produce the spectrum without it.
            let scratch = if stats_only { Some(tempfile::tempdir()?) } else { None };

            // Determine output path
            let output_path = if let Some(scratch) = &scratch {
                scratch.path().join("stats-only.kmerseek.rocksdb")
            } else if let Some(output) = output {
                eprintln!("Output database: {}", output.display());
                output
            } else {
                // Auto-generate filename based on input file
                let base_name =
                    input.file_name().and_then(|name| name.to_str()).unwrap_or("unknown");

                let settings = FilenameSettings {
                    moltype: effective_moltype,
                    ksize,
                    scaled,
                    remove_low_complexity,
                    rule: pr_same_from,
                };
                let generated_filename = index_filename(base_name, &settings);
                let output_path = input
                    .parent()
                    .unwrap_or_else(|| std::path::Path::new("."))
                    .join(generated_filename);

                eprintln!("Auto-generated output database: {}", output_path.display());
                output_path
            };

            eprintln!("\n-------\nK-mer size: {}", ksize);
            eprintln!("Scaled: {}", scaled);
            eprintln!("Alphabet: {}", effective_moltype);
            eprintln!("Progress interval: {}", progress_interval);
            eprintln!("Remove low-complexity k-mers: {}", remove_low_complexity);
            eprintln!("-------\n");
            if scratch.is_none() {
                refuse_existing_output(&output_path)?;
            }

            // Create the index
            let mut index = ProteomeIndex::new(
                &output_path,
                ksize,
                scaled,
                effective_moltype,
                true, // Always store raw sequences
            )?;
            index.set_remove_low_complexity(remove_low_complexity);

            // Process the FASTA file
            eprintln!("Processing FASTA file...");
            index.process_fasta(&input, progress_interval, 1000)?;

            // Report what removal actually did, so its effect is visible without
            // having to rebuild and diff two indexes. Applies regardless of
            // --stats-only -- removal happens during process_fasta either way.
            if remove_low_complexity {
                let (examined, skipped) = index.low_complexity_counts();
                let percent =
                    if examined == 0 { 0.0 } else { 100.0 * skipped as f64 / examined as f64 };
                eprintln!(
                    "Removed {} of {} k-mer windows as low-complexity ({:.2}%)",
                    skipped, examined, percent
                );
            }

            if stats_only {
                // kmer_stats_out is guaranteed Some here -- clap's
                // `requires = "kmer_stats_out"` enforces it.
                let kmer_stats_out =
                    kmer_stats_out.expect("clap requires kmer_stats_out with stats_only");
                index.save_state_with_kmer_stats(Some(&kmer_stats_out))?;
                drop(index);
                drop(scratch);
                eprintln!("Stats-only run completed successfully (no index persisted).");
            } else {
                // Enable compactions for better read performance
                eprintln!("Optimizing database for read operations...");
                index.enable_compactions()?;

                // The rule goes in before the index is saved, so a failed --kmer-stats-out
                // write cannot leave a finished index that stores the default rule
                // `ProteomeIndex::new` wrote, when another rule was asked for.
                index.put_pr_same_rule(pr_same_from)?;
                eprintln!("Pr(same class) rule stored in the index: {pr_same_from}");
                // Save the index state for loading
                index.save_state_with_kmer_stats(kmer_stats_out.as_deref())?;

                if let Some(scoring) = scoring {
                    let settings = KaCalibrationSettings {
                        scoring,
                        null: ka_null,
                        reference: ka_reference,
                        reference_shuffles: ka_reference_shuffles,
                        n_queries: ka_queries,
                        seed: ka_seed,
                        constants: ka_constants
                            .unwrap_or(calibration_defaults(effective_moltype).constants),
                        area: ka_area
                            .unwrap_or_else(|| calibration_defaults(effective_moltype).area),
                        fit_from: ka_fit_from,
                    };
                    calibrate_index(index, settings, ka_survival_out.as_deref())?;
                } else {
                    eprintln!(
                        "Skipping the Karlin-Altschul fit (--ka-queries 0); a search will \
                         have to fit r_database and K itself or be given --ka-k. A later \
                         `kmerseek calibrate` counts places as `residues` unless given \
                         --ka-area."
                    );
                }

                eprintln!("Indexing completed successfully!");
                eprintln!("Database saved to: {}", output_path.display());
            }
        }
        Commands::Search {
            query,
            target,
            output,
            ksize,
            alphabet,
            threshold,
            min_shared_kmers,
            max_kmer_targets,
            max_shared_kmer_pvalue,
            max_evalue,
            remove_low_complexity: remove_low_complexity_arg,
            extend_mismatch_penalty,
            extend_xdrop,
            ka_k,
            ka_r_database,
            ka_queries,
            ka_seed,
            ka_null,
            ka_reference,
            ka_constants,
            ka_reference_shuffles,
            ka_fit_from,
            chain_max_gap,
            chain_max_shift,
            pr_same_from,
            seg_mask,
            verbose,
            query_is_index,
            batch_size,
        } => {
            // The flags need no index, so a bad one fails before the target is opened.
            check_extension_flags(extend_mismatch_penalty, extend_xdrop)?;

            eprintln!("Searching query sequences against target database");
            eprintln!("Query: {}", query.display());
            eprintln!("Target: {}", target.display());

            // Reject bad values before any index is opened, so a typo fails at once.
            if let Some(k) = ka_k {
                if k <= 0.0 || !k.is_finite() {
                    return Err(anyhow::anyhow!(
                        "--ka-k must be positive and finite (got {k}); K is the fraction of the m x n \
                         cells that can start a region"
                    )
                    .into());
                }
            }
            if let Some(r) = ka_r_database {
                if r <= 0.0 || !r.is_finite() {
                    return Err(anyhow::anyhow!(
                        "--ka-r-database must be positive and finite (got {r}); it \
                         multiplies every pair's lambda"
                    )
                    .into());
                }
            }

            // Autodetect parameters from the target database
            eprintln!("Autodetecting parameters from target database...");
            let (detected_ksize, detected_scaled, detected_moltype) =
                ProteomeIndex::get_index_parameters(&target)?;

            // Validate and assign all parameters
            // WHY: This method centralizes parameter validation logic, making the main search
            // command handler much easier to read. It validates that user-provided parameters
            // match the database, or uses detected values if not provided. This is idiomatic
            // Rust - we extract complex logic into well-named methods for clarity.
            let (final_ksize, final_scaled, final_alphabet) = validate_and_assign_parameters(
                ksize,
                alphabet,
                detected_ksize,
                detected_scaled,
                &detected_moltype,
            )?;

            eprintln!("\n---\nUsing parameters:");
            eprintln!("  K-mer size: {} (detected: {})", final_ksize, detected_ksize);
            eprintln!("  Scaled: {} (detected: {})", final_scaled, detected_scaled);
            eprintln!("  Alphabet: {:?} (detected: {})", final_alphabet, detected_moltype);

            eprintln!("  Threshold: {}", threshold);
            eprintln!("  Minimum shared k-mers: {}", min_shared_kmers);
            eprintln!("  Maximum E-value: {}", max_evalue);
            eprintln!("  Verbose output: {}", verbose);
            eprintln!("  Query is pre-indexed: {}\n---", query_is_index);

            use kmerseek::search::SearchFilters;
            let filters = SearchFilters {
                threshold,
                min_shared_kmers,
                max_evalue,
                max_kmer_targets,
                max_shared_kmer_pvalue,
            };

            // Check if query and target are the same database (all-vs-all search)
            // WHY: RocksDB doesn't allow the same database to be opened twice by the same process.
            // When doing an all-vs-all search (query == target), we need to reuse the same database
            // instance instead of opening it twice. This prevents "No locks available" errors.
            let is_all_vs_all = if query_is_index {
                // Compare paths using canonicalize to handle symlinks and relative paths
                let query_path = query.canonicalize().ok().unwrap_or_else(|| query.clone());
                let target_path = target.canonicalize().ok().unwrap_or_else(|| target.clone());
                query_path == target_path
            } else {
                false
            };

            if seg_mask && final_scaled > 1 {
                return Err(anyhow::anyhow!(
                    "--seg-mask needs an index built at --scaled 1 (this one is {final_scaled})"
                )
                .into());
            }

            // Load the target database
            eprintln!("Loading target database...");
            let mut searcher = {
                let _timer = Timer::start(Step::LoadIndex);
                ProteinSearcher::load(&target)?
            };
            let stored_fits = searcher.index().ka_calibrations()?;
            let extension_given = extend_mismatch_penalty.is_some() || extend_xdrop.is_some();
            note_missing_rule_or_fit(
                &searcher,
                pr_same_from.is_some(),
                extension_given,
                &stored_fits,
            )?;
            let pr_same_from = pr_same_from.or(searcher.index_pr_same_rule()).unwrap_or_default();
            searcher.set_pr_same_scope(pr_same_from)?;
            searcher.set_seg_mask(seg_mask);
            eprintln!(
                "  Pr(same class) from: {pr_same_from}; SEG mask: {}",
                if seg_mask { "on" } else { "off" }
            );
            warn_on_rule_mismatch(&searcher, &stored_fits);
            let scoring = extension_scoring(extend_mismatch_penalty, extend_xdrop, &stored_fits)?;
            if let Some(scoring) = scoring {
                eprintln!(
                    "  Seed extension: mismatch penalty {}, give-up margin {}, chain gap {} shift {}",
                    scoring.mismatch_penalty, scoring.xdrop, chain_max_gap, chain_max_shift
                );
                let explicit =
                    ka_k.map(|k| KaParams { k, r_database: ka_r_database.unwrap_or(1.0) });
                let settings = KaCalibrationSettings {
                    scoring,
                    null: ka_null,
                    reference: ka_reference,
                    reference_shuffles: ka_reference_shuffles,
                    n_queries: ka_queries,
                    seed: ka_seed,
                    constants: ka_constants
                        .unwrap_or(calibration_defaults(searcher.index().moltype()).constants),
                    area: searcher.index().stored_ka_area(scoring)?,
                    fit_from: ka_fit_from,
                };
                let (ka, source) = searcher.resolve_ka(explicit, settings)?;
                match ka {
                    Some(ka) => eprintln!(
                        "  Karlin-Altschul: K {:.4}, r_database {:.3} ({source})",
                        ka.k, ka.r_database
                    ),
                    None => eprintln!("  Karlin-Altschul: {source}"),
                }
                if let Some(line) = searcher.search_area_line(&source) {
                    eprintln!("  {line}");
                }
                if let KaSource::Index(fit, constants) | KaSource::Fitted(fit, constants) = &source
                {
                    eprintln!("  {}", constants.log_line(fit.ka_params()));
                    if let Some(warning) = short_fit_warning(fit, constants.constants_source) {
                        eprintln!("  {warning}");
                    }
                }
                searcher.set_extension(Some(ExtensionParams {
                    scoring,
                    ka,
                    chain_max_gap,
                    chain_max_shift,
                }));
            } else {
                eprintln!("  Seed extension: off (regions are exact runs)");
            }

            // Build query sketches the same way the target index was built.
            // WHY: if the index dropped low-complexity k-mers but queries keep them,
            // those k-mers match nothing yet still count toward the query cardinality,
            // deflating containment (intersection / query_size) for exactly the queries
            // that contain low-complexity regions.
            let index_removed = searcher.index().remove_low_complexity();
            let remove_low_complexity = remove_low_complexity_arg.unwrap_or(index_removed);

            eprintln!(
                "  Index: low-complexity k-mers were {} when it was built",
                if index_removed { "REMOVED" } else { "KEPT" }
            );
            eprintln!(
                "  This search: low-complexity k-mers are {} from query sketches ({})",
                if remove_low_complexity { "REMOVED" } else { "KEPT" },
                if remove_low_complexity_arg.is_some() {
                    "--remove-low-complexity"
                } else {
                    "matching the index"
                }
            );
            if remove_low_complexity != index_removed {
                eprintln!(
                    "  WARNING: this disagrees with the index. Containment is \
                     intersection / query_size, so k-mers present on only one side \
                     still count toward the denominator and skew scores."
                );
            }
            eprintln!(
                "  Index built by kmerseek: {}",
                searcher.index().kmerseek_version().unwrap_or("unknown (pre-versioning index)")
            );

            // Perform search - use optimized all-vs-all method if query == target
            let search_results = if is_all_vs_all {
                // Use optimized all-vs-all search that avoids cloning signatures
                // WHY: When query == target, we can use a specialized method that works directly
                // with references from the index, avoiding expensive clones. This is much more
                // memory-efficient for large databases and automatically skips self-matches.
                eprintln!(
                    "Detected all-vs-all search (query == target), using optimized search method..."
                );
                eprintln!("Skipping self-matches (comparing MD5 sums)...");
                searcher.search_all_vs_all(&filters)?
            } else if query_is_index {
                // Load pre-indexed query database
                eprintln!("Loading pre-indexed query database...");
                let query_index = ProteomeIndex::load(&query)?;
                // Sketches from two indexes are compared as they are, so the two must agree
                // on every sketch parameter. A scaled mismatch would otherwise reach
                // find_matched_regions, which asserts it.
                let query_params =
                    (query_index.ksize(), query_index.scaled(), query_index.moltype());
                let target_params = (final_ksize, final_scaled, detected_moltype.as_str());
                if query_params != target_params {
                    return Err(IndexError::ValidationError {
                        message: format!(
                            "Query index (ksize={}, scaled={}, alphabet={}) was not built with \
                             the target's parameters (ksize={}, scaled={}, alphabet={})",
                            query_params.0,
                            query_params.1,
                            query_params.2,
                            target_params.0,
                            target_params.1,
                            target_params.2,
                        ),
                    });
                }
                let query_signatures: Vec<_> = query_index
                    .get_signatures()
                    .iter()
                    .map(|entry| entry.value().clone())
                    .collect();

                if query_signatures.is_empty() {
                    eprintln!("No query signatures found!");
                    return Ok(());
                }

                eprintln!("Found {} query signatures", query_signatures.len());
                eprintln!("Performing comprehensive search...");
                searcher.search(&query_signatures, &filters)?
            } else {
                // Stream queries from FASTA, writing CSV results as we go
                eprintln!("Streaming query sequences from FASTA...");
                use kmerseek::search::SearchResultCsv;
                use kmerseek::sketch::ProteinSketch;
                use needletail::parse_fastx_file;

                // First pass: build query-proteome k-mer frequencies for joint_kmer_freq. Also
                // counts the total number of queries up front. That count is attached to each
                // result as run_n_queries (see SearchResult::run_n_queries) and is not used in
                // any correction.
                eprintln!("First pass: scanning query proteome for k-mer frequencies...");
                let mut total_queries: usize = 0;
                {
                    use std::collections::HashMap;
                    let mut qfreqs: HashMap<u64, usize> = HashMap::new();
                    let mut freq_reader = parse_fastx_file(&query)
                        .map_err(|e| anyhow::anyhow!("Failed to parse query FASTA: {}", e))?;
                    while let Some(record) = freq_reader.next() {
                        let record =
                            record.map_err(|e| anyhow::anyhow!("FASTA parse error: {}", e))?;
                        let sequence = std::str::from_utf8(&record.seq())
                            .map_err(|e| anyhow::anyhow!("Invalid UTF-8: {}", e))?
                            .to_uppercase();
                        let name = std::str::from_utf8(record.id())
                            .map_err(|e| anyhow::anyhow!("Invalid UTF-8: {}", e))?;
                        let mut sig = ProteinSketch::new(
                            name,
                            final_ksize,
                            final_scaled,
                            final_alphabet.into(),
                        )?;
                        sig.set_remove_low_complexity(remove_low_complexity);
                        sig.add_protein(&sequence, true)?;
                        for min in sig.signature().minhash.mins() {
                            *qfreqs.entry(min).or_insert(0) += 1;
                        }
                        total_queries += 1;
                    }
                    eprintln!(
                        "First pass complete: {} query sequences, {} unique k-mers",
                        total_queries,
                        qfreqs.len()
                    );
                    searcher.set_query_frequencies(qfreqs, total_queries);
                }

                let mut reader = parse_fastx_file(&query)
                    .map_err(|e| anyhow::anyhow!("Failed to parse query FASTA: {}", e))?;

                // Create CSV writer up front so we stream rows as they're found
                let mut csv_writer: Box<dyn std::io::Write> = if let Some(ref output_path) = output
                {
                    eprintln!("Streaming results to: {}", output_path.display());
                    Box::new(std::io::BufWriter::new(std::fs::File::create(output_path)?))
                } else {
                    Box::new(std::io::BufWriter::new(std::io::stdout()))
                };
                let mut writer = csv::Writer::from_writer(&mut csv_writer);

                let mut query_count = 0u64;
                let mut match_count = 0u64;
                let mut row_count = 0u64;

                let progress = indicatif::ProgressBar::new_spinner();
                progress.set_style(
                    indicatif::ProgressStyle::with_template(
                        "{spinner:.green} [{elapsed_precise}] {msg}",
                    )
                    .unwrap()
                    .tick_chars("⠁⠂⠄⡀⢀⠠⠐⠈ "),
                );
                progress.enable_steady_tick(std::time::Duration::from_millis(250));

                // Process queries in parallel batches: `batch_size` queries searched in parallel
                // (par_iter), then results written to CSV sequentially.
                // Larger batches = better CPU utilization; smaller = lower peak memory.
                use rayon::prelude::*;
                let mut batch: Vec<ProteinSketch> = Vec::with_capacity(batch_size);

                // Helper closure: process one batch and write results to CSV
                let process_batch = |batch: &[ProteinSketch],
                                     writer: &mut csv::Writer<&mut Box<dyn std::io::Write>>,
                                     match_count: &mut u64,
                                     row_count: &mut u64|
                 -> anyhow::Result<()> {
                    // Search all queries in this batch in parallel. Results failing `filters`
                    // are never included (see SearchFilters), so no post-hoc filtering needed here.
                    let batch_results: Vec<Vec<kmerseek::search::SearchResult>> = batch
                        .par_iter()
                        .map(|q| searcher.search_one(q, &filters, total_queries))
                        .collect();

                    // Write results sequentially (preserves per-query ordering within batch)
                    let _timer = Timer::start(Step::WriteCsv);
                    for results in &batch_results {
                        for result in results {
                            *match_count += 1;
                            for region in &result.matched_regions {
                                let csv_row = SearchResultCsv::from_result_and_region(
                                    result,
                                    region,
                                    remove_low_complexity,
                                );
                                writer.serialize(&csv_row)?;
                                *row_count += 1;
                            }
                        }
                    }
                    writer.flush()?;
                    Ok(())
                };

                while let Some(record) = reader.next() {
                    let record = record.map_err(|e| anyhow::anyhow!("FASTA parse error: {}", e))?;
                    let sequence = std::str::from_utf8(&record.seq())
                        .map_err(|e| anyhow::anyhow!("Invalid UTF-8 in sequence: {}", e))?
                        .to_uppercase();
                    let name = std::str::from_utf8(record.id())
                        .map_err(|e| anyhow::anyhow!("Invalid UTF-8 in name: {}", e))?;

                    let mut query_sig =
                        ProteinSketch::new(name, final_ksize, final_scaled, final_alphabet.into())?;
                    query_sig.set_remove_low_complexity(remove_low_complexity);
                    query_sig.add_protein(&sequence, true)?;
                    batch.push(query_sig);

                    if batch.len() >= batch_size {
                        process_batch(&batch, &mut writer, &mut match_count, &mut row_count)?;
                        query_count += batch.len() as u64;
                        batch.clear();
                        progress.set_message(format!(
                            "{} queries | {} matches | {} rows written | {:.1} queries/sec",
                            query_count,
                            match_count,
                            row_count,
                            query_count as f64 / progress.elapsed().as_secs_f64(),
                        ));
                    }
                }

                // Process final partial batch
                if !batch.is_empty() {
                    process_batch(&batch, &mut writer, &mut match_count, &mut row_count)?;
                    query_count += batch.len() as u64;
                }

                writer.flush()?;
                drop(writer);
                drop(csv_writer);

                progress.finish_with_message(format!(
                    "Done! {} queries | {} matches | {} rows | {:.1} queries/sec",
                    query_count,
                    match_count,
                    row_count,
                    query_count as f64 / progress.elapsed().as_secs_f64(),
                ));

                eprintln!("\n=== Search Summary ===");
                eprintln!("Total queries: {}", query_count);
                eprintln!("Total matches: {}", match_count);
                eprintln!("Total CSV rows: {}", row_count);
                profile::report();
                return Ok(());
            };

            // search() / search_all_vs_all() already applied `filters` internally, so
            // search_results only contains matches that passed threshold/min_shared_kmers and
            // whose lowest region_evalue is at most --max-evalue.
            let filtered_results = search_results;

            eprintln!(
                "Found {} matches above threshold {} with at least {} shared k-mers and \
                 region E-value <= {}",
                filtered_results.len(),
                threshold,
                min_shared_kmers,
                max_evalue
            );

            use kmerseek::search::SearchResultCsv;
            if let Some(output_path) = output {
                eprintln!("Writing results to: {}", output_path.display());
                let mut writer = csv::Writer::from_path(output_path)?;

                for result in &filtered_results {
                    for region in &result.matched_regions {
                        let csv_row = SearchResultCsv::from_result_and_region(
                            result,
                            region,
                            remove_low_complexity,
                        );
                        writer.serialize(&csv_row)?;
                    }
                }

                writer.flush()?;
            } else {
                let mut writer = csv::Writer::from_writer(std::io::stdout());

                for result in &filtered_results {
                    for region in &result.matched_regions {
                        let csv_row = SearchResultCsv::from_result_and_region(
                            result,
                            region,
                            remove_low_complexity,
                        );
                        writer.serialize(&csv_row)?;
                    }
                }

                writer.flush()?;
            }

            eprintln!("\n=== Search Summary ===");
            eprintln!("Total matches found: {}", filtered_results.len());
            if !filtered_results.is_empty() {
                let avg_containment: f64 =
                    filtered_results.iter().map(|r| r.containment).sum::<f64>()
                        / filtered_results.len() as f64;
                let avg_tfidf: f64 = filtered_results.iter().map(|r| r.query_tfidf).sum::<f64>()
                    / filtered_results.len() as f64;
                let avg_database_kmer_freq: f64 =
                    filtered_results.iter().map(|r| r.mean_matched_kmer_freq).sum::<f64>()
                        / filtered_results.len() as f64;

                eprintln!("Average containment: {:.6}", avg_containment);
                eprintln!("Average TF-IDF: {:.6}", avg_tfidf);
                eprintln!("Average database k-mer frequency: {:.6}", avg_database_kmer_freq);
            }
        }
        Commands::Calibrate {
            target,
            extend_mismatch_penalty,
            extend_xdrop,
            ka_queries,
            ka_seed,
            ka_null,
            pr_same_from,
            ka_reference,
            ka_reference_shuffles,
            ka_constants,
            ka_area,
            ka_fit_from,
            ka_survival_out,
        } => {
            // --ka-queries 0 fits nothing: it only counts the class composition, so a flag
            // that sets up a fit is refused, and the rule is not checked. A bad penalty
            // fails before the index is opened.
            if ka_queries == 0 {
                let calibrate = matches.subcommand_matches("calibrate").expect("calibrate");
                refuse_fit_only_flags(calibrate)?;
                eprintln!("Opening index {} read-write", target.display());
                return store_class_counts_only(&ProteomeIndex::open_for_calibration(&target)?);
            }
            let scoring = ExtensionScoring::new(extend_mismatch_penalty, extend_xdrop)
                .map_err(|message| anyhow::anyhow!(message))?;
            eprintln!("Opening index {} read-write", target.display());
            let index = ProteomeIndex::open_for_calibration(&target)?;
            check_calibrate_rule(pr_same_from, index.pr_same_rule()?)?;
            let settings = KaCalibrationSettings {
                scoring,
                null: ka_null,
                reference: ka_reference,
                reference_shuffles: ka_reference_shuffles,
                n_queries: ka_queries,
                seed: ka_seed,
                constants: ka_constants.unwrap_or(calibration_defaults(index.moltype()).constants),
                area: match ka_area {
                    Some(area) => area,
                    None => index.stored_ka_area(scoring)?,
                },
                fit_from: ka_fit_from,
            };
            calibrate_index(index, settings, ka_survival_out.as_deref())?;
        }
        Commands::Pair { query, target, query_name, target_name, output, ksize, alphabet } => {
            run_pair(&query, &target, query_name, target_name, output, ksize, alphabet.into())?;
        }
    }

    Ok(())
}

/// `kmerseek calibrate --ka-queries 0`: count the database's class composition and store
/// it when the index has none it can use, and change nothing else.
fn store_class_counts_only(index: &ProteomeIndex) -> IndexResult<()> {
    match index.class_composition() {
        StoredComposition::Missing => index.count_and_store_class_counts(),
        StoredComposition::Empty => {
            eprintln!("The index holds no sequences, so there are no classes to count.");
            Ok(())
        }
        StoredComposition::Shares(_) => {
            eprintln!(
                "The index already stores its class counts; nothing to do (--ka-queries 0 \
                 fits nothing)."
            );
            Ok(())
        }
    }
}

fn run_pair(
    query: &Path,
    target: &Path,
    query_name: Option<String>,
    target_name: Option<String>,
    output: Option<PathBuf>,
    ksize: u32,
    moltype: &str,
) -> IndexResult<()> {
    let query = pair::read_record(query, query_name.as_deref())?;
    let target = pair::read_record(target, target_name.as_deref())?;
    let report = pair::compare_pair(&query, &target, ksize, moltype)?;
    eprintln!(
        "{} shared {}-mers in {} matched regions ({})",
        report.shared_kmers.len(),
        report.ksize,
        report.regions.len(),
        report.moltype
    );
    let json = report.to_json()?;
    match output {
        Some(path) => std::fs::write(&path, json)?,
        None => println!("{json}"),
    }
    Ok(())
}

fn assign_encoding(
    alphabet: ProteinAlphabet,
    detected_moltype: &str,
) -> kmerseek::errors::IndexResult<ProteinAlphabet> {
    // Convert detected moltype string to enum
    // WHY: We need to compare the user-provided encoding with the detected encoding.
    // The detected encoding comes from the database as a string, so we convert it to
    // the enum type for comparison.
    // Indexes built before class counts were added to the HP names store the old
    // "hp_<name>" moltype. Alphabet::from_moltype() still parses those, so normalizing
    // here lets the lookup below deal only in current names.
    let canonical = MolType::new(detected_moltype)
        .map(|moltype| moltype.get().to_string())
        .unwrap_or_else(|_| detected_moltype.to_string());

    let detected_alphabet = match Alphabet::from_moltype(&canonical) {
        Some(alphabet) => ProteinAlphabet::from(alphabet),
        None => {
            return Err(kmerseek::errors::IndexError::ValidationError {
                message: format!(
                    "Unknown alphabet in database: {}. Expected one of: {}",
                    detected_moltype,
                    Alphabet::moltype_names()
                ),
            });
        }
    };

    // Validate encoding: if user provided encoding doesn't match database, error
    // WHY: The database encoding is authoritative. If the user explicitly provides
    // an encoding that doesn't match, that's an error. This prevents silent failures
    // where searches would produce incorrect results. However, since encoding has
    // a default value, we can't distinguish "user specified" from "using default",
    // so we only error if it's clearly wrong (not the default and doesn't match).
    // In practice, users should not specify --alphabet and let it autodetect.
    if alphabet != detected_alphabet && alphabet != ProteinAlphabet::Protein {
        // User explicitly provided a non-default encoding that doesn't match
        return Err(kmerseek::errors::IndexError::ValidationError {
            message: format!(
                "Alphabet mismatch: database was built with {}, but you specified \
                 --alphabet={:?}.\n\
                 The alphabet must match the database. Remove --alphabet to use the database \
                 value ({:?}).",
                detected_moltype, alphabet, detected_alphabet
            ),
        });
    }

    Ok(detected_alphabet)
}

/// Validate and assign search parameters from user input and database detection
///
/// WHY: This function centralizes the parameter validation logic, making the main search
/// command handler easier to read. It validates that user-provided parameters match the
/// database (which is authoritative), or uses detected values if not provided. This follows
/// idiomatic Rust patterns: extract complex logic into well-named functions, validate
/// preconditions, and provide clear error messages.
///
/// # Arguments
/// * `user_ksize` - User-provided ksize (None if not specified)
/// * `user_encoding` - User-provided encoding (may be default value)
/// * `detected_ksize` - Ksize detected from database
/// * `detected_scaled` - Scaled detected from database
/// * `detected_moltype` - Moltype detected from database (as string)
///
/// # Returns
/// Tuple of (final_ksize, final_scaled, final_alphabet) or ValidationError if mismatch
fn validate_and_assign_parameters(
    user_ksize: Option<u32>,
    user_encoding: ProteinAlphabet,
    detected_ksize: u32,
    detected_scaled: u32,
    detected_moltype: &str,
) -> IndexResult<(u32, u32, ProteinAlphabet)> {
    // Validate and assign ksize: use detected if not provided, error if mismatch
    // WHY: The database parameters are authoritative. If the user explicitly provides
    // a ksize that doesn't match, that's an error (they're trying to search with wrong
    // parameters). If they don't provide ksize, we use the detected value. This is
    // idiomatic Rust - we validate preconditions and fail fast with clear error messages.
    let final_ksize = match user_ksize {
        Some(ksize) if ksize != detected_ksize => {
            return Err(kmerseek::errors::IndexError::ValidationError {
                message: format!(
                    "K-mer size mismatch: database has ksize={}, but you specified --ksize={}.\n\
                    The ksize must match the database. Remove --ksize to use the database value ({}).",
                    detected_ksize, ksize, detected_ksize
                ),
            });
        }
        Some(ksize) => {
            // User provided ksize and it matches - use it (though it's the same as detected)
            ksize
        }
        None => {
            // User didn't provide ksize - use detected value
            eprintln!(
                "Using detected ksize: {} (not specified, using database value)",
                detected_ksize
            );
            detected_ksize
        }
    };

    // Query sketches must use the database's scaled factor, or the FracMinHash cutoffs
    // disagree and shared k-mers go unseen. There is no --scaled on search, so the
    // detected value is the only one.
    let final_scaled = detected_scaled;

    // Validate and assign encoding
    let final_alphabet = assign_encoding(user_encoding, detected_moltype)?;

    Ok((final_ksize, final_scaled, final_alphabet))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A finite positive cutoff and an uncapped search are valid; invalid numbers must
    /// fail at argument parsing rather than silently remove every hit.
    #[test]
    fn max_evalue_accepts_positive_values_and_rejects_invalid_caps() {
        for value in ["0.001", "10", "inf"] {
            assert!(parse_max_evalue(value).is_ok(), "{value}");
        }
        for value in ["0", "-1", "NaN", "-inf", "not-a-number"] {
            assert!(parse_max_evalue(value).is_err(), "{value}");
        }
    }

    /// Every alphabet the library knows has a `--alphabet` value that maps back to it.
    #[test]
    fn every_alphabet_has_a_cli_value() {
        for alphabet in Alphabet::all() {
            assert_eq!(Alphabet::from(ProteinAlphabet::from(*alphabet)), *alphabet);
        }
        assert_eq!(ProteinAlphabet::value_variants().len(), Alphabet::all().len());
    }

    /// An index built with each alphabet is read back as that alphabet.
    #[test]
    fn assign_encoding_reads_every_stored_moltype() {
        for alphabet in Alphabet::all() {
            let detected = assign_encoding(ProteinAlphabet::Protein, alphabet.to_moltype());
            assert_eq!(Alphabet::from(detected.unwrap()), *alphabet);
        }
    }

    /// Adding an alphabet must not need a hand edit to this message.
    #[test]
    fn unknown_alphabet_error_names_every_alphabet() {
        let message =
            assign_encoding(ProteinAlphabet::Protein, "not_an_alphabet").unwrap_err().to_string();
        for alphabet in Alphabet::all() {
            assert!(message.contains(alphabet.to_moltype()), "{message}");
        }
    }
}
