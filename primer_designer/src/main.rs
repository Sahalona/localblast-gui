mod design;
mod metrics;
mod spec;

use clap::{Parser, Subcommand};
use design::{
    cluster_candidates, cluster_pairs, design_primers, design_sgrnas,
    select_window_reps_specialized, PrimerCandidate, PrimerPair, SgRnaCandidate,
};
use spec::{count_single_primer_off_targets, has_high_risk_off_target};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use rayon::prelude::*;
use std::path::Path;
use std::sync::OnceLock;
use std::sync::Mutex;

static BLAST_RAW_OUTPUT: OnceLock<Mutex<String>> = OnceLock::new();

fn get_blast_raw_output() -> &'static Mutex<String> {
    BLAST_RAW_OUTPUT.get_or_init(|| Mutex::new(String::new()))
}

#[derive(Parser, Debug)]
#[command(name = "primer_designer")]
#[command(about = "Independent primer and sgRNA design CLI tool in Rust", long_about = None)]
struct Cli {
    #[arg(long, default_value = "info", help = "Log level (debug, info, warn, error)")]
    loglevel: String,

    #[arg(long, help = "Path to the blastn executable")]
    blastn_path: Option<String>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand, Debug)]
enum Commands {
    /// Run the entire design process, including physical checks, multiple shifted rounds, and BLAST specificity checks.
    Design {
        #[arg(long, help = "Path to the input configuration JSON file")]
        input: String,
        #[arg(long, help = "Path to write the final designed output JSON file")]
        output: String,
        #[arg(long, help = "Path to the blastn executable")]
        blastn_path: Option<String>,
    },
    /// Design candidates and generate Batch 1 queries for BLAST.
    DesignCandidates {
        #[arg(long, help = "Path to the input configuration JSON file")]
        input: String,
        #[arg(long, help = "Path to write the Batch 1 BLAST query JSON file")]
        output_query: String,
        #[arg(long, help = "Path to write the intermediate state JSON file")]
        output_state: String,
    },
    /// Evaluate Batch 1 BLAST results, check specificity, and generate Batch 2 queries if needed.
    EvaluateBatch1 {
        #[arg(long, help = "Path to the intermediate state JSON file")]
        state: String,
        #[arg(long, help = "Path to the Batch 1 BLAST hits JSON file")]
        blast: String,
        #[arg(long, help = "Path to write the Batch 2 BLAST query JSON file")]
        output_query_b2: String,
        #[arg(long, help = "Path to write the current design results JSON file")]
        output_results: String,
        #[arg(long, help = "Path to write the updated intermediate state JSON file")]
        output_state: String,
    },
    /// Evaluate Batch 2 BLAST results and output the final sorted design results.
    Finalize {
        #[arg(long, help = "Path to the updated intermediate state JSON file")]
        state: String,
        #[arg(long, help = "Path to the Batch 2 BLAST hits JSON file")]
        blast_b2: String,
        #[arg(long, help = "Path to write the final design results JSON file")]
        output_results: String,
    },
}

fn default_high_risk_threshold() -> usize {
    8
}

fn default_max_3end_gc() -> usize {
    3
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
struct InputConfig {
    sequence: String,
    mode: String,
    min_len: usize,
    max_len: usize,
    min_tm: f64,
    opt_tm: f64,
    max_tm: f64,
    min_gc: f64,
    max_gc: f64,
    max_dimer: usize,
    min_product: usize,
    max_product: usize,
    max_tm_diff: f64,
    target_start: usize,
    target_end: usize,
    f_range: Option<(usize, usize)>,
    r_range: Option<(usize, usize)>,
    target_in_seg: Option<String>,
    run_specificity: bool,
    
    // Specificity target context coordinates
    target_subject_id: String,
    start_extract: i64,
    end_extract: i64,
    sbjct_min: i64,
    sbjct_max: i64,
    
    #[serde(default = "default_high_risk_threshold")]
    high_risk_threshold: usize,
    
    #[serde(default = "default_max_3end_gc")]
    max_3end_gc: usize,
    
    db_path: Option<String>,
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
struct QueryItem {
    id: String,
    seq: String,
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
struct State {
    mode: String,
    target_subject_id: String,
    start_extract: i64,
    end_extract: i64,
    sbjct_min: i64,
    sbjct_max: i64,
    opt_tm: f64,
    run_specificity: bool,
    
    // Original Pools
    #[serde(default)]
    sgrnas_pool: Vec<SgRnaCandidate>,
    #[serde(default)]
    f_pool: Vec<PrimerCandidate>,
    #[serde(default)]
    r_pool: Vec<PrimerCandidate>,
    #[serde(default)]
    pairs_pool: Vec<PrimerPair>,
    
    // Representative Selection
    #[serde(default)]
    sgrna_reps_b1: HashMap<usize, Vec<SgRnaCandidate>>,
    #[serde(default)]
    f_reps_b1: HashMap<usize, Vec<PrimerCandidate>>,
    #[serde(default)]
    r_reps_b1: HashMap<usize, Vec<PrimerCandidate>>,
    #[serde(default)]
    pairs_reps_b1: HashMap<usize, Vec<PrimerPair>>,
    
    // Valid Candidates So Far
    #[serde(default)]
    valid_sgrnas: Vec<SgRnaCandidate>,
    #[serde(default)]
    valid_forward: Vec<PrimerCandidate>,
    #[serde(default)]
    valid_reverse: Vec<PrimerCandidate>,
    #[serde(default)]
    valid_pairs: Vec<PrimerPair>,
    
    #[serde(default = "default_high_risk_threshold")]
    high_risk_threshold: usize,
    
    // Bookkeeping
    #[serde(default)]
    tested_seqs: HashSet<String>,
    #[serde(default)]
    b2_mapping_sgrna: HashMap<String, SgRnaCandidate>,
    #[serde(default)]
    b2_mapping_f: HashMap<String, PrimerCandidate>,
    #[serde(default)]
    b2_mapping_r: HashMap<String, PrimerCandidate>,
    #[serde(default)]
    b2_mapping_pairs: HashMap<String, PrimerPair>,
}

static mut LOG_LEVEL: usize = 1; // 0=debug, 1=info, 2=warn, 3=error

fn log_info(msg: &str) {
    unsafe {
        if LOG_LEVEL <= 1 {
            eprintln!("[INFO] {}", msg);
        }
    }
}

fn log_debug(msg: &str) {
    unsafe {
        if LOG_LEVEL == 0 {
            eprintln!("[DEBUG] {}", msg);
        }
    }
}

fn log_warn(msg: &str) {
    unsafe {
        if LOG_LEVEL <= 2 {
            eprintln!("[WARN] {}", msg);
        }
    }
}

fn log_error(msg: &str) {
    unsafe {
        if LOG_LEVEL <= 3 {
            eprintln!("[ERROR] {}", msg);
        }
    }
}

fn main() {
    let cli = Cli::parse();
    let level = match cli.loglevel.to_lowercase().as_str() {
        "debug" => 0,
        "info" => 1,
        "warn" => 2,
        "error" => 3,
        _ => 1,
    };
    unsafe {
        LOG_LEVEL = level;
    }
    if let Err(e) = run(cli) {
        log_error(&format!("{:?}", e));
        std::process::exit(1);
    }
}

use std::sync::atomic::{AtomicUsize, Ordering};
static ACTIVE_BLAST_COUNT: AtomicUsize = AtomicUsize::new(0);
static TEMP_FILE_COUNTER: AtomicUsize = AtomicUsize::new(0);

struct BlastGuard;
impl Drop for BlastGuard {
    fn drop(&mut self) {
        ACTIVE_BLAST_COUNT.fetch_sub(1, Ordering::SeqCst);
    }
}

fn run_blast_and_parse(
    sequences: &[String],
    blastn_path: &str,
    db_path: &str,
) -> Result<HashMap<String, Vec<serde_json::Value>>, Box<dyn std::error::Error>> {
    if sequences.is_empty() {
        return Ok(HashMap::new());
    }
    
    // Concurrency control to protect system performance (max 4 concurrent blasts)
    while ACTIVE_BLAST_COUNT.load(Ordering::SeqCst) >= 4 {
        std::thread::sleep(std::time::Duration::from_millis(50));
    }
    ACTIVE_BLAST_COUNT.fetch_add(1, Ordering::SeqCst);
    let _guard = BlastGuard;
    
    let mut temp_dir = std::env::temp_dir();
    let counter_val = TEMP_FILE_COUNTER.fetch_add(1, Ordering::SeqCst);
    let temp_name = format!("pd_blast_query_{}_{}.fasta", std::process::id(), counter_val);
    let temp_path = temp_dir.join(temp_name);
    
    let mut f = File::create(&temp_path)?;
    for (idx, seq) in sequences.iter().enumerate() {
        writeln!(f, ">Q_{}", idx)?;
        let cleaned: String = seq.chars().map(|c| {
            match c {
                'A'|'a'|'C'|'c'|'G'|'g'|'T'|'t'|'U'|'u'|'N'|'n' => c,
                _ => 'N'
            }
        }).collect();
        writeln!(f, "{}", cleaned)?;
    }
    drop(f);
    
    log_info(&format!("Running blastn search on {} query sequences...", sequences.len()));
    let cmd_output = std::process::Command::new(blastn_path)
        .arg("-query")
        .arg(&temp_path)
        .arg("-db")
        .arg(db_path)
        .arg("-task")
        .arg("blastn-short")
        .arg("-word_size")
        .arg("7")
        .arg("-evalue")
        .arg("1000")
        .arg("-outfmt")
        .arg("6 qseqid sseqid pident length mismatch gaps qstart qend sstart send evalue bitscore qlen nident qseq sseq")
        .output()?;
        
    let _ = std::fs::remove_file(&temp_path);
    
    if !cmd_output.status.success() {
        let err_msg = String::from_utf8_lossy(&cmd_output.stderr);
        return Err(format!("blastn failed: {}", err_msg).into());
    }
    
    let stdout_str = String::from_utf8_lossy(&cmd_output.stdout);
    if let Ok(mut raw) = get_blast_raw_output().lock() {
        raw.push_str(&stdout_str);
    }
    
    let mut result_map: HashMap<String, Vec<serde_json::Value>> = HashMap::new();
    for line in stdout_str.lines() {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 16 {
            continue;
        }
        let qseqid = cols[0].to_string();
        let sseqid = cols[1].to_string();
        let pident = cols[2].parse::<f64>().unwrap_or(0.0);
        let length = cols[3].parse::<usize>().unwrap_or(0);
        let mismatch = cols[4].parse::<usize>().unwrap_or(0);
        let gaps = cols[5].parse::<usize>().unwrap_or(0);
        let qstart = cols[6].parse::<usize>().unwrap_or(0);
        let qend = cols[7].parse::<usize>().unwrap_or(0);
        let sstart = cols[8].parse::<i64>().unwrap_or(0);
        let send = cols[9].parse::<i64>().unwrap_or(0);
        let evalue = cols[10].to_string();
        let bitscore = cols[11].parse::<f64>().unwrap_or(0.0);
        let qlen = cols[12].parse::<usize>().unwrap_or(0);
        let nident = cols[13].parse::<usize>().unwrap_or(0);
        let qseq = cols[14].to_string();
        let sseq = cols[15].to_string();
        
        let hit_val = serde_json::json!({
            "subject_id": sseqid,
            "q_start": qstart,
            "q_end": qend,
            "sstart": sstart,
            "send": send,
            "length": length,
            "nident": nident,
            "mismatch": mismatch,
            "gaps": gaps,
            "pident": pident,
            "evalue": evalue,
            "score_bits": bitscore,
            "bitscore": bitscore,
            "qlen": qlen,
            "qseq": qseq,
            "sseq": sseq,
        });
        
        result_map.entry(qseqid).or_default().push(hit_val);
    }
    
    let mut final_map = HashMap::new();
    for (idx, seq) in sequences.iter().enumerate() {
        let key = format!("Q_{}", idx);
        let hits = result_map.remove(&key).unwrap_or_default();
        final_map.insert(seq.clone(), hits);
    }
    
    Ok(final_map)
}

fn find_min_hits_region(
    profile: &[usize],
    range: (usize, usize),
    window_len: usize,
) -> usize {
    let mut min_val = usize::MAX;
    let mut best_start = range.0;
    if range.1 <= range.0 + window_len {
        return range.0;
    }
    for start in range.0..=(range.1 - window_len) {
        let sum: usize = profile[start..(start + window_len)].iter().sum();
        if sum < min_val {
            min_val = sum;
            best_start = start;
        }
    }
    best_start
}

fn count_off_target_amplifications(
    hits_f: &[serde_json::Value],
    hits_r: &[serde_json::Value],
    target_subject_id: &str,
    target_start: i64,
    target_end: i64,
    max_product_limit: i64,
) -> usize {
    let mut f_groups: HashMap<String, Vec<serde_json::Value>> = HashMap::new();
    let mut r_groups: HashMap<String, Vec<serde_json::Value>> = HashMap::new();
    
    for h in hits_f {
        if spec::check_primer_binding(h) {
            let sub_id = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("").to_string();
            f_groups.entry(sub_id).or_default().push(h.clone());
        }
    }
    for h in hits_r {
        if spec::check_primer_binding(h) {
            let sub_id = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("").to_string();
            r_groups.entry(sub_id).or_default().push(h.clone());
        }
    }
    
    let mut all_subjects = HashSet::new();
    for k in f_groups.keys() { all_subjects.insert(k.clone()); }
    for k in r_groups.keys() { all_subjects.insert(k.clone()); }
    
    let mut off_target_products = 0;
    
    for sub_id in all_subjects {
        let f_hits = match f_groups.get(&sub_id) {
            Some(v) => v,
            None => continue,
        };
        let r_hits = match r_groups.get(&sub_id) {
            Some(v) => v,
            None => continue,
        };
        
        struct Item {
            strand: char,
            min: i64,
            max: i64,
        }
        
        let mut f_processed = Vec::new();
        for fh in f_hits {
            let sstart = fh.get("sstart").and_then(|v| v.as_i64()).unwrap_or(0);
            let send = fh.get("send").and_then(|v| v.as_i64()).unwrap_or(0);
            let strand = if sstart <= send { '+' } else { '-' };
            f_processed.push(Item {
                strand,
                min: sstart.min(send),
                max: sstart.max(send),
            });
        }
        
        let mut r_processed = Vec::new();
        for rh in r_hits {
            let sstart = rh.get("sstart").and_then(|v| v.as_i64()).unwrap_or(0);
            let send = rh.get("send").and_then(|v| v.as_i64()).unwrap_or(0);
            let strand = if sstart <= send { '+' } else { '-' };
            r_processed.push(Item {
                strand,
                min: sstart.min(send),
                max: sstart.max(send),
            });
        }
        
        for f_item in &f_processed {
            for r_item in &r_processed {
                if f_item.strand == r_item.strand {
                    continue;
                }
                if f_item.strand == '+' && r_item.strand == '-' {
                    if f_item.min < r_item.max {
                        let p_len = r_item.max - f_item.min + 1;
                        if p_len >= 50 && p_len <= max_product_limit {
                            let mut is_target = false;
                            if sub_id == target_subject_id {
                                if !(r_item.max < target_start as i64 || f_item.min > target_end as i64) {
                                    is_target = true;
                                }
                            }
                            if !is_target {
                                off_target_products += 1;
                            }
                        }
                    }
                } else if f_item.strand == '-' && r_item.strand == '+' {
                    if r_item.min < f_item.max {
                        let p_len = f_item.max - r_item.min + 1;
                        if p_len >= 50 && p_len <= max_product_limit {
                            let mut is_target = false;
                            if sub_id == target_subject_id {
                                if !(f_item.max < target_start as i64 || r_item.min > target_end as i64) {
                                    is_target = true;
                                }
                            }
                            if !is_target {
                                off_target_products += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    
    off_target_products
}

fn check_blastn_executable(blastn_path: &str) -> Result<(), String> {
    match std::process::Command::new(blastn_path).arg("-version").output() {
        Ok(output) => {
            if output.status.success() {
                Ok(())
            } else {
                Err(format!(
                    "blastn version check returned exit code: {}",
                    output.status.code().unwrap_or(-1)
                ))
            }
        }
        Err(e) => Err(format!(
            "Failed to execute '{}': {}. \n\
             Please make sure NCBI BLAST+ is installed and its 'bin' directory is added to your PATH environment variable.\n\
             Alternatively, you can manually specify the blastn executable path using the '--blastn-path' option.",
            blastn_path, e
        )),
    }
}

fn run(cli: Cli) -> Result<(), Box<dyn std::error::Error>> {
    match cli.command {
        Commands::Design {
            input,
            output,
            blastn_path: sub_blastn,
        } => {
            let blastn_path = cli.blastn_path.clone().or(sub_blastn).unwrap_or_else(|| "blastn".to_string());
            let config_file = File::open(input)?;
            let mut config: InputConfig = serde_json::from_reader(config_file)?;
            config.sequence = config.sequence.to_uppercase();
            
            if config.run_specificity {
                if let Err(err_msg) = check_blastn_executable(&blastn_path) {
                    return Err(err_msg.into());
                }
            }
            
            let mut final_results = Vec::new();
            let mut final_sgrnas = Vec::new();
            let mut final_unlimited = serde_json::json!({"forward": [], "reverse": []});
            
            if config.mode == "sgrna" {
                let mut success = false;
                let first_round_sgrnas = std::sync::Mutex::new(Vec::new());
                
                // Step 1: Candidate generation for all 15 rounds in parallel (bidirectional shift)
                let round_candidates: Vec<(usize, usize, usize, Vec<SgRnaCandidate>, Vec<SgRnaCandidate>)> = (0..15).into_par_iter().map(|round| {
                    let round_signed = round as isize;
                    let shift = if round == 0 {
                        0
                    } else if round % 2 == 1 {
                        -((round_signed + 1) / 2) * 4
                    } else {
                        (round_signed / 2) * 4
                    };
                    
                    let shifted_target_start = (config.target_start as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                    let shifted_target_end = (config.target_end as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                    
                    let s_start = if config.target_in_seg.as_deref() == Some("must") {
                        shifted_target_start
                    } else {
                        0
                    };
                    let s_end = if config.target_in_seg.as_deref() == Some("must") {
                        Some(shifted_target_end.min(config.sequence.len()))
                    } else {
                        None
                    };
                    
                    let sgrnas = design_sgrnas(
                        &config.sequence,
                        config.min_len,
                        config.max_len,
                        config.min_gc,
                        config.max_gc,
                        s_start,
                        s_end,
                    );
                    
                    let mut reps = Vec::new();
                    if !sgrnas.is_empty() {
                        let clusters = crate::design::cluster_candidates(&sgrnas, |s| s.start, 30);
                        for cluster in &clusters {
                            let cluster_reps = crate::design::select_window_reps_specialized(
                                cluster,
                                |s| (s.tm - config.opt_tm).abs(),
                                |s| s.start,
                                3,
                            );
                            reps.extend(cluster_reps);
                        }
                    }
                    
                    (round, shifted_target_start, shifted_target_end, sgrnas, reps)
                }).collect();

                // Step 2: Global specificity BLAST (gather all unique sequences from all rounds)
                let mut blasted_hits = HashMap::new();
                if config.run_specificity {
                    let mut all_unique_seqs = HashSet::new();
                    for (_, _, _, _, reps) in &round_candidates {
                        for sg in reps {
                            all_unique_seqs.insert(sg.seq.clone());
                        }
                    }
                    
                    if !all_unique_seqs.is_empty() {
                        let seqs_to_blast: Vec<String> = all_unique_seqs.into_iter().collect();
                        match run_blast_and_parse(&seqs_to_blast, &blastn_path, config.db_path.as_deref().unwrap_or("blastn")) {
                            Ok(hits_map) => {
                                blasted_hits = hits_map;
                            }
                            Err(e) => {
                                log_error(&format!("Global Blast failed: {:?}", e));
                            }
                        }
                    }
                }
                
                let blasted_hits_ref = &blasted_hits;
                
                // Step 3: Run specificity check and finalize rounds in parallel using cache
                let round_results: Vec<Vec<SgRnaCandidate>> = round_candidates.into_par_iter().map(|(round, _, _, sgrnas, reps)| {
                    if round == 0 {
                        if let Ok(mut fr) = first_round_sgrnas.lock() {
                            *fr = sgrnas;
                        }
                    }
                    
                    if reps.is_empty() {
                        return Vec::new();
                    }
                    
                    log_info(&format!("Round {}: Evaluating sgRNA design candidates...", round + 1));
                    
                    if !config.run_specificity {
                        let mut sorted = reps.clone();
                        sorted.sort_by(|a, b| {
                            let a_gc_diff = (a.gc - 50.0).abs();
                            let b_gc_diff = (b.gc - 50.0).abs();
                            a_gc_diff.partial_cmp(&b_gc_diff).unwrap()
                                .then_with(|| b.tm.partial_cmp(&a.tm).unwrap())
                        });
                        return sorted;
                    }
                    
                    let mut round_valid = Vec::new();
                    for sg in &reps {
                        let hits = blasted_hits_ref.get(&sg.seq).cloned().unwrap_or_default();
                        let (off_cnt, _) = count_single_primer_off_targets(
                            &hits,
                            &config.target_subject_id,
                            config.start_extract,
                            config.end_extract,
                        );
                        let high_risk = has_high_risk_off_target(
                            &hits,
                            &config.target_subject_id,
                            config.start_extract,
                            config.end_extract,
                            sg.seq.len(),
                            config.high_risk_threshold,
                        );
                        if !high_risk {
                            let mut valid = sg.clone();
                            valid.hits = hits;
                            valid.off_target_sites = off_cnt;
                            round_valid.push(valid);
                        }
                    }
                    
                    round_valid.sort_by(|a, b| {
                        a.off_target_sites.cmp(&b.off_target_sites)
                            .then_with(|| {
                                let a_gc_diff = (a.gc - 50.0).abs();
                                  let b_gc_diff = (b.gc - 50.0).abs();
                                  a_gc_diff.partial_cmp(&b_gc_diff).unwrap()
                            })
                    });
                    round_valid
                }).collect();
                
                let mut final_results_all = Vec::new();
                for mut r in round_results {
                    final_results_all.append(&mut r);
                }
                
                let mut seen = HashSet::new();
                let mut deduped = Vec::new();
                for sg in final_results_all {
                    if !seen.contains(&sg.seq) {
                        seen.insert(sg.seq.clone());
                        deduped.push(sg);
                    }
                }
                
                let first_round_sgrnas_val = first_round_sgrnas.into_inner().unwrap_or_default();
                
                if !deduped.is_empty() {
                    deduped.sort_by(|a, b| {
                        a.off_target_sites.cmp(&b.off_target_sites)
                            .then_with(|| {
                                let a_gc_diff = (a.gc - 50.0).abs();
                                let b_gc_diff = (b.gc - 50.0).abs();
                                a_gc_diff.partial_cmp(&b_gc_diff).unwrap()
                            })
                    });
                    final_sgrnas = deduped;
                    success = true;
                }
                
                if config.run_specificity && !success {
                    log_warn("All 15 rounds failed. Initiating hit density profile fallback design...");
                    let mut profile = vec![0; config.sequence.len()];
                    for sg in &first_round_sgrnas_val {
                        if let Some(hits) = blasted_hits.get(&sg.seq) {
                            let mut sum_weight = 0.0;
                            for h in hits {
                                if crate::spec::check_primer_binding(h) {
                                    let mut is_target = false;
                                    let h_sub = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("");
                                    if h_sub == config.target_subject_id {
                                        let sstart = h.get("sstart").or_else(|| h.get("s_start")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let send = h.get("send").or_else(|| h.get("s_end")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let h_min = std::cmp::min(sstart, send);
                                        let h_max = std::cmp::max(sstart, send);
                                        if h_min >= (config.start_extract - 50) && h_max <= (config.end_extract + 50) && h_min > 0 {
                                            is_target = true;
                                        }
                                    }
                                    if !is_target {
                                        let bitscore = h.get("score_bits").or_else(|| h.get("bitscore")).and_then(|v| v.as_f64()).unwrap_or(20.0);
                                        let hr = has_high_risk_off_target(
                                            &[h.clone()],
                                            &config.target_subject_id,
                                            config.start_extract,
                                            config.end_extract,
                                            sg.seq.len(),
                                            config.high_risk_threshold,
                                        );
                                        let factor = if hr { 10.0 } else { 1.0 };
                                        sum_weight += bitscore * factor;
                                    }
                                }
                            }
                            if sum_weight > 0.0 {
                                for i in sg.start..sg.end {
                                    if i < profile.len() {
                                        profile[i] += sum_weight as usize;
                                    }
                                }
                            }
                        }
                    }
                    
                    let s_start = if config.target_in_seg.as_deref() == Some("must") {
                        config.target_start
                    } else {
                        0
                    };
                    let s_end = if config.target_in_seg.as_deref() == Some("must") {
                        Some(config.target_end)
                    } else {
                        None
                    };
                    let allowed_range = (s_start, s_end.unwrap_or(config.sequence.len()));
                    let best_start = find_min_hits_region(&profile, allowed_range, config.min_len);
                    
                    let mut local_start = if best_start >= 15 { best_start - 15 } else { 0 };
                    let mut local_end = (best_start + 15).min(config.sequence.len());
                    
                    let min_span = config.max_len.max(30);
                    if local_end - local_start < min_span {
                        let deficit = min_span - (local_end - local_start);
                        let left = deficit / 2;
                        let right = deficit - left;
                        if local_start >= left { local_start -= left; } else { local_start = 0; }
                        local_end = (local_end + right).min(config.sequence.len());
                    }
                    
                    let local_cands = design_sgrnas(
                        &config.sequence,
                        config.min_len,
                        config.max_len,
                        config.min_gc,
                        config.max_gc,
                        local_start,
                        Some(local_end),
                    );
                    
                    let mut reps = local_cands;
                    reps.truncate(15);
                    
                    let rep_seqs: Vec<String> = reps.iter().map(|s| s.seq.clone()).collect();
                    let hits_map = run_blast_and_parse(&rep_seqs, &blastn_path, config.db_path.as_deref().unwrap_or("blastn"))?;
                    
                    let mut evaluated = Vec::new();
                    for sg in &reps {
                        let hits = hits_map.get(&sg.seq).cloned().unwrap_or_default();
                        let (off_cnt, _) = count_single_primer_off_targets(
                            &hits,
                            &config.target_subject_id,
                            config.start_extract,
                            config.end_extract,
                        );
                        let high_risk = has_high_risk_off_target(
                            &hits,
                            &config.target_subject_id,
                            config.start_extract,
                            config.end_extract,
                            sg.seq.len(),
                            config.high_risk_threshold,
                        );
                        
                        let mut valid = sg.clone();
                        valid.hits = hits;
                        valid.off_target_sites = off_cnt;
                        let score = off_cnt + if high_risk { 100 } else { 0 };
                        evaluated.push((score, valid));
                    }
                    
                    evaluated.sort_by_key(|x| x.0);
                    final_sgrnas = evaluated.into_iter().map(|x| x.1).collect();
                }
            } else if config.mode == "unlimited" {
                let mut success = false;
                let mut valid_f = Vec::new();
                let mut valid_r = Vec::new();
                
                let first_round_f = std::sync::Mutex::new(Vec::new());
                let first_round_r = std::sync::Mutex::new(Vec::new());
                
                // Step 1: Candidate generation for all 15 rounds in parallel (bidirectional shift)
                let round_candidates: Vec<(usize, Vec<PrimerCandidate>, Vec<PrimerCandidate>, Vec<PrimerCandidate>, Vec<PrimerCandidate>)> = (0..15).into_par_iter().map(|round| {
                    let round_signed = round as isize;
                    let shift = if round == 0 {
                        0
                    } else if round % 2 == 1 {
                        -((round_signed + 1) / 2) * 4
                    } else {
                        (round_signed / 2) * 4
                    };
                    
                    let base_f_range = config.f_range.unwrap_or((0, config.target_start));
                    let base_r_range = config.r_range.unwrap_or((config.target_end, config.sequence.len()));
                    
                    let f_range = (
                        (base_f_range.0 as isize + shift).clamp(0, config.sequence.len() as isize) as usize,
                        (base_f_range.1 as isize + shift).clamp(0, config.sequence.len() as isize) as usize
                    );
                    let r_range = (
                        (base_r_range.0 as isize + shift).clamp(0, config.sequence.len() as isize) as usize,
                        (base_r_range.1 as isize + shift).clamp(0, config.sequence.len() as isize) as usize
                    );
                    
                    let f_range = if f_range.0 <= f_range.1 { f_range } else { (f_range.1, f_range.0) };
                    let r_range = if r_range.0 <= r_range.1 { r_range } else { (r_range.1, r_range.0) };
                    
                    if f_range.0 >= f_range.1 || r_range.0 >= r_range.1 {
                        return (round, Vec::new(), Vec::new(), Vec::new(), Vec::new());
                    }
                    
                    let f_pool = crate::design::generate_primer_candidates(
                        &config.sequence,
                        f_range,
                        config.min_len,
                        config.max_len,
                        config.min_tm,
                        config.max_tm,
                        config.min_gc,
                        config.max_gc,
                        config.max_dimer,
                        false,
                        config.max_3end_gc,
                    );
                    let r_pool = crate::design::generate_primer_candidates(
                        &config.sequence,
                        r_range,
                        config.min_len,
                        config.max_len,
                        config.min_tm,
                        config.max_tm,
                        config.min_gc,
                        config.max_gc,
                        config.max_dimer,
                        true,
                        config.max_3end_gc,
                    );
                    
                    let f_used = crate::design::select_diverse_candidates(&f_pool, config.opt_tm, f_range, 300, 48, 18);
                    let r_used = crate::design::select_diverse_candidates(&r_pool, config.opt_tm, r_range, 300, 48, 18);
                    
                    let mut f_reps = Vec::new();
                    let mut r_reps = Vec::new();
                    
                    if !f_used.is_empty() && !r_used.is_empty() {
                        let f_clusters = crate::design::cluster_candidates(&f_used, |p| p.start, 30);
                        let r_clusters = crate::design::cluster_candidates(&r_used, |p| p.start, 30);
                        
                        for cluster in &f_clusters {
                            let cluster_reps = crate::design::select_window_reps_specialized(
                                cluster,
                                |p| (p.tm - config.opt_tm).abs(),
                                |p| p.start,
                                3,
                            );
                            f_reps.extend(cluster_reps);
                        }
                        for cluster in &r_clusters {
                            let cluster_reps = crate::design::select_window_reps_specialized(
                                cluster,
                                |p| (p.tm - config.opt_tm).abs(),
                                |p| p.start,
                                3,
                            );
                            r_reps.extend(cluster_reps);
                        }
                    }
                    
                    (round, f_used, r_used, f_reps, r_reps)
                }).collect();

                // Step 2: Global specificity BLAST (gather all unique sequences from all rounds)
                let mut blasted_hits = HashMap::new();
                if config.run_specificity {
                    let mut all_unique_seqs = HashSet::new();
                    for (_, _, _, f_reps, r_reps) in &round_candidates {
                        for p in f_reps { all_unique_seqs.insert(p.seq.clone()); }
                        for p in r_reps { all_unique_seqs.insert(p.seq.clone()); }
                    }
                    
                    if !all_unique_seqs.is_empty() {
                        let seqs_to_blast: Vec<String> = all_unique_seqs.into_iter().collect();
                        match run_blast_and_parse(&seqs_to_blast, &blastn_path, config.db_path.as_deref().unwrap_or("blastn")) {
                            Ok(hits_map) => {
                                blasted_hits = hits_map;
                            }
                            Err(e) => {
                                log_error(&format!("Global Blast failed: {:?}", e));
                            }
                        }
                    }
                }
                
                let blasted_hits_ref = &blasted_hits;
                
                // Step 3: Run specificity check and finalize rounds in parallel using cache
                let round_results: Vec<(Vec<PrimerCandidate>, Vec<PrimerCandidate>)> = round_candidates.into_par_iter().map(|(round, f_used, r_used, f_reps, r_reps)| {
                    if round == 0 {
                        if let Ok(mut fr) = first_round_f.lock() { *fr = f_used; }
                        if let Ok(mut rr) = first_round_r.lock() { *rr = r_used; }
                    }
                    
                    if f_reps.is_empty() || r_reps.is_empty() {
                        return (Vec::new(), Vec::new());
                    }
                    
                    log_info(&format!("Round {}: Evaluating primer design candidates...", round + 1));
                    
                    if !config.run_specificity {
                        let mut sorted_f = f_reps.clone();
                        let mut sorted_r = r_reps.clone();
                        sorted_f.sort_by(|a, b| b.tm.partial_cmp(&a.tm).unwrap());
                        sorted_r.sort_by(|a, b| b.tm.partial_cmp(&a.tm).unwrap());
                        return (sorted_f, sorted_r);
                    }
                    
                    let mut round_f = Vec::new();
                    let mut round_r = Vec::new();
                    
                    for p in &f_reps {
                        let hits = blasted_hits_ref.get(&p.seq).cloned().unwrap_or_default();
                        let (off, _) = count_single_primer_off_targets(&hits, &config.target_subject_id, config.start_extract, config.end_extract);
                        let hr = has_high_risk_off_target(&hits, &config.target_subject_id, config.start_extract, config.end_extract, p.seq.len(), config.high_risk_threshold);
                        if !hr {
                            let mut val = p.clone();
                            val.hits = hits;
                            val.off_target_sites = off;
                            round_f.push(val);
                        }
                    }
                    for p in &r_reps {
                        let hits = blasted_hits_ref.get(&p.seq).cloned().unwrap_or_default();
                        let (off, _) = count_single_primer_off_targets(&hits, &config.target_subject_id, config.start_extract, config.end_extract);
                        let hr = has_high_risk_off_target(&hits, &config.target_subject_id, config.start_extract, config.end_extract, p.seq.len(), config.high_risk_threshold);
                        if !hr {
                            let mut val = p.clone();
                            val.hits = hits;
                            val.off_target_sites = off;
                            round_r.push(val);
                        }
                    }
                    
                    (round_f, round_r)
                }).collect();
                
                let mut final_f_all = Vec::new();
                let mut final_r_all = Vec::new();
                for (rf, rr) in round_results {
                    final_f_all.extend(rf);
                    final_r_all.extend(rr);
                }
                
                let mut seen_f = HashSet::new();
                let mut seen_r = HashSet::new();
                let mut dedup_f = Vec::new();
                let mut dedup_r = Vec::new();
                for p in final_f_all {
                    if !seen_f.contains(&p.seq) {
                        seen_f.insert(p.seq.clone());
                        dedup_f.push(p);
                    }
                }
                for p in final_r_all {
                    if !seen_r.contains(&p.seq) {
                        seen_r.insert(p.seq.clone());
                        dedup_r.push(p);
                    }
                }
                
                let first_round_f_val = first_round_f.into_inner().unwrap_or_default();
                let first_round_r_val = first_round_r.into_inner().unwrap_or_default();
                
                if !dedup_f.is_empty() && !dedup_r.is_empty() {
                    dedup_f.sort_by(|a, b| a.off_target_sites.cmp(&b.off_target_sites).then_with(|| b.tm.partial_cmp(&a.tm).unwrap()));
                    dedup_r.sort_by(|a, b| a.off_target_sites.cmp(&b.off_target_sites).then_with(|| b.tm.partial_cmp(&a.tm).unwrap()));
                    valid_f = dedup_f;
                    valid_r = dedup_r;
                    success = true;
                }
                
                if config.run_specificity && !success {
                    log_warn("All 15 rounds failed. Initiating hit density profile fallback design...");
                    let mut f_profile = vec![0; config.sequence.len()];
                    let mut r_profile = vec![0; config.sequence.len()];
                    
                    for p in &first_round_f_val {
                        if let Some(hits) = blasted_hits.get(&p.seq) {
                            let mut sum_weight = 0.0;
                            for h in hits {
                                if crate::spec::check_primer_binding(h) {
                                    let mut is_target = false;
                                    let h_sub = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("");
                                    if h_sub == config.target_subject_id {
                                        let sstart = h.get("sstart").or_else(|| h.get("s_start")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let send = h.get("send").or_else(|| h.get("s_end")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let h_min = std::cmp::min(sstart, send);
                                        let h_max = std::cmp::max(sstart, send);
                                        if h_min >= (config.start_extract - 50) && h_max <= (config.end_extract + 50) && h_min > 0 {
                                            is_target = true;
                                        }
                                    }
                                    if !is_target {
                                        let bitscore = h.get("score_bits").or_else(|| h.get("bitscore")).and_then(|v| v.as_f64()).unwrap_or(20.0);
                                        let hr = has_high_risk_off_target(
                                            &[h.clone()],
                                            &config.target_subject_id,
                                            config.start_extract,
                                            config.end_extract,
                                            p.seq.len(),
                                            config.high_risk_threshold,
                                        );
                                        let factor = if hr { 10.0 } else { 1.0 };
                                        sum_weight += bitscore * factor;
                                    }
                                }
                            }
                            if sum_weight > 0.0 {
                                for i in p.start..p.end {
                                    if i < f_profile.len() { f_profile[i] += sum_weight as usize; }
                                }
                            }
                        }
                    }
                    for p in &first_round_r_val {
                        if let Some(hits) = blasted_hits.get(&p.seq) {
                            let mut sum_weight = 0.0;
                            for h in hits {
                                if crate::spec::check_primer_binding(h) {
                                    let mut is_target = false;
                                    let h_sub = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("");
                                    if h_sub == config.target_subject_id {
                                        let sstart = h.get("sstart").or_else(|| h.get("s_start")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let send = h.get("send").or_else(|| h.get("s_end")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let h_min = std::cmp::min(sstart, send);
                                        let h_max = std::cmp::max(sstart, send);
                                        if h_min >= (config.start_extract - 50) && h_max <= (config.end_extract + 50) && h_min > 0 {
                                            is_target = true;
                                        }
                                    }
                                    if !is_target {
                                        let bitscore = h.get("score_bits").or_else(|| h.get("bitscore")).and_then(|v| v.as_f64()).unwrap_or(20.0);
                                        let hr = has_high_risk_off_target(
                                            &[h.clone()],
                                            &config.target_subject_id,
                                            config.start_extract,
                                            config.end_extract,
                                            p.seq.len(),
                                            config.high_risk_threshold,
                                        );
                                        let factor = if hr { 10.0 } else { 1.0 };
                                        sum_weight += bitscore * factor;
                                    }
                                }
                            }
                            if sum_weight > 0.0 {
                                for i in p.start..p.end {
                                    if i < r_profile.len() { r_profile[i] += sum_weight as usize; }
                                }
                            }
                        }
                    }
                    
                    let base_f_range = config.f_range.unwrap_or((0, config.target_start));
                    let base_r_range = config.r_range.unwrap_or((config.target_end, config.sequence.len()));
                    let best_f_start = find_min_hits_region(&f_profile, base_f_range, config.min_len);
                    let best_r_start = find_min_hits_region(&r_profile, base_r_range, config.min_len);
                    
                    let mut f_local_start = if best_f_start >= 15 { best_f_start - 15 } else { 0 };
                    let mut f_local_end = (best_f_start + 15).min(base_f_range.1);
                    let mut r_local_start = if best_r_start >= 15 { best_r_start - 15 } else { 0 };
                    let mut r_local_end = (best_r_start + 15).min(base_r_range.1);
                    
                    let min_span = config.max_len.max(30);
                    if f_local_end - f_local_start < min_span {
                        let deficit = min_span - (f_local_end - f_local_start);
                        let left = deficit / 2;
                        let right = deficit - left;
                        if f_local_start >= left { f_local_start -= left; } else { f_local_start = 0; }
                        f_local_end = (f_local_end + right).min(base_f_range.1);
                    }
                    if r_local_end - r_local_start < min_span {
                        let deficit = min_span - (r_local_end - r_local_start);
                        let left = deficit / 2;
                        let right = deficit - left;
                        if r_local_start >= left { r_local_start -= left; } else { r_local_start = 0; }
                        r_local_end = (r_local_end + right).min(base_r_range.1);
                    }
                    
                    let local_f_pool = crate::design::generate_primer_candidates(&config.sequence, (f_local_start, f_local_end), config.min_len, config.max_len, config.min_tm, config.max_tm, config.min_gc, config.max_gc, config.max_dimer, false, config.max_3end_gc);
                    let local_r_pool = crate::design::generate_primer_candidates(&config.sequence, (r_local_start, r_local_end), config.min_len, config.max_len, config.min_tm, config.max_tm, config.min_gc, config.max_gc, config.max_dimer, true, config.max_3end_gc);
                    
                    log_info(&format!("DEBUG FALLBACK: local_f_pool len = {}, local_r_pool len = {}", local_f_pool.len(), local_r_pool.len()));
                    log_info(&format!("DEBUG FALLBACK: f_local_start = {}, f_local_end = {}", f_local_start, f_local_end));
                    log_info(&format!("DEBUG FALLBACK: r_local_start = {}, r_local_end = {}", r_local_start, r_local_end));

                    let mut local_f = local_f_pool;
                    local_f.truncate(10);
                    let mut local_r = local_r_pool;
                    local_r.truncate(10);
                    
                    let mut reps = Vec::new();
                    reps.extend(local_f.clone());
                    reps.extend(local_r.clone());
                    
                    let rep_seqs: Vec<String> = reps.iter().map(|p| p.seq.clone()).collect();
                    let hits_map = run_blast_and_parse(&rep_seqs, &blastn_path, config.db_path.as_deref().unwrap_or("blastn"))?;
                    
                    for p in &local_f {
                        let hits = hits_map.get(&p.seq).cloned().unwrap_or_default();
                        let (off, _) = count_single_primer_off_targets(&hits, &config.target_subject_id, config.start_extract, config.end_extract);
                        let hr = has_high_risk_off_target(&hits, &config.target_subject_id, config.start_extract, config.end_extract, p.seq.len(), config.high_risk_threshold);
                        let mut val = p.clone();
                        val.hits = hits;
                        val.off_target_sites = off + if hr { 100 } else { 0 };
                        valid_f.push(val);
                    }
                    for p in &local_r {
                        let hits = hits_map.get(&p.seq).cloned().unwrap_or_default();
                        let (off, _) = count_single_primer_off_targets(&hits, &config.target_subject_id, config.start_extract, config.end_extract);
                        let hr = has_high_risk_off_target(&hits, &config.target_subject_id, config.start_extract, config.end_extract, p.seq.len(), config.high_risk_threshold);
                        let mut val = p.clone();
                        val.hits = hits;
                        val.off_target_sites = off + if hr { 100 } else { 0 };
                        valid_r.push(val);
                    }
                    
                    valid_f.sort_by_key(|x| x.off_target_sites);
                    valid_r.sort_by_key(|x| x.off_target_sites);
                }
                
                final_unlimited = serde_json::json!({
                    "forward": valid_f,
                    "reverse": valid_r
                });
            } else {
                let mut success = false;
                let first_round_pairs = std::sync::Mutex::new(Vec::new());
                
                // Step 1: Candidate generation for all 15 rounds in parallel (no BLAST yet)
                let round_candidates: Vec<(usize, usize, usize, Option<(usize, usize)>, Option<(usize, usize)>, Vec<PrimerPair>)> = (0..15).into_par_iter().map(|round| {
                    let round_signed = round as isize;
                    let shift = if round == 0 {
                        0
                    } else if round % 2 == 1 {
                        -((round_signed + 1) / 2) * 4
                    } else {
                        (round_signed / 2) * 4
                    };
                    
                    let shifted_target_start = (config.target_start as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                    let shifted_target_end = (config.target_end as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                    
                    let base_f_range = config.f_range;
                    let base_r_range = config.r_range;
                    
                    let f_range = base_f_range.map(|r| {
                        let s = (r.0 as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                        let e = (r.1 as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                        if s <= e { (s, e) } else { (e, s) }
                    });
                    let r_range = base_r_range.map(|r| {
                        let s = (r.0 as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                        let e = (r.1 as isize + shift).clamp(0, config.sequence.len() as isize) as usize;
                        if s <= e { (s, e) } else { (e, s) }
                    });
                    
                    let pairs = design_primers(
                        &config.sequence,
                        shifted_target_start,
                        shifted_target_end,
                        config.min_tm,
                        config.opt_tm,
                        config.max_tm,
                        config.min_gc,
                        config.max_gc,
                        config.min_len,
                        config.max_len,
                        config.min_product,
                        config.max_product,
                        config.max_dimer,
                        f_range,
                        r_range,
                        config.max_tm_diff,
                        300,
                        config.max_3end_gc,
                    );
                    
                    let mut reps = Vec::new();
                    if !pairs.is_empty() {
                        let clusters = crate::design::cluster_pairs(&pairs, 30);
                        for cluster in &clusters {
                            let cluster_reps = crate::design::select_window_reps_specialized(
                                cluster,
                                |p| p.score,
                                |p| p.F_start,
                                3,
                            );
                            reps.extend(cluster_reps);
                        }
                    }
                    (round, shifted_target_start, shifted_target_end, f_range, r_range, reps)
                }).collect();

                // Step 2: Global specificity BLAST (gather all candidate primers across all 15 rounds and run 1 BLAST search)
                let mut blasted_hits = HashMap::new();
                if config.run_specificity {
                    let mut all_unique_seqs = HashSet::new();
                    for (_, _, _, _, _, reps) in &round_candidates {
                        for pair in reps {
                            all_unique_seqs.insert(pair.F_seq.clone());
                            all_unique_seqs.insert(pair.R_seq.clone());
                        }
                    }
                    
                    if !all_unique_seqs.is_empty() {
                        let seqs_to_blast: Vec<String> = all_unique_seqs.into_iter().collect();
                        match run_blast_and_parse(&seqs_to_blast, &blastn_path, config.db_path.as_deref().unwrap_or("blastn")) {
                            Ok(hits_map) => {
                                blasted_hits = hits_map;
                            }
                            Err(e) => {
                                log_error(&format!("Global Blast failed: {:?}", e));
                            }
                        }
                    }
                }
                
                let blasted_hits_ref = &blasted_hits;
                
                // Step 3: Run specificity and amplification checks in parallel for all rounds using the cache
                let round_results: Vec<Vec<PrimerPair>> = round_candidates.into_par_iter().map(|(round, shifted_target_start, shifted_target_end, f_range, r_range, reps)| {
                    if round == 0 {
                        if let Ok(mut fr) = first_round_pairs.lock() {
                            *fr = reps.clone();
                        }
                    }
                    
                    if reps.is_empty() {
                        return Vec::new();
                    }
                    
                    log_info(&format!("Round {}: Evaluating primer design candidates...", round + 1));
                    
                    if !config.run_specificity {
                        let mut sorted = reps.clone();
                        sorted.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
                        return sorted;
                    }
                    
                    let mut round_valid = Vec::new();
                    for pair in &reps {
                        let f_hits = blasted_hits_ref.get(&pair.F_seq).cloned().unwrap_or_default();
                        let r_hits = blasted_hits_ref.get(&pair.R_seq).cloned().unwrap_or_default();
                        
                        let f_hr = has_high_risk_off_target(&f_hits, &config.target_subject_id, config.start_extract, config.end_extract, pair.F_seq.len(), config.high_risk_threshold);
                        let r_hr = has_high_risk_off_target(&r_hits, &config.target_subject_id, config.start_extract, config.end_extract, pair.R_seq.len(), config.high_risk_threshold);
                        
                        if !f_hr && !r_hr {
                            let amp_off = count_off_target_amplifications(&f_hits, &r_hits, &config.target_subject_id, shifted_target_start as i64, shifted_target_end as i64, 4000);
                            if amp_off == 0 {
                                let mut val = pair.clone();
                                val.F_hits = f_hits;
                                val.R_hits = r_hits;
                                val.off_target_sites = 0;
                                round_valid.push(val);
                            }
                        }
                    }
                    
                    round_valid.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
                    round_valid
                }).collect();
                
                let mut final_results_all = Vec::new();
                for mut r in round_results {
                    final_results_all.append(&mut r);
                }
                
                let mut seen_pairs = HashSet::new();
                let mut deduped_results = Vec::new();
                for pair in final_results_all {
                    let key = (pair.F_seq.clone(), pair.R_seq.clone());
                    if !seen_pairs.contains(&key) {
                        seen_pairs.insert(key);
                        deduped_results.push(pair);
                    }
                }
                
                let first_round_pairs_val = first_round_pairs.into_inner().unwrap_or_default();
                
                if !deduped_results.is_empty() {
                    deduped_results.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
                    final_results = deduped_results;
                    success = true;
                }
                
                if config.run_specificity && !success {
                    log_warn("All 15 rounds failed. Initiating hit density profile fallback design...");
                    let mut f_profile = vec![0; config.sequence.len()];
                    let mut r_profile = vec![0; config.sequence.len()];
                    
                    let f_range_norm = crate::design::normalize_design_range(config.f_range, 0, config.target_start, config.sequence.len());
                    let r_range_norm = crate::design::normalize_design_range(config.r_range, config.target_end, config.sequence.len(), config.sequence.len());
                    
                    for pair in &first_round_pairs_val {
                        let f_hits = blasted_hits.get(&pair.F_seq);
                        let r_hits = blasted_hits.get(&pair.R_seq);
                        
                        if let Some(hits) = f_hits {
                            let mut sum_weight = 0.0;
                            for h in hits {
                                if crate::spec::check_primer_binding(h) {
                                    let mut is_target = false;
                                    let h_sub = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("");
                                    if h_sub == config.target_subject_id {
                                        let sstart = h.get("sstart").or_else(|| h.get("s_start")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let send = h.get("send").or_else(|| h.get("s_end")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let h_min = std::cmp::min(sstart, send);
                                        let h_max = std::cmp::max(sstart, send);
                                        if h_min >= (config.start_extract - 50) && h_max <= (config.end_extract + 50) && h_min > 0 {
                                            is_target = true;
                                        }
                                    }
                                    if !is_target {
                                        let bitscore = h.get("score_bits").or_else(|| h.get("bitscore")).and_then(|v| v.as_f64()).unwrap_or(20.0);
                                        let hr = has_high_risk_off_target(
                                            &[h.clone()],
                                            &config.target_subject_id,
                                            config.start_extract,
                                            config.end_extract,
                                            pair.F_seq.len(),
                                            config.high_risk_threshold,
                                        );
                                        let factor = if hr { 10.0 } else { 1.0 };
                                        sum_weight += bitscore * factor;
                                    }
                                }
                            }
                            if sum_weight > 0.0 {
                                for i in pair.F_start..pair.F_end {
                                    if i < f_profile.len() { f_profile[i] += sum_weight as usize; }
                                }
                            }
                        }
                        if let Some(hits) = r_hits {
                            let mut sum_weight = 0.0;
                            for h in hits {
                                if crate::spec::check_primer_binding(h) {
                                    let mut is_target = false;
                                    let h_sub = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("");
                                    if h_sub == config.target_subject_id {
                                        let sstart = h.get("sstart").or_else(|| h.get("s_start")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let send = h.get("send").or_else(|| h.get("s_end")).and_then(|v| v.as_i64()).unwrap_or(0);
                                        let h_min = std::cmp::min(sstart, send);
                                        let h_max = std::cmp::max(sstart, send);
                                        if h_min >= (config.start_extract - 50) && h_max <= (config.end_extract + 50) && h_min > 0 {
                                            is_target = true;
                                        }
                                    }
                                    if !is_target {
                                        let bitscore = h.get("score_bits").or_else(|| h.get("bitscore")).and_then(|v| v.as_f64()).unwrap_or(20.0);
                                        let hr = has_high_risk_off_target(
                                            &[h.clone()],
                                            &config.target_subject_id,
                                            config.start_extract,
                                            config.end_extract,
                                            pair.R_seq.len(),
                                            config.high_risk_threshold,
                                        );
                                        let factor = if hr { 10.0 } else { 1.0 };
                                        sum_weight += bitscore * factor;
                                    }
                                }
                            }
                            if sum_weight > 0.0 {
                                for i in pair.R_start..pair.R_end {
                                    if i < r_profile.len() { r_profile[i] += sum_weight as usize; }
                                }
                            }
                        }
                    }
                    
                    let best_f_start = find_min_hits_region(&f_profile, f_range_norm, config.min_len);
                    let best_r_start = find_min_hits_region(&r_profile, r_range_norm, config.min_len);
                    
                    let mut f_local_start = if best_f_start >= 15 { best_f_start - 15 } else { 0 };
                    let mut f_local_end = (best_f_start + 15).min(f_range_norm.1);
                    let mut r_local_start = if best_r_start >= 15 { best_r_start - 15 } else { 0 };
                    let mut r_local_end = (best_r_start + 15).min(r_range_norm.1);
                    
                    let min_span = config.max_len.max(30);
                    if f_local_end - f_local_start < min_span {
                        let deficit = min_span - (f_local_end - f_local_start);
                        let left = deficit / 2;
                        let right = deficit - left;
                        if f_local_start >= left { f_local_start -= left; } else { f_local_start = 0; }
                        f_local_end = (f_local_end + right).min(f_range_norm.1);
                    }
                    if r_local_end - r_local_start < min_span {
                        let deficit = min_span - (r_local_end - r_local_start);
                        let left = deficit / 2;
                        let right = deficit - left;
                        if r_local_start >= left { r_local_start -= left; } else { r_local_start = 0; }
                        r_local_end = (r_local_end + right).min(r_range_norm.1);
                    }
                    
                    let local_pairs = design_primers(
                        &config.sequence,
                        config.target_start,
                        config.target_end,
                        config.min_tm,
                        config.opt_tm,
                        config.max_tm,
                        config.min_gc,
                        config.max_gc,
                        config.min_len,
                        config.max_len,
                        config.min_product,
                        config.max_product,
                        config.max_dimer,
                        Some((f_local_start, f_local_end)),
                        Some((r_local_start, r_local_end)),
                        config.max_tm_diff,
                        15,
                        config.max_3end_gc,
                    );
                    
                    let mut rep_seqs = Vec::new();
                    for pair in &local_pairs {
                        rep_seqs.push(pair.F_seq.clone());
                        rep_seqs.push(pair.R_seq.clone());
                    }
                    let mut unique_seqs = HashSet::new();
                    for s in rep_seqs { unique_seqs.insert(s); }
                    let seqs_to_blast: Vec<String> = unique_seqs.into_iter().collect();
                    
                    let hits_map = run_blast_and_parse(&seqs_to_blast, &blastn_path, config.db_path.as_deref().unwrap_or("blastn"))?;
                    
                    let mut evaluated = Vec::new();
                    for pair in &local_pairs {
                        let f_hits = hits_map.get(&pair.F_seq).cloned().unwrap_or_default();
                        let r_hits = hits_map.get(&pair.R_seq).cloned().unwrap_or_default();
                        
                        let (f_off, _) = count_single_primer_off_targets(&f_hits, &config.target_subject_id, config.start_extract, config.end_extract);
                        let (r_off, _) = count_single_primer_off_targets(&r_hits, &config.target_subject_id, config.start_extract, config.end_extract);
                        
                        let f_hr = has_high_risk_off_target(&f_hits, &config.target_subject_id, config.start_extract, config.end_extract, pair.F_seq.len(), config.high_risk_threshold);
                        let r_hr = has_high_risk_off_target(&r_hits, &config.target_subject_id, config.start_extract, config.end_extract, pair.R_seq.len(), config.high_risk_threshold);
                        
                        let amp_off = count_off_target_amplifications(&f_hits, &r_hits, &config.target_subject_id, config.target_start as i64, config.target_end as i64, 4000);
                        
                        let mut val = pair.clone();
                        val.F_hits = f_hits;
                        val.R_hits = r_hits;
                        val.off_target_sites = amp_off;
                        
                        let score = f_off * 10 + r_off * 10 + amp_off * 50 
                            + (if f_hr { 100 } else { 0 }) 
                            + (if r_hr { 100 } else { 0 });
                        evaluated.push((score, val));
                    }
                    
                    evaluated.sort_by_key(|x| x.0);
                    final_results = evaluated.into_iter().map(|x| x.1).collect();
                }
            }
            
            let mut out_file = File::create(&output)?;
            if config.mode == "sgrna" {
                serde_json::to_writer_pretty(&mut out_file, &final_sgrnas)?;
            } else if config.mode == "unlimited" {
                serde_json::to_writer_pretty(&mut out_file, &final_unlimited)?;
            } else {
                serde_json::to_writer_pretty(&mut out_file, &final_results)?;
            }
            
            let blast_txt_path = format!("{}.blast.txt", output);
            if let Ok(raw) = get_blast_raw_output().lock() {
                if !raw.is_empty() {
                    if let Ok(mut b_file) = File::create(&blast_txt_path) {
                        let _ = b_file.write_all(raw.as_bytes());
                    }
                }
            }
        }
        Commands::DesignCandidates {
            input,
            output_query,
            output_state,
        } => {
            let config_file = File::open(input)?;
            let mut config: InputConfig = serde_json::from_reader(config_file)?;
            config.sequence = config.sequence.to_uppercase();
            
            let mut state = State {
                mode: config.mode.clone(),
                target_subject_id: config.target_subject_id.clone(),
                start_extract: config.start_extract,
                end_extract: config.end_extract,
                sbjct_min: config.sbjct_min,
                sbjct_max: config.sbjct_max,
                opt_tm: config.opt_tm,
                run_specificity: config.run_specificity,
                high_risk_threshold: config.high_risk_threshold,
                sgrnas_pool: Vec::new(),
                f_pool: Vec::new(),
                r_pool: Vec::new(),
                pairs_pool: Vec::new(),
                sgrna_reps_b1: HashMap::new(),
                f_reps_b1: HashMap::new(),
                r_reps_b1: HashMap::new(),
                pairs_reps_b1: HashMap::new(),
                valid_sgrnas: Vec::new(),
                valid_forward: Vec::new(),
                valid_reverse: Vec::new(),
                valid_pairs: Vec::new(),
                tested_seqs: HashSet::new(),
                b2_mapping_sgrna: HashMap::new(),
                b2_mapping_f: HashMap::new(),
                b2_mapping_r: HashMap::new(),
                b2_mapping_pairs: HashMap::new(),
            };
            
            let mut queries = Vec::new();
            
            if config.mode == "sgrna" {
                let s_start = if config.target_in_seg.as_deref() == Some("must") {
                    config.target_start
                } else {
                    0
                };
                let s_end = if config.target_in_seg.as_deref() == Some("must") {
                    Some(config.target_end)
                } else {
                    None
                };
                
                let sgrnas = design_sgrnas(
                    &config.sequence,
                    config.min_len,
                    config.max_len,
                    config.min_gc,
                    config.max_gc,
                    s_start,
                    s_end,
                );
                
                let clusters = cluster_candidates(&sgrnas, |s| s.start, 30);
                state.sgrnas_pool = sgrnas;
                
                for (c_idx, cluster) in clusters.iter().enumerate() {
                    let reps = select_window_reps_specialized(
                        cluster,
                        |s| (s.tm - config.opt_tm).abs(),
                        |s| s.start,
                        3,
                    );
                    state.sgrna_reps_b1.insert(c_idx, reps.clone());
                    for (r_idx, sg) in reps.iter().enumerate() {
                        queries.push(QueryItem {
                            id: format!("B1_C{}_R{}", c_idx, r_idx),
                            seq: sg.seq.clone(),
                        });
                    }
                }
            } else if config.mode == "unlimited" {
                let f_range = config.f_range.unwrap_or((0, config.target_start));
                let r_range = config.r_range.unwrap_or((config.target_end, config.sequence.len()));
                
                let f_pool = crate::design::generate_primer_candidates(
                    &config.sequence,
                    f_range,
                    config.min_len,
                    config.max_len,
                    config.min_tm,
                    config.max_tm,
                    config.min_gc,
                    config.max_gc,
                    config.max_dimer,
                    false,
                    config.max_3end_gc,
                );
                let r_pool = crate::design::generate_primer_candidates(
                    &config.sequence,
                    r_range,
                    config.min_len,
                    config.max_len,
                    config.min_tm,
                    config.max_tm,
                    config.min_gc,
                    config.max_gc,
                    config.max_dimer,
                    true,
                    config.max_3end_gc,
                );
                
                let f_used = crate::design::select_diverse_candidates(&f_pool, config.opt_tm, f_range, 300, 48, 18);
                let r_used = crate::design::select_diverse_candidates(&r_pool, config.opt_tm, r_range, 300, 48, 18);
                
                state.f_pool = f_used.clone();
                state.r_pool = r_used.clone();
                
                let f_clusters = cluster_candidates(&f_used, |p| p.start, 30);
                let r_clusters = cluster_candidates(&r_used, |p| p.start, 30);
                
                for (c_idx, cluster) in f_clusters.iter().enumerate() {
                    let reps = select_window_reps_specialized(
                        cluster,
                        |p| (p.tm - config.opt_tm).abs(),
                        |p| p.start,
                        3,
                    );
                    state.f_reps_b1.insert(c_idx, reps.clone());
                    for (r_idx, p) in reps.iter().enumerate() {
                        queries.push(QueryItem {
                            id: format!("B1_F{}_R{}", c_idx, r_idx),
                            seq: p.seq.clone(),
                        });
                    }
                }
                
                for (c_idx, cluster) in r_clusters.iter().enumerate() {
                    let reps = select_window_reps_specialized(
                        cluster,
                        |p| (p.tm - config.opt_tm).abs(),
                        |p| p.start,
                        3,
                    );
                    state.r_reps_b1.insert(c_idx, reps.clone());
                    for (r_idx, p) in reps.iter().enumerate() {
                        queries.push(QueryItem {
                            id: format!("B1_R{}_R{}", c_idx, r_idx),
                            seq: p.seq.clone(),
                        });
                    }
                }
            } else {
                let pairs = design_primers(
                    &config.sequence,
                    config.target_start,
                    config.target_end,
                    config.min_tm,
                    config.opt_tm,
                    config.max_tm,
                    config.min_gc,
                    config.max_gc,
                    config.min_len,
                    config.max_len,
                    config.min_product,
                    config.max_product,
                    config.max_dimer,
                    config.f_range,
                    config.r_range,
                    config.max_tm_diff,
                    300,
                    config.max_3end_gc,
                );
                
                let pairs_clusters = cluster_pairs(&pairs, 30);
                state.pairs_pool = pairs;
                
                for (c_idx, cluster) in pairs_clusters.iter().enumerate() {
                    let reps = select_window_reps_specialized(
                        cluster,
                        |p| p.score,
                        |p| p.F_start,
                        3,
                    );
                    state.pairs_reps_b1.insert(c_idx, reps.clone());
                    for (r_idx, pair) in reps.iter().enumerate() {
                        queries.push(QueryItem {
                            id: format!("B1_P{}_R{}_F", c_idx, r_idx),
                            seq: pair.F_seq.clone(),
                        });
                        queries.push(QueryItem {
                            id: format!("B1_P{}_R{}_R", c_idx, r_idx),
                            seq: pair.R_seq.clone(),
                        });
                    }
                }
            }
            
            let mut state_file = File::create(output_state)?;
            serde_json::to_writer_pretty(&mut state_file, &state)?;
            
            let mut query_file = File::create(output_query)?;
            serde_json::to_writer_pretty(&mut query_file, &queries)?;
        }
        Commands::EvaluateBatch1 {
            state,
            blast,
            output_query_b2,
            output_results,
            output_state,
        } => {
            let state_file = File::open(state)?;
            let mut state: State = serde_json::from_reader(state_file)?;
            
            let blast_file = File::open(blast)?;
            let spec_map: HashMap<String, Vec<serde_json::Value>> = serde_json::from_reader(blast_file)?;
            
            let mut queries_b2 = Vec::new();
            
            if !state.run_specificity {
                if state.mode == "sgrna" {
                    for (_c_idx, reps) in &state.sgrna_reps_b1 {
                        for sg in reps {
                            state.valid_sgrnas.push(sg.clone());
                        }
                    }
                    state.valid_sgrnas.sort_by(|a, b| {
                        let a_gc_diff = (a.gc - 50.0).abs();
                        let b_gc_diff = (b.gc - 50.0).abs();
                        a_gc_diff.partial_cmp(&b_gc_diff).unwrap()
                            .then_with(|| b.tm.partial_cmp(&a.tm).unwrap())
                    });
                } else if state.mode == "unlimited" {
                    for (_c_idx, reps) in &state.f_reps_b1 {
                        for p in reps {
                            state.valid_forward.push(p.clone());
                        }
                    }
                    for (_c_idx, reps) in &state.r_reps_b1 {
                        for p in reps {
                            state.valid_reverse.push(p.clone());
                        }
                    }
                    state.valid_forward.sort_by(|a, b| b.tm.partial_cmp(&a.tm).unwrap());
                    state.valid_reverse.sort_by(|a, b| b.tm.partial_cmp(&a.tm).unwrap());
                } else {
                    for (_c_idx, reps) in &state.pairs_reps_b1 {
                        for p in reps {
                            state.valid_pairs.push(p.clone());
                        }
                    }
                    state.valid_pairs.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
                }
            } else {
                if state.mode == "sgrna" {
                    let mut failed_clusters = Vec::new();
                    let clusters = cluster_candidates(&state.sgrnas_pool, |s| s.start, 30);
                    
                    for (c_idx, cluster) in clusters.iter().enumerate() {
                        let reps = state.sgrna_reps_b1.get(&c_idx).cloned().unwrap_or_default();
                        let mut any_green = false;
                        for (r_idx, sg) in reps.iter().enumerate() {
                            state.tested_seqs.insert(sg.seq.clone());
                            let key = format!("B1_C{}_R{}", c_idx, r_idx);
                            let hits = spec_map.get(&key).cloned().unwrap_or_default();
                            
                            let (off_cnt, _) = count_single_primer_off_targets(
                                &hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                            );
                            
                            let high_risk = has_high_risk_off_target(
                                &hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                                sg.seq.len(),
                                state.high_risk_threshold,
                            );
                            
                            if !high_risk {
                                let mut valid_sg = sg.clone();
                                valid_sg.hits = hits;
                                valid_sg.off_target_sites = off_cnt;
                                state.valid_sgrnas.push(valid_sg);
                                any_green = true;
                            }
                        }
                        if !any_green {
                            let mut has_yellow_rep = false;
                            for (r_idx, sg) in reps.iter().enumerate() {
                                let key = format!("B1_C{}_R{}", c_idx, r_idx);
                                let hits = spec_map.get(&key).cloned().unwrap_or_default();
                                let (off_cnt, _) = count_single_primer_off_targets(
                                    &hits,
                                    &state.target_subject_id,
                                    state.start_extract,
                                    state.end_extract,
                                );
                                if off_cnt <= 7 {
                                    has_yellow_rep = true;
                                    break;
                                }
                            }
                            if has_yellow_rep {
                                failed_clusters.push((c_idx, cluster.clone()));
                            }
                        }
                    }
                    
                    if !failed_clusters.is_empty() {
                        for (c_idx, cluster) in failed_clusters {
                            let offset_start = cluster[0].start + 15;
                            let offset_end = offset_start + 30;
                            let cands: Vec<SgRnaCandidate> = state.sgrnas_pool
                                .iter()
                                .filter(|c| c.start >= offset_start && c.start < offset_end && !state.tested_seqs.contains(&c.seq))
                                .cloned()
                                .collect();
                            if !cands.is_empty() {
                                let reps = select_window_reps_specialized(
                                    &cands,
                                    |s| (s.tm - state.opt_tm).abs(),
                                    |s| s.start,
                                    3,
                                );
                                for (r_idx, sg) in reps.iter().enumerate() {
                                    let q_name = format!("B2_C{}_R{}", c_idx, r_idx);
                                    queries_b2.push(QueryItem {
                                        id: q_name.clone(),
                                        seq: sg.seq.clone(),
                                    });
                                    state.b2_mapping_sgrna.insert(q_name, sg.clone());
                                }
                            }
                        }
                    }
                    
                    state.valid_sgrnas.sort_by(|a, b| {
                        a.off_target_sites.cmp(&b.off_target_sites)
                            .then_with(|| {
                                let a_gc_diff = (a.gc - 50.0).abs();
                                let b_gc_diff = (b.gc - 50.0).abs();
                                a_gc_diff.partial_cmp(&b_gc_diff).unwrap()
                            })
                    });
                } else if state.mode == "unlimited" {
                    let mut failed_f = Vec::new();
                    let mut failed_r = Vec::new();
                    
                    let f_clusters = cluster_candidates(&state.f_pool, |p| p.start, 30);
                    let r_clusters = cluster_candidates(&state.r_pool, |p| p.start, 30);
                    
                    for (c_idx, cluster) in f_clusters.iter().enumerate() {
                        let reps = state.f_reps_b1.get(&c_idx).cloned().unwrap_or_default();
                        let mut any_green = false;
                        for (r_idx, p) in reps.iter().enumerate() {
                            state.tested_seqs.insert(p.seq.clone());
                            let key = format!("B1_F{}_R{}", c_idx, r_idx);
                            let hits = spec_map.get(&key).cloned().unwrap_or_default();
                            let (off_cnt, _) = count_single_primer_off_targets(
                                &hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                            );
                            let high_risk = has_high_risk_off_target(
                                &hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                                p.seq.len(),
                                state.high_risk_threshold,
                            );
                            if !high_risk {
                                let mut valid_p = p.clone();
                                valid_p.hits = hits;
                                valid_p.off_target_sites = off_cnt;
                                state.valid_forward.push(valid_p);
                                any_green = true;
                            }
                        }
                        if !any_green {
                            let mut has_yellow_rep = false;
                            for (r_idx, p) in reps.iter().enumerate() {
                                let key = format!("B1_F{}_R{}", c_idx, r_idx);
                                let hits = spec_map.get(&key).cloned().unwrap_or_default();
                                let (off_cnt, _) = count_single_primer_off_targets(
                                    &hits,
                                    &state.target_subject_id,
                                    state.start_extract,
                                    state.end_extract,
                                );
                                if off_cnt <= 7 {
                                    has_yellow_rep = true;
                                    break;
                                }
                            }
                            if has_yellow_rep {
                                failed_f.push((c_idx, cluster.clone()));
                            }
                        }
                    }
                    
                    for (c_idx, cluster) in r_clusters.iter().enumerate() {
                        let reps = state.r_reps_b1.get(&c_idx).cloned().unwrap_or_default();
                        let mut any_green = false;
                        for (r_idx, p) in reps.iter().enumerate() {
                            state.tested_seqs.insert(p.seq.clone());
                            let key = format!("B1_R{}_R{}", c_idx, r_idx);
                            let hits = spec_map.get(&key).cloned().unwrap_or_default();
                            let (off_cnt, _) = count_single_primer_off_targets(
                                &hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                            );
                            let high_risk = has_high_risk_off_target(
                                &hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                                p.seq.len(),
                                state.high_risk_threshold,
                            );
                            if !high_risk {
                                let mut valid_p = p.clone();
                                valid_p.hits = hits;
                                valid_p.off_target_sites = off_cnt;
                                state.valid_reverse.push(valid_p);
                                any_green = true;
                            }
                        }
                        if !any_green {
                            let mut has_yellow_rep = false;
                            for (r_idx, p) in reps.iter().enumerate() {
                                let key = format!("B1_R{}_R{}", c_idx, r_idx);
                                let hits = spec_map.get(&key).cloned().unwrap_or_default();
                                let (off_cnt, _) = count_single_primer_off_targets(
                                    &hits,
                                    &state.target_subject_id,
                                    state.start_extract,
                                    state.end_extract,
                                );
                                if off_cnt <= 7 {
                                    has_yellow_rep = true;
                                    break;
                                }
                            }
                            if has_yellow_rep {
                                failed_r.push((c_idx, cluster.clone()));
                            }
                        }
                    }
                    
                    if !failed_f.is_empty() {
                        for (c_idx, cluster) in failed_f {
                            let offset_start = cluster[0].start + 15;
                            let offset_end = offset_start + 30;
                            let cands: Vec<PrimerCandidate> = state.f_pool
                                .iter()
                                .filter(|c| c.start >= offset_start && c.start < offset_end && !state.tested_seqs.contains(&c.seq))
                                .cloned()
                                .collect();
                            if !cands.is_empty() {
                                let reps = select_window_reps_specialized(
                                    &cands,
                                    |p| (p.tm - state.opt_tm).abs(),
                                    |p| p.start,
                                    3,
                                );
                                for (r_idx, p) in reps.iter().enumerate() {
                                    let q_name = format!("B2_F{}_R{}", c_idx, r_idx);
                                    queries_b2.push(QueryItem {
                                        id: q_name.clone(),
                                        seq: p.seq.clone(),
                                    });
                                    state.b2_mapping_f.insert(q_name, p.clone());
                                }
                            }
                        }
                    }
                    
                    if !failed_r.is_empty() {
                        for (c_idx, cluster) in failed_r {
                            let offset_start = cluster[0].start + 15;
                            let offset_end = offset_start + 30;
                            let cands: Vec<PrimerCandidate> = state.r_pool
                                .iter()
                                .filter(|c| c.start >= offset_start && c.start < offset_end && !state.tested_seqs.contains(&c.seq))
                                .cloned()
                                .collect();
                            if !cands.is_empty() {
                                let reps = select_window_reps_specialized(
                                    &cands,
                                    |p| (p.tm - state.opt_tm).abs(),
                                    |p| p.start,
                                    3,
                                );
                                for (r_idx, p) in reps.iter().enumerate() {
                                    let q_name = format!("B2_R{}_R{}", c_idx, r_idx);
                                    queries_b2.push(QueryItem {
                                        id: q_name.clone(),
                                        seq: p.seq.clone(),
                                    });
                                    state.b2_mapping_r.insert(q_name, p.clone());
                                }
                            }
                        }
                    }
                    
                    state.valid_forward.sort_by(|a, b| {
                        a.off_target_sites.cmp(&b.off_target_sites)
                            .then_with(|| b.tm.partial_cmp(&a.tm).unwrap())
                    });
                    state.valid_reverse.sort_by(|a, b| {
                        a.off_target_sites.cmp(&b.off_target_sites)
                            .then_with(|| b.tm.partial_cmp(&a.tm).unwrap())
                    });
                } else {
                    let mut failed_clusters = Vec::new();
                    let pairs_clusters = cluster_pairs(&state.pairs_pool, 30);
                    
                    for (c_idx, cluster) in pairs_clusters.iter().enumerate() {
                        let reps = state.pairs_reps_b1.get(&c_idx).cloned().unwrap_or_default();
                        let mut any_green = false;
                        for (r_idx, pair) in reps.iter().enumerate() {
                            state.tested_seqs.insert(pair.F_seq.clone());
                            state.tested_seqs.insert(pair.R_seq.clone());
                            
                            let f_key = format!("B1_P{}_R{}_F", c_idx, r_idx);
                            let r_key = format!("B1_P{}_R{}_R", c_idx, r_idx);
                            let f_hits = spec_map.get(&f_key).cloned().unwrap_or_default();
                            let r_hits = spec_map.get(&r_key).cloned().unwrap_or_default();
                            
                            let f_high_risk = has_high_risk_off_target(
                                &f_hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                                pair.F_seq.len(),
                                state.high_risk_threshold,
                            );
                            let r_high_risk = has_high_risk_off_target(
                                &r_hits,
                                &state.target_subject_id,
                                state.start_extract,
                                state.end_extract,
                                pair.R_seq.len(),
                                state.high_risk_threshold,
                            );
                            
                            if !f_high_risk && !r_high_risk {
                                let mut valid_pair = pair.clone();
                                valid_pair.F_hits = f_hits;
                                valid_pair.R_hits = r_hits;
                                state.valid_pairs.push(valid_pair);
                                any_green = true;
                            }
                        }
                        if !any_green {
                            let mut has_yellow_rep = false;
                            for (r_idx, pair) in reps.iter().enumerate() {
                                let f_key = format!("B1_P{}_R{}_F", c_idx, r_idx);
                                let r_key = format!("B1_P{}_R{}_R", c_idx, r_idx);
                                let f_hits = spec_map.get(&f_key).cloned().unwrap_or_default();
                                let r_hits = spec_map.get(&r_key).cloned().unwrap_or_default();
                                let (f_off, _) = count_single_primer_off_targets(&f_hits, &state.target_subject_id, state.start_extract, state.end_extract);
                                let (r_off, _) = count_single_primer_off_targets(&r_hits, &state.target_subject_id, state.start_extract, state.end_extract);
                                if f_off + r_off <= 7 {
                                    has_yellow_rep = true;
                                    break;
                                }
                            }
                            if has_yellow_rep {
                                failed_clusters.push((c_idx, cluster.clone()));
                            }
                        }
                    }
                    
                    if !failed_clusters.is_empty() {
                        for (c_idx, cluster) in failed_clusters {
                            let offset_f_start = cluster[0].F_start + 15;
                            let offset_f_end = offset_f_start + 30;
                            let cands: Vec<PrimerPair> = state.pairs_pool
                                .iter()
                                .filter(|p| p.F_start >= offset_f_start && p.F_start < offset_f_end 
                                           && !state.tested_seqs.contains(&p.F_seq) 
                                           && !state.tested_seqs.contains(&p.R_seq))
                                .cloned()
                                .collect();
                            if !cands.is_empty() {
                                let reps = select_window_reps_specialized(
                                    &cands,
                                    |p| p.score,
                                    |p| p.F_start,
                                    3,
                                );
                                for (r_idx, pair) in reps.iter().enumerate() {
                                    let fn_key = format!("B2_P{}_R{}_F", c_idx, r_idx);
                                    let rn_key = format!("B2_P{}_R{}_R", c_idx, r_idx);
                                    queries_b2.push(QueryItem {
                                        id: fn_key.clone(),
                                        seq: pair.F_seq.clone(),
                                    });
                                    queries_b2.push(QueryItem {
                                        id: rn_key.clone(),
                                        seq: pair.R_seq.clone(),
                                    });
                                    state.b2_mapping_pairs.insert(format!("{}_{}", c_idx, r_idx), pair.clone());
                                }
                            }
                        }
                    }
                    
                    state.valid_pairs.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
                }
            }
            
            let mut b2_file = File::create(output_query_b2)?;
            serde_json::to_writer_pretty(&mut b2_file, &queries_b2)?;
            
            let mut results_file = File::create(output_results)?;
            if state.mode == "sgrna" {
                serde_json::to_writer_pretty(&mut results_file, &state.valid_sgrnas)?;
            } else if state.mode == "unlimited" {
                let results = serde_json::json!({
                    "forward": state.valid_forward,
                    "reverse": state.valid_reverse
                });
                serde_json::to_writer_pretty(&mut results_file, &results)?;
            } else {
                serde_json::to_writer_pretty(&mut results_file, &state.valid_pairs)?;
            }
            
            let mut state_file = File::create(output_state)?;
            serde_json::to_writer_pretty(&mut state_file, &state)?;
        }
        Commands::Finalize {
            state,
            blast_b2,
            output_results,
        } => {
            let state_file = File::open(state)?;
            let mut state: State = serde_json::from_reader(state_file)?;
            
            let blast_b2_file = File::open(blast_b2)?;
            let spec_map_b2: HashMap<String, Vec<serde_json::Value>> = serde_json::from_reader(blast_b2_file)?;
            
            if state.mode == "sgrna" {
                for (q_name, sg) in &state.b2_mapping_sgrna {
                    let hits = spec_map_b2.get(q_name).cloned().unwrap_or_default();
                    let (off_cnt, _) = count_single_primer_off_targets(
                        &hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                    );
                    let high_risk = has_high_risk_off_target(
                        &hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                        sg.seq.len(),
                        state.high_risk_threshold,
                    );
                    if !high_risk {
                        let mut valid_sg = sg.clone();
                        valid_sg.hits = hits;
                        valid_sg.off_target_sites = off_cnt;
                        state.valid_sgrnas.push(valid_sg);
                    }
                }
                
                state.valid_sgrnas.sort_by(|a, b| {
                    a.off_target_sites.cmp(&b.off_target_sites)
                        .then_with(|| {
                            let a_gc_diff = (a.gc - 50.0).abs();
                            let b_gc_diff = (b.gc - 50.0).abs();
                            a_gc_diff.partial_cmp(&b_gc_diff).unwrap()
                        })
                });
                
                let mut results_file = File::create(output_results)?;
                serde_json::to_writer_pretty(&mut results_file, &state.valid_sgrnas)?;
            } else if state.mode == "unlimited" {
                for (q_name, p) in &state.b2_mapping_f {
                    let hits = spec_map_b2.get(q_name).cloned().unwrap_or_default();
                    let (off_cnt, _) = count_single_primer_off_targets(
                        &hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                    );
                    let high_risk = has_high_risk_off_target(
                        &hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                        p.seq.len(),
                        state.high_risk_threshold,
                    );
                    if !high_risk {
                        let mut valid_p = p.clone();
                        valid_p.hits = hits;
                        valid_p.off_target_sites = off_cnt;
                        state.valid_forward.push(valid_p);
                    }
                }
                
                for (q_name, p) in &state.b2_mapping_r {
                    let hits = spec_map_b2.get(q_name).cloned().unwrap_or_default();
                    let (off_cnt, _) = count_single_primer_off_targets(
                        &hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                    );
                    let high_risk = has_high_risk_off_target(
                        &hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                        p.seq.len(),
                        state.high_risk_threshold,
                    );
                    if !high_risk {
                        let mut valid_p = p.clone();
                        valid_p.hits = hits;
                        valid_p.off_target_sites = off_cnt;
                        state.valid_reverse.push(valid_p);
                    }
                }
                
                state.valid_forward.sort_by(|a, b| {
                    a.off_target_sites.cmp(&b.off_target_sites)
                        .then_with(|| b.tm.partial_cmp(&a.tm).unwrap())
                });
                state.valid_reverse.sort_by(|a, b| {
                    a.off_target_sites.cmp(&b.off_target_sites)
                        .then_with(|| b.tm.partial_cmp(&a.tm).unwrap())
                });
                
                let mut results_file = File::create(output_results)?;
                let results = serde_json::json!({
                    "forward": state.valid_forward,
                    "reverse": state.valid_reverse
                });
                serde_json::to_writer_pretty(&mut results_file, &results)?;
            } else {
                for (map_key, pair) in &state.b2_mapping_pairs {
                    let parts: Vec<&str> = map_key.split('_').collect();
                    if parts.len() != 2 { continue; }
                    let c_idx = parts[0];
                    let r_idx = parts[1];
                    let fn_key = format!("B2_P{}_R{}_F", c_idx, r_idx);
                    let rn_key = format!("B2_P{}_R{}_R", c_idx, r_idx);
                    
                    let f_hits = spec_map_b2.get(&fn_key).cloned().unwrap_or_default();
                    let r_hits = spec_map_b2.get(&rn_key).cloned().unwrap_or_default();
                    
                    let f_high_risk = has_high_risk_off_target(
                        &f_hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                        pair.F_seq.len(),
                        state.high_risk_threshold,
                    );
                    let r_high_risk = has_high_risk_off_target(
                        &r_hits,
                        &state.target_subject_id,
                        state.start_extract,
                        state.end_extract,
                        pair.R_seq.len(),
                        state.high_risk_threshold,
                    );
                    
                    if !f_high_risk && !r_high_risk {
                        let mut valid_pair = pair.clone();
                        valid_pair.F_hits = f_hits;
                        valid_pair.R_hits = r_hits;
                        state.valid_pairs.push(valid_pair);
                    }
                }
                
                state.valid_pairs.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
                
                let mut results_file = File::create(output_results)?;
                serde_json::to_writer_pretty(&mut results_file, &state.valid_pairs)?;
            }
        }
    }
    Ok(())
}
