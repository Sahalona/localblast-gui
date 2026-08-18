use crate::metrics::{
    basic_primer_metrics, calculate_primer_metrics, check_cross_dimer, reverse_complement,
};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
pub struct PrimerCandidate {
    pub seq: String,
    pub start: usize,
    pub end: usize,
    pub tm: f64,
    pub gc: f64,
    pub len: usize,
    pub dimer_consec: usize,
    pub dimer_total: usize,
    #[serde(default)]
    pub hairpin_consec: usize,
    #[serde(default)]
    pub off_target_sites: usize,
    #[serde(default)]
    pub hits: Vec<serde_json::Value>,
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
pub struct PrimerPair {
    pub F_seq: String,
    pub R_seq: String,
    pub F_start: usize,
    pub F_end: usize,
    pub R_start: usize,
    pub R_end: usize,
    pub F_tm: f64,
    pub R_tm: f64,
    pub F_gc: f64,
    pub R_gc: f64,
    pub F_len: usize,
    pub R_len: usize,
    pub product_len: usize,
    pub score: f64,
    pub dimer_consec: usize,
    pub dimer_total: usize,
    pub F_dimer: usize,
    pub R_dimer: usize,
    #[serde(default)]
    pub F_hairpin: usize,
    #[serde(default)]
    pub R_hairpin: usize,
    
    // Spec fields to be filled later
    #[serde(default)]
    pub off_target_sites: usize,
    #[serde(default)]
    pub off_targets: Vec<serde_json::Value>,
    #[serde(default)]
    pub F_hits: Vec<serde_json::Value>,
    #[serde(default)]
    pub R_hits: Vec<serde_json::Value>,
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
pub struct SgRnaCandidate {
    pub seq: String,
    pub pam: String,
    pub strand: String,
    pub start: usize,
    pub end: usize,
    pub gc: f64,
    pub tm: f64,
    
    // Spec fields to be filled later
    #[serde(default)]
    pub off_target_sites: usize,
    #[serde(default)]
    pub hits: Vec<serde_json::Value>,
}

pub fn normalize_design_range(range_val: Option<(usize, usize)>, default_start: usize, default_end: usize, template_len: usize) -> (usize, usize) {
    let (mut start, mut end) = range_val.unwrap_or((default_start, default_end));
    start = std::cmp::min(template_len, start);
    end = std::cmp::min(template_len, end);
    if end < start {
        std::mem::swap(&mut start, &mut end);
    }
    (start, end)
}

pub fn generate_primer_candidates(
    template_seq: &str,
    design_range: (usize, usize),
    min_len: usize,
    max_len: usize,
    min_tm: f64,
    max_tm: f64,
    min_gc: f64,
    max_gc: f64,
    max_dimer: usize,
    reverse: bool,
    max_3end_gc: usize,
) -> Vec<PrimerCandidate> {
    let (start_limit, end_limit) = design_range;
    
    // Parallel generation using rayon
    let candidates: Vec<PrimerCandidate> = (start_limit..end_limit)
        .into_par_iter()
        .flat_map(|start| {
            let max_len_here = std::cmp::min(max_len, end_limit - start);
            let mut local_candidates = Vec::new();
            if max_len_here >= min_len {
                for length in min_len..=max_len_here {
                    let raw_seq = &template_seq[start..start + length];
                    let seq = if reverse {
                        reverse_complement(raw_seq)
                    } else {
                        raw_seq.to_string()
                    };
                    if let Some((tm, gc)) = basic_primer_metrics(&seq) {
                        if tm >= min_tm && tm <= max_tm && gc >= min_gc && gc <= max_gc {
                            // Check GC count in last 5 bases at 3'-end
                            let gc_3end_count = if seq.len() >= 5 {
                                let last_5 = &seq[seq.len() - 5..];
                                last_5.chars().filter(|&c| c == 'G' || c == 'g' || c == 'C' || c == 'c').count()
                            } else {
                                seq.chars().filter(|&c| c == 'G' || c == 'g' || c == 'C' || c == 'c').count()
                            };
                            
                            if gc_3end_count <= max_3end_gc {
                                let metrics = calculate_primer_metrics(&seq);
                                if metrics.dimer_consec <= max_dimer && metrics.hairpin_consec <= max_dimer {
                                    local_candidates.push(PrimerCandidate {
                                        seq,
                                        start,
                                        end: start + length,
                                        tm: metrics.tm,
                                        gc: metrics.gc,
                                        len: length,
                                        dimer_consec: metrics.dimer_consec,
                                        dimer_total: metrics.dimer_total,
                                        hairpin_consec: metrics.hairpin_consec,
                                        off_target_sites: 0,
                                        hits: Vec::new(),
                                    });
                                }
                            }
                        }
                    }
                }
            }
            local_candidates
        })
        .collect();
    
    // Sort by start position
    let mut sorted = candidates;
    sorted.sort_by_key(|c| c.start);
    sorted
}

fn primer_candidate_quality(candidate: &PrimerCandidate, opt_tm: f64) -> f64 {
    let gc_penalty = (candidate.gc - 50.0).abs() / 10.0;
    (candidate.tm - opt_tm).abs() + gc_penalty + candidate.dimer_consec as f64 * 0.25
}

fn cheap_pair_quality(forward: &PrimerCandidate, reverse: &PrimerCandidate, opt_tm: f64) -> f64 {
    (forward.tm - reverse.tm).abs() * 1.5
        + (forward.tm - opt_tm).abs()
        + (reverse.tm - opt_tm).abs()
        + (forward.dimer_consec + reverse.dimer_consec) as f64 * 0.25
}

fn value_bucket(value: f64, low: f64, high: f64, bucket_count: usize) -> usize {
    if bucket_count <= 1 || high <= low {
        return 0;
    }
    let ratio = (value - low) / (high - low);
    let idx = (ratio * bucket_count as f64) as usize;
    std::cmp::min(bucket_count - 1, idx)
}

fn round_robin_groups<T: Clone>(mut groups: HashMap<usize, Vec<T>>) -> Vec<T> {
    let mut ordered = Vec::new();
    let max_len = groups.values().map(|v| v.len()).max().unwrap_or(0);
    let keys: Vec<usize> = {
        let mut k: Vec<usize> = groups.keys().cloned().collect();
        k.sort();
        k
    };
    for rank in 0..max_len {
        for key in &keys {
            if let Some(items) = groups.get_mut(key) {
                if rank < items.len() {
                    ordered.push(items[rank].clone());
                }
            }
        }
    }
    ordered
}

pub fn select_diverse_candidates(
    candidates: &[PrimerCandidate],
    opt_tm: f64,
    design_range: (usize, usize),
    limit: usize,
    bucket_count: usize,
    per_bucket: usize,
) -> Vec<PrimerCandidate> {
    if candidates.len() <= limit {
        return candidates.to_vec();
    }
    let (start_limit, end_limit) = design_range;
    let mut groups: HashMap<usize, Vec<PrimerCandidate>> = HashMap::new();
    for candidate in candidates {
        let bucket = value_bucket(candidate.start as f64, start_limit as f64, end_limit as f64, bucket_count);
        groups.entry(bucket).or_default().push(candidate.clone());
    }
    for (_bucket, items) in groups.iter_mut() {
        items.sort_by(|a, b| primer_candidate_quality(a, opt_tm).partial_cmp(&primer_candidate_quality(b, opt_tm)).unwrap());
        if items.len() > per_bucket {
            items.truncate(per_bucket);
        }
    }
    let mut selected = round_robin_groups(groups);
    if selected.len() < limit {
        let selected_seqs: HashSet<String> = selected.iter().map(|item| item.seq.clone()).collect();
        let mut leftovers: Vec<PrimerCandidate> = candidates
            .iter()
            .filter(|item| !selected_seqs.contains(&item.seq))
            .cloned()
            .collect();
        leftovers.sort_by(|a, b| primer_candidate_quality(a, opt_tm).partial_cmp(&primer_candidate_quality(b, opt_tm)).unwrap());
        let needed = limit - selected.len();
        selected.extend(leftovers.into_iter().take(needed));
    }
    selected.sort_by_key(|item| item.start);
    selected.truncate(limit);
    selected
}

fn pair_score(forward: &PrimerCandidate, reverse: &PrimerCandidate, product_len: usize, consec: usize, total: usize, opt_tm: f64, min_product: usize, max_product: usize) -> f64 {
    let tm_diff = (forward.tm - reverse.tm).abs();
    let f_opt_diff = (forward.tm - opt_tm).abs();
    let r_opt_diff = (reverse.tm - opt_tm).abs();
    let gc_balance = (forward.gc - 50.0).abs() / 10.0 + (reverse.gc - 50.0).abs() / 10.0;
    let product_mid = (min_product + max_product) as f64 / 2.0;
    let product_span = (max_product - min_product) as f64;
    let product_span = if product_span < 1.0 { 1.0 } else { product_span };
    let product_penalty = (product_len as f64 - product_mid).abs() / product_span;
    tm_diff * 2.0
        + f_opt_diff
        + r_opt_diff
        + gc_balance
        + consec as f64 * 0.8
        + total as f64 * 0.05
        + product_penalty
}

fn pair_diversity_key(pair: &PrimerPair, f_range: (usize, usize), r_range: (usize, usize), min_product: usize, max_product: usize) -> (usize, usize, usize) {
    let f_bucket = value_bucket(pair.F_start as f64, f_range.0 as f64, f_range.1 as f64, 24);
    let r_bucket = value_bucket(pair.R_start as f64, r_range.0 as f64, r_range.1 as f64, 24);
    let product_bucket = value_bucket(pair.product_len as f64, min_product as f64, max_product as f64, 20);
    (f_bucket, r_bucket, product_bucket)
}

pub fn select_diverse_pairs(pair_by_key: HashMap<(usize, usize, usize), PrimerPair>, max_pairs: usize) -> Vec<PrimerPair> {
    let mut pairs: Vec<PrimerPair> = pair_by_key.values().cloned().collect();
    pairs.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
    if pairs.len() <= max_pairs {
        let mut deduped = Vec::new();
        let mut seen_seq_pairs = HashSet::new();
        for pair in pairs {
            let seq_key = (pair.F_seq.clone(), pair.R_seq.clone());
            if seen_seq_pairs.contains(&seq_key) {
                continue;
            }
            seen_seq_pairs.insert(seq_key);
            deduped.push(pair);
        }
        return deduped;
    }
    let mut selected = Vec::new();
    let mut seen_seq_pairs = HashSet::new();
    let mut f_seq_counts = HashMap::new();
    let mut r_seq_counts = HashMap::new();
    for pair in &pairs {
        let seq_key = (pair.F_seq.clone(), pair.R_seq.clone());
        if seen_seq_pairs.contains(&seq_key) {
            continue;
        }
        let f_count = *f_seq_counts.get(&pair.F_seq).unwrap_or(&0);
        let r_count = *r_seq_counts.get(&pair.R_seq).unwrap_or(&0);
        if f_count >= 3 || r_count >= 3 {
            continue;
        }
        selected.push(pair.clone());
        seen_seq_pairs.insert(seq_key);
        f_seq_counts.insert(pair.F_seq.clone(), f_count + 1);
        r_seq_counts.insert(pair.R_seq.clone(), r_count + 1);
        if selected.len() >= max_pairs {
            return selected;
        }
    }
    if selected.len() < max_pairs {
        let mut selected_seqs: HashSet<(String, String)> = selected.iter().map(|p| (p.F_seq.clone(), p.R_seq.clone())).collect();
        for pair in &pairs {
            let seq_key = (pair.F_seq.clone(), pair.R_seq.clone());
            if selected_seqs.contains(&seq_key) {
                continue;
            }
            selected.push(pair.clone());
            selected_seqs.insert(seq_key);
            if selected.len() >= max_pairs {
                break;
            }
        }
    }
    selected
}

pub fn design_primers(
    template_seq: &str,
    target_start: usize,
    target_end: usize,
    min_tm: f64,
    opt_tm: f64,
    max_tm: f64,
    min_gc: f64,
    max_gc: f64,
    min_len: usize,
    max_len: usize,
    min_product: usize,
    max_product: usize,
    max_dimer: usize,
    f_range: Option<(usize, usize)>,
    r_range: Option<(usize, usize)>,
    max_tm_diff: f64,
    max_pairs: usize,
    max_3end_gc: usize,
) -> Vec<PrimerPair> {
    let t_len = template_seq.len();
    let f_range = normalize_design_range(f_range, 0, target_start, t_len);
    let r_range = normalize_design_range(r_range, target_end, t_len, t_len);
    
    let f_candidates = generate_primer_candidates(template_seq, f_range, min_len, max_len, min_tm, max_tm, min_gc, max_gc, max_dimer, false, max_3end_gc);
    let r_candidates = generate_primer_candidates(template_seq, r_range, min_len, max_len, min_tm, max_tm, min_gc, max_gc, max_dimer, true, max_3end_gc);
    
    let f_candidates = select_diverse_candidates(&f_candidates, opt_tm, f_range, 720, 48, 18);
    let r_candidates = select_diverse_candidates(&r_candidates, opt_tm, r_range, 1200, 48, 18);
    
    let r_starts: Vec<usize> = r_candidates.iter().map(|c| c.start).collect();
    
    let mut pair_by_key: HashMap<(usize, usize, usize), PrimerPair> = HashMap::new();
    let pair_pool_limit = max_pairs * 4;
    
    // Group F candidates into buckets to preserve coordinate diversity
    let mut f_groups: HashMap<usize, Vec<PrimerCandidate>> = HashMap::new();
    for candidate in &f_candidates {
        let bucket = value_bucket(candidate.start as f64, f_range.0 as f64, f_range.1 as f64, 36);
        f_groups.entry(bucket).or_default().push(candidate.clone());
    }
    for (_bucket, items) in f_groups.iter_mut() {
        items.sort_by(|a, b| primer_candidate_quality(a, opt_tm).partial_cmp(&primer_candidate_quality(b, opt_tm)).unwrap());
    }
    let f_scan_order = round_robin_groups(f_groups);
    
    for f in f_scan_order {
        let r_start_min = f.start + min_product;
        let r_start_max = f.start + max_product;
        
        let left = match r_starts.binary_search(&r_start_min) {
            Ok(idx) => idx,
            Err(idx) => idx,
        };
        let right = match r_starts.binary_search(&r_start_max) {
            Ok(idx) => idx,
            Err(idx) => idx,
        };
        
        if left >= r_candidates.len() {
            continue;
        }
        let right = std::cmp::min(right, r_candidates.len());
        let mut r_window = r_candidates[left..right].to_vec();
        r_window.sort_by(|a, b| cheap_pair_quality(&f, a, opt_tm).partial_cmp(&cheap_pair_quality(&f, b, opt_tm)).unwrap());
        if r_window.len() > 90 {
            r_window.truncate(90);
        }
        
        for r in r_window {
            if f.end >= r.start {
                continue;
            }
            if (f.tm - r.tm).abs() > max_tm_diff {
                continue;
            }
            let product_len = r.end - f.start;
            if product_len >= min_product && product_len <= max_product {
                let (consec, total) = check_cross_dimer(&f.seq, &r.seq);
                if consec > max_dimer {
                    continue;
                }
                let score = pair_score(&f, &r, product_len, consec, total, opt_tm, min_product, max_product);
                let pair = PrimerPair {
                    F_seq: f.seq.clone(),
                    R_seq: r.seq.clone(),
                    F_start: f.start,
                    F_end: f.end,
                    R_start: r.start,
                    R_end: r.end,
                    F_tm: f.tm,
                    R_tm: r.tm,
                    F_gc: f.gc,
                    R_gc: r.gc,
                    F_len: f.len,
                    R_len: r.len,
                    product_len,
                    score,
                    dimer_consec: consec,
                    dimer_total: total,
                    F_dimer: f.dimer_consec,
                    R_dimer: r.dimer_consec,
                    F_hairpin: f.hairpin_consec,
                    R_hairpin: r.hairpin_consec,
                    off_target_sites: 0,
                    off_targets: Vec::new(),
                    F_hits: Vec::new(),
                    R_hits: Vec::new(),
                };
                let div_key = pair_diversity_key(&pair, f_range, r_range, min_product, max_product);
                let existing = pair_by_key.get(&div_key);
                if existing.is_none() || pair.score < existing.unwrap().score {
                    pair_by_key.insert(div_key, pair);
                }
                if pair_by_key.len() >= pair_pool_limit {
                    break;
                }
            }
        }
        if pair_by_key.len() >= pair_pool_limit {
            break;
        }
    }
    
    select_diverse_pairs(pair_by_key, max_pairs)
}

pub fn design_sgrnas(
    template_seq: &str,
    min_len: usize,
    max_len: usize,
    min_gc: f64,
    max_gc: f64,
    search_start: usize,
    search_end: Option<usize>,
) -> Vec<SgRnaCandidate> {
    let t_len = template_seq.len();
    let search_end = std::cmp::min(t_len, search_end.unwrap_or(t_len));
    let search_start = std::cmp::min(t_len, search_start);
    
    let mut sgrnas = Vec::new();
    
    // 1. Plus strand scan: N(l)NGG
    for l in min_len..=max_len {
        let total_len = l + 3;
        if search_end < total_len {
            continue;
        }
        for i in search_start..=(search_end - total_len) {
            let seq_23 = &template_seq[i..i + total_len];
            let guide = &seq_23[..l];
            let pam = &seq_23[l..];
            if pam.ends_with("GG") {
                let gc_count = guide.chars().filter(|&c| c == 'G' || c == 'C').count();
                let gc_pct = (gc_count as f64 / l as f64) * 100.0;
                if gc_pct >= min_gc && gc_pct <= max_gc {
                    if !guide.contains("TTTT") {
                        let tm_val = 2.0 * guide.chars().filter(|&c| c == 'A' || c == 'T').count() as f64
                            + 4.0 * guide.chars().filter(|&c| c == 'G' || c == 'C').count() as f64;
                        sgrnas.push(SgRnaCandidate {
                            seq: guide.to_string(),
                            pam: pam.to_string(),
                            strand: "+".to_string(),
                            start: i,
                            end: i + l,
                            gc: gc_pct,
                            tm: tm_val,
                            off_target_sites: 0,
                            hits: Vec::new(),
                        });
                    }
                }
            }
        }
    }
    
    // 2. Minus strand scan: CCN(l)
    for l in min_len..=max_len {
        let total_len = l + 3;
        if search_end < total_len {
            continue;
        }
        for i in search_start..=(search_end - total_len) {
            let seq_23 = &template_seq[i..i + total_len];
            let pam_cc = &seq_23[..3];
            let target_20 = &seq_23[3..];
            if pam_cc.starts_with("CC") {
                let guide = reverse_complement(target_20);
                let gc_count = guide.chars().filter(|&c| c == 'G' || c == 'C').count();
                let gc_pct = (gc_count as f64 / l as f64) * 100.0;
                if gc_pct >= min_gc && gc_pct <= max_gc {
                    if !guide.contains("TTTT") {
                        let tm_val = 2.0 * guide.chars().filter(|&c| c == 'A' || c == 'T').count() as f64
                            + 4.0 * guide.chars().filter(|&c| c == 'G' || c == 'C').count() as f64;
                        sgrnas.push(SgRnaCandidate {
                            seq: guide,
                            pam: reverse_complement(pam_cc),
                            strand: "-".to_string(),
                            start: i + 3,
                            end: i + 3 + l,
                            gc: gc_pct,
                            tm: tm_val,
                            off_target_sites: 0,
                            hits: Vec::new(),
                        });
                    }
                }
            }
        }
    }
    
    sgrnas.sort_by(|a, b| {
        let a_gc_diff = (a.gc - 50.0).abs();
        let b_gc_diff = (b.gc - 50.0).abs();
        a_gc_diff.partial_cmp(&b_gc_diff).unwrap()
            .then_with(|| b.tm.partial_cmp(&a.tm).unwrap())
    });
    
    sgrnas
}

pub fn cluster_candidates<T>(candidates: &[T], key_start: fn(&T) -> usize, window: usize) -> Vec<Vec<T>>
where
    T: Clone,
{
    if candidates.is_empty() {
        return Vec::new();
    }
    let mut clusters: Vec<Vec<T>> = Vec::new();
    for item in candidates {
        let start = key_start(item);
        let mut added = false;
        for cluster in &mut clusters {
            let cluster_start = key_start(&cluster[0]);
            if start >= cluster_start && start < cluster_start + window {
                cluster.push(item.clone());
                added = true;
                break;
            }
        }
        if !added {
            clusters.push(vec![item.clone()]);
        }
    }
    clusters
}

pub fn cluster_pairs(pairs: &[PrimerPair], window: usize) -> Vec<Vec<PrimerPair>> {
    if pairs.is_empty() {
        return Vec::new();
    }
    let mut clusters: Vec<Vec<PrimerPair>> = Vec::new();
    for pair in pairs {
        let mut added = false;
        for cluster in &mut clusters {
            let rep = &cluster[0];
            if pair.F_start >= rep.F_start && pair.F_start < rep.F_start + window &&
               pair.R_start >= rep.R_start && pair.R_start < rep.R_start + window {
                cluster.push(pair.clone());
                added = true;
                break;
            }
        }
        if !added {
            clusters.push(vec![pair.clone()]);
        }
    }
    clusters
}

pub fn select_window_reps<T>(
    cluster: &[T],
    key_start: fn(&T) -> usize,
    opt_tm: Option<f64>,
    score_key: Option<fn(&T) -> f64>,
    n: usize,
) -> Vec<T>
where
    T: Clone,
{
    if cluster.is_empty() {
        return Vec::new();
    }
    if cluster.len() <= n {
        return cluster.to_vec();
    }
    let mut sorted_by_score = cluster.to_vec();
    if let Some(sk) = score_key {
        sorted_by_score.sort_by(|a, b| sk(a).partial_cmp(&sk(b)).unwrap());
    } else if let Some(opt) = opt_tm {
        // Assume T has some tm attribute. For simplicity, we fallback to position if T is generic.
        // Actually, we'll specialize this function or pass key functions.
        // Let's pass a key function or just sort by a scoring closure.
    }
    
    // Instead of completely generic select_window_reps, let's write specialized helpers
    // or just implement a custom rep selection logic.
    sorted_by_score
}

pub fn select_window_reps_specialized<T: Clone>(
    cluster: &[T],
    score_fn: impl Fn(&T) -> f64,
    pos_fn: impl Fn(&T) -> usize,
    n: usize,
) -> Vec<T> {
    if cluster.is_empty() {
        return Vec::new();
    }
    if cluster.len() <= n {
        return cluster.to_vec();
    }
    let mut sorted_by_score = cluster.to_vec();
    sorted_by_score.sort_by(|a, b| score_fn(a).partial_cmp(&score_fn(b)).unwrap());
    
    let rep1 = sorted_by_score[0].clone();
    let mut sorted_by_pos = cluster.to_vec();
    sorted_by_pos.sort_by_key(|x| pos_fn(x));
    
    let mut selected = vec![rep1];
    
    // Help identify uniqueness. Since T might not implement Eq/Hash, we compare pos and seq if we can.
    // Or we just compare starting positions as proxy.
    if n >= 2 {
        for cand in &sorted_by_pos {
            if pos_fn(cand) != pos_fn(&selected[0]) {
                selected.push(cand.clone());
                break;
            }
        }
    }
    if n >= 3 {
        for cand in sorted_by_pos.iter().rev() {
            if selected.iter().all(|x| pos_fn(x) != pos_fn(cand)) {
                selected.push(cand.clone());
                break;
            }
        }
    }
    
    // If we couldn't find unique positions, just pad with sorted_by_score elements
    while selected.len() < n && selected.len() < cluster.len() {
        for item in &sorted_by_score {
            if selected.iter().all(|x| pos_fn(x) != pos_fn(item)) {
                selected.push(item.clone());
                break;
            }
        }
        // emergency fallback
        if selected.len() < n {
            selected.push(sorted_by_score[selected.len()].clone());
        }
    }
    
    selected
}


pub fn cluster_candidates_shifted<T, F>(
    candidates: &[T],
    key_start: F,
    window: usize,
    shift: usize,
) -> Vec<Vec<T>>
where
    T: Clone,
    F: Fn(&T) -> usize,
{
    if candidates.is_empty() {
        return Vec::new();
    }
    let mut clusters: Vec<Vec<T>> = Vec::new();
    for item in candidates {
        let start_val = key_start(item);
        let mut added = false;
        for cluster in &mut clusters {
            let rep = &cluster[0];
            let rep_start = key_start(rep);
            let rep_bin = (rep_start as isize - shift as isize) / window as isize;
            let item_bin = (start_val as isize - shift as isize) / window as isize;
            if rep_bin == item_bin {
                cluster.push(item.clone());
                added = true;
                break;
            }
        }
        if !added {
            clusters.push(vec![item.clone()]);
        }
    }
    clusters
}

pub fn cluster_pairs_shifted(pairs: &[PrimerPair], window: usize, shift: usize) -> Vec<Vec<PrimerPair>> {
    if pairs.is_empty() {
        return Vec::new();
    }
    let mut clusters: Vec<Vec<PrimerPair>> = Vec::new();
    for pair in pairs {
        let mut added = false;
        for cluster in &mut clusters {
            let rep = &cluster[0];
            let rep_f_bin = (rep.F_start as isize - shift as isize) / window as isize;
            let rep_r_bin = (rep.R_start as isize - shift as isize) / window as isize;
            let pair_f_bin = (pair.F_start as isize - shift as isize) / window as isize;
            let pair_r_bin = (pair.R_start as isize - shift as isize) / window as isize;
            if rep_f_bin == pair_f_bin && rep_r_bin == pair_r_bin {
                cluster.push(pair.clone());
                added = true;
                break;
            }
        }
        if !added {
            clusters.push(vec![pair.clone()]);
        }
    }
    clusters
}
