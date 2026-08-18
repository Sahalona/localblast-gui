pub fn extract_sbjct_range(alignment_text: &str) -> Option<(i64, i64)> {
    let mut coords = Vec::new();
    for line in alignment_text.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("Sbjct") {
            let parts: Vec<&str> = trimmed.split_whitespace().collect();
            if parts.len() >= 4 {
                if let (Ok(s), Ok(e)) = (parts[1].parse::<i64>(), parts[3].parse::<i64>()) {
                    coords.push(s);
                    coords.push(e);
                }
            }
        }
    }
    if coords.is_empty() {
        None
    } else {
        Some((coords[0], coords[coords.len() - 1]))
    }
}

pub fn parse_identity(identity: &str) -> Option<(usize, usize, f64)> {
    let parts: Vec<&str> = identity.split_whitespace().collect();
    if parts.is_empty() {
        return None;
    }
    let ratio_part = parts[0];
    let ratio_parts: Vec<&str> = ratio_part.split('/').collect();
    if ratio_parts.len() != 2 {
        return None;
    }
    let matches = ratio_parts[0].parse::<usize>().ok()?;
    let total = ratio_parts[1].parse::<usize>().ok()?;
    
    let pct = if parts.len() >= 2 {
        let pct_str = parts[1].trim_matches(|c| c == '(' || c == ')' || c == '%');
        pct_str.parse::<f64>().unwrap_or(0.0)
    } else {
        0.0
    };
    
    Some((matches, total, pct))
}

pub fn check_primer_binding(hit: &serde_json::Value) -> bool {
    // If length is stored as a string or number, parse it
    let aln_len = if let Some(length_str) = hit.get("length").and_then(|v| v.as_str()) {
        length_str.parse::<usize>().unwrap_or(0)
    } else if let Some(length_num) = hit.get("length").and_then(|v| v.as_u64()) {
        length_num as usize
    } else {
        0
    };
    
    let mut ident_pct = 100.0;
    if let Some(identity_str) = hit.get("identity").and_then(|v| v.as_str()) {
        if let Some((_, _, pct)) = parse_identity(identity_str) {
            ident_pct = pct;
        }
    }
    
    aln_len >= 14 && ident_pct >= 80.0
}

pub fn count_single_primer_off_targets(
    hits: &[serde_json::Value],
    target_subject_id: &str,
    start_extract: i64,
    end_extract: i64,
) -> (usize, Vec<serde_json::Value>) {
    let mut count = 0;
    let mut off_hits = Vec::new();
    
    for h in hits {
        if !check_primer_binding(h) {
            continue;
        }
        
        let mut is_target_locus = false;
        let h_subject_id = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("");
        if h_subject_id == target_subject_id {
            if let Some(align_text) = h.get("alignment_text").and_then(|v| v.as_str()) {
                if let Some((hs, he)) = extract_sbjct_range(align_text) {
                    let h_min = std::cmp::min(hs, he);
                    let h_max = std::cmp::max(hs, he);
                    if h_min >= (start_extract - 50) && h_max <= (end_extract + 50) {
                        is_target_locus = true;
                    }
                }
            } else {
                let sstart = h.get("sstart").or_else(|| h.get("s_start")).and_then(|v| v.as_i64()).unwrap_or(0);
                let send = h.get("send").or_else(|| h.get("s_end")).and_then(|v| v.as_i64()).unwrap_or(0);
                let h_min = std::cmp::min(sstart, send);
                let h_max = std::cmp::max(sstart, send);
                if h_min >= (start_extract - 50) && h_max <= (end_extract + 50) && h_min > 0 {
                    is_target_locus = true;
                }
            }
        }
        
        if !is_target_locus {
            count += 1;
            off_hits.push(h.clone());
        }
    }
    (count, off_hits)
}

pub fn has_high_risk_off_target(
    hits: &[serde_json::Value],
    target_subject_id: &str,
    start_extract: i64,
    end_extract: i64,
    query_length: usize,
    high_risk_threshold: usize,
) -> bool {
    let mut hits_with_k = Vec::new();
    for h in hits {
        if !check_primer_binding(h) {
            continue;
        }
        
        let mut is_target_locus = false;
        let h_subject_id = h.get("subject_id").and_then(|v| v.as_str()).unwrap_or("");
        if h_subject_id == target_subject_id {
            if let Some(align_text) = h.get("alignment_text").and_then(|v| v.as_str()) {
                if let Some((hs, he)) = extract_sbjct_range(align_text) {
                    let h_min = std::cmp::min(hs, he);
                    let h_max = std::cmp::max(hs, he);
                    if h_min >= (start_extract - 50) && h_max <= (end_extract + 50) {
                        is_target_locus = true;
                    }
                }
            } else {
                let sstart = h.get("sstart").or_else(|| h.get("s_start")).and_then(|v| v.as_i64()).unwrap_or(0);
                let send = h.get("send").or_else(|| h.get("s_end")).and_then(|v| v.as_i64()).unwrap_or(0);
                let h_min = std::cmp::min(sstart, send);
                let h_max = std::cmp::max(sstart, send);
                if h_min >= (start_extract - 50) && h_max <= (end_extract + 50) && h_min > 0 {
                    is_target_locus = true;
                }
            }
        }
        
        if !is_target_locus {
            let q_end = h.get("q_end").and_then(|v| v.as_i64()).unwrap_or(0) as usize;
            let q_start = h.get("q_start").and_then(|v| v.as_i64()).unwrap_or(0) as usize;
            let max_q = std::cmp::max(q_start, q_end);
            let k = if query_length >= max_q {
                query_length - max_q
            } else {
                0
            };
            hits_with_k.push((k, h.clone()));
        }
    }
    
    // Sort by k ascending
    hits_with_k.sort_by_key(|item| item.0);
    
    for (k, h) in hits_with_k {
        let threshold = high_risk_threshold + 2 * k;
        if threshold > query_length {
            // Optimization: Since remaining hits have even larger k (hence even larger threshold),
            // and the threshold exceeds the query length, they can never be high-risk!
            break;
        }
        
        let mut matches = 0;
        let mut align_len = 0;
        
        if let Some(identity_str) = h.get("identity").and_then(|v| v.as_str()) {
            if let Some((m, al, _)) = parse_identity(identity_str) {
                matches = m;
                align_len = al;
            }
        } else {
            align_len = h.get("length").and_then(|v| v.as_i64()).unwrap_or(0) as usize;
            matches = h.get("nident").and_then(|v| v.as_i64()).unwrap_or(0) as usize;
        }
        
        if align_len > 0 {
            let errors = if align_len >= matches { align_len - matches } else { 0 };
            let threshold = high_risk_threshold + 2 * k + 3 * errors;
            if align_len >= threshold {
                return true;
            }
        }
    }
    
    false
}
