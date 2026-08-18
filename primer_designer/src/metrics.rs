pub fn clean_dna_seq(seq: &str) -> String {
    seq.to_uppercase()
        .chars()
        .filter(|&c| c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'U' || c == 'N')
        .collect()
}

pub fn reverse_complement(seq: &str) -> String {
    seq.chars()
        .rev()
        .map(|c| match c {
            'A' | 'a' => 'T',
            'T' | 't' | 'U' | 'u' => 'A',
            'C' | 'c' => 'G',
            'G' | 'g' => 'C',
            'N' | 'n' => 'N',
            _ => 'N',
        })
        .collect()
}

pub fn calculate_nn_tm(seq: &str) -> Option<f64> {
    let clean = clean_dna_seq(seq);
    let len = clean.len();
    if len < 8 {
        return None;
    }
    
    let mut dh = 0.0;
    let mut ds = 0.0;
    
    for c in clean.chars() {
        if c != 'A' && c != 'T' && c != 'C' && c != 'G' && c != 'U' {
            return None;
        }
    }
    
    let chars: Vec<char> = clean.chars().map(|c| if c == 'U' { 'T' } else { c }).collect();
    
    // Nearest-neighbor doublets (SantaLucia 1998 parameters)
    for i in 0..(len - 1) {
        let d = (chars[i], chars[i+1]);
        let (h, s) = match d {
            ('A', 'A') | ('T', 'T') => (-7.6, -21.3),
            ('A', 'T') => (-7.2, -20.4),
            ('T', 'A') => (-7.2, -21.3),
            ('C', 'A') | ('T', 'G') => (-8.5, -22.7),
            ('G', 'T') | ('A', 'C') => (-8.4, -22.4),
            ('C', 'T') | ('A', 'G') => (-7.8, -21.0),
            ('G', 'A') | ('T', 'C') => (-8.2, -22.2),
            ('C', 'G') => (-10.6, -27.2),
            ('G', 'C') => (-9.8, -24.4),
            ('G', 'G') | ('C', 'C') => (-8.0, -19.9),
            _ => return None,
        };
        dh += h;
        ds += s;
    }
    
    // Initiation penalties (SantaLucia 1998)
    // 5' end
    let (h_init5, s_init5) = match chars[0] {
        'A' | 'T' => (2.3, 4.1),
        'C' | 'G' => (0.1, -2.8),
        _ => return None,
    };
    dh += h_init5;
    ds += s_init5;
    
    // 3' end
    let (h_init3, s_init3) = match chars[len - 1] {
        'A' | 'T' => (2.3, 4.1),
        'C' | 'G' => (0.1, -2.8),
        _ => return None,
    };
    dh += h_init3;
    ds += s_init3;
    
    // Salt correction (50 mM Na+)
    let salt_corr = 0.368 * (len - 1) as f64 * 0.05f64.ln();
    ds += salt_corr;
    
    // R * ln(Ct) where Ct = 250 nM = 2.5e-7 M
    let r: f64 = 1.9872;
    let ct: f64 = 2.5e-7;
    let r_ln_ct = r * ct.ln();
    
    let tm = (dh * 1000.0) / (ds + r_ln_ct) - 273.15;
    Some(tm)
}

pub fn check_hairpin(seq: &str) -> usize {
    let cleaned = clean_dna_seq(seq);
    let bytes = cleaned.as_bytes();
    let n = bytes.len();
    if n < 5 {
        return 0;
    }
    let mut max_stem = 0;
    for i in 0..n {
        for j in (i + 4)..n {
            let mut len = 0;
            while i + len < j - len {
                let c1 = bytes[i + len];
                let c2 = bytes[j - len];
                let is_match = (c1 == b'A' && c2 == b'T') ||
                               (c1 == b'T' && c2 == b'A') ||
                               (c1 == b'G' && c2 == b'C') ||
                               (c1 == b'C' && c2 == b'G');
                if is_match {
                    len += 1;
                    if j as isize - i as isize - 2 * len as isize + 1 >= 3 {
                        if len > max_stem {
                            max_stem = len;
                        }
                    } else {
                        break;
                    }
                } else {
                    break;
                }
            }
        }
    }
    max_stem
}

pub fn basic_primer_metrics(seq: &str) -> Option<(f64, f64)> {
    let length = seq.len();
    if length == 0 {
        return None;
    }
    let mut a_count = 0;
    let mut t_count = 0;
    let mut g_count = 0;
    let mut c_count = 0;
    for c in seq.chars() {
        match c {
            'A' => a_count += 1,
            'T' | 'U' => t_count += 1,
            'G' => g_count += 1,
            'C' => c_count += 1,
            'N' => {}
            _ => return None,
        }
    }
    let gc_count = g_count + c_count;
    let gc = (gc_count as f64 / length as f64) * 100.0;
    
    // Attempt thermodynamic Tm calculation first, fallback if unavailable
    let tm = if let Some(nn_tm) = calculate_nn_tm(seq) {
        nn_tm
    } else {
        if length < 14 {
            2.0 * (a_count + t_count) as f64 + 4.0 * gc_count as f64
        } else {
            64.9 + 41.0 * (gc_count as f64 - 16.4) / length as f64
        }
    };
    Some((tm, gc))
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
pub struct PrimerMetrics {
    pub length: usize,
    pub gc: f64,
    pub tm: f64,
    pub gc_3end: usize,
    pub dimer_consec: usize,
    pub dimer_total: usize,
    pub hairpin_consec: usize,
    pub seq: String,
}

pub fn calculate_primer_metrics(seq: &str) -> PrimerMetrics {
    let cleaned = clean_dna_seq(seq);
    let length = cleaned.len();
    if length == 0 {
        return PrimerMetrics {
            length: 0,
            gc: 0.0,
            tm: 0.0,
            gc_3end: 0,
            dimer_consec: 0,
            dimer_total: 0,
            hairpin_consec: 0,
            seq: String::new(),
        };
    }
    let mut a_count = 0;
    let mut t_count = 0;
    let mut g_count = 0;
    let mut c_count = 0;
    for c in cleaned.chars() {
        match c {
            'A' => a_count += 1,
            'T' | 'U' => t_count += 1,
            'G' => g_count += 1,
            'C' => c_count += 1,
            _ => {}
        }
    }
    let gc_count = g_count + c_count;
    let gc = (gc_count as f64 / length as f64) * 100.0;
    
    let tm = if let Some(nn_tm) = calculate_nn_tm(&cleaned) {
        nn_tm
    } else {
        if length < 14 {
            2.0 * (a_count + t_count) as f64 + 4.0 * gc_count as f64
        } else {
            64.9 + 41.0 * (gc_count as f64 - 16.4) / length as f64
        }
    };
    
    let last_5_len = if length >= 5 { 5 } else { length };
    let last_5 = &cleaned[length - last_5_len..];
    let gc_3end = last_5.chars().filter(|&c| c == 'G' || c == 'C').count();
    
    // Correct dimer: two separate molecules aligning
    let (dimer_consec, dimer_total) = check_cross_dimer(&cleaned, &cleaned);
    let hairpin_consec = check_hairpin(&cleaned);
    
    PrimerMetrics {
        length,
        gc,
        tm,
        gc_3end,
        dimer_consec,
        dimer_total,
        hairpin_consec,
        seq: cleaned,
    }
}

pub fn check_cross_dimer(seq1: &str, seq2: &str) -> (usize, usize) {
    let s1 = clean_dna_seq(seq1);
    let s2 = clean_dna_seq(seq2);
    let l1 = s1.len();
    let l2 = s2.len();
    if l1 == 0 || l2 == 0 {
        return (0, 0);
    }
    let rev_s2 = reverse_complement(&s2);
    let mut max_consec = 0;
    let mut max_total = 0;
    
    let s1_bytes = s1.as_bytes();
    let rev_s2_bytes = rev_s2.as_bytes();
    let sl1 = l1 as isize;
    let sl2 = l2 as isize;
    
    for offset in (-sl2 + 1)..sl1 {
        let mut current_consec = 0;
        let mut current_total = 0;
        for i in 0..l1 {
            let j = i as isize + offset;
            if j >= 0 && j < sl2 {
                let j_idx = j as usize;
                let c1 = s1_bytes[i];
                let c2 = rev_s2_bytes[j_idx];
                let is_match = (c1 == b'A' && c2 == b'T') ||
                               (c1 == b'T' && c2 == b'A') ||
                               (c1 == b'G' && c2 == b'C') ||
                               (c1 == b'C' && c2 == b'G');
                if is_match {
                    current_consec += 1;
                    current_total += 1;
                    if current_consec > max_consec {
                        max_consec = current_consec;
                    }
                } else {
                    current_consec = 0;
                }
            }
        }
        if current_total > max_total {
            max_total = current_total;
        }
    }
    (max_consec, max_total)
}
