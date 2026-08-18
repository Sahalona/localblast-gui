#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Local BLAST Graphical Interface Tool / 本地 BLAST 图形界面工具
================================
"""

import os
import re
import sys
import shutil
import json
import logging
import argparse
import subprocess
import tempfile
import threading
import traceback
import time
from bisect import bisect_left, bisect_right
from datetime import datetime

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext

# =========================================================
# Multilingual Support Configuration / 多语言配置
# =========================================================
I18N = {
    "en": {
        "title": "Local BLAST GUI Tool",
        "menu_file": "File",
        "menu_design": "Design",
        "menu_set_rust_path": "Set primer-designer path",
        "rust_bin_not_found_title": "primer-designer Not Found",
        "rust_bin_not_found_msg": "Warning: The primer design core component ('primer-designer') was not found in the current directory, the script directory, or target/release/.\n\nPlease compile/build it or place it in the same directory as this script.\n\nYou can also click the 'Design' menu button to manually specify the path.",
        "menu_save_project": "Save Project",
        "menu_load_project": "Load Project",
        "menu_import_raw": "Load Raw BLAST Results...",
        "menu_exit": "Exit",
        "menu_help": "Help",
        "menu_install_help": "BLAST+ Installation Guide",
        "menu_check_env": "Check BLAST+ Environment",
        "menu_lang": "Language",
        "menu_loglevel": "Log Level",
        "lang_name": "English",
        "tab_db": "① Build Database",
        "tab_run": "② Run BLAST",
        "tab_result": "③ View Results",
        "status_ready": "Ready",
        "status_working": "Processing...",
        "db_frm_title": "Select FASTA and Build BLAST Database",
        "db_fasta_label": "FASTA Files:",
        "db_browse": "Browse...",
        "db_type_label": "Sequence Type:",
        "db_auto": "Auto Detect",
        "db_nucl": "Nucleotide (nucl)",
        "db_prot": "Protein (prot)",
        "db_name_label": "Database Name:",
        "db_out_dir_label": "Output Directory (Optional):",
        "db_browse_dir_title": "Select Database Output Directory",
        "db_build_btn": "Build Database",
        "db_log_label": "Log Stream (Real-time Logger):",
        "db_current_label": "Current DB:",
        "db_info_btn": "DB Details",
        "db_info_title": "Database Details",
        "msg_select_db": "Please build or select a database first.",
        "msg_db_info_err": "Cannot get database info:",
        "msg_select_fasta": "Please select a FASTA file first.",
        "msg_file_not_exist": "File does not exist:",
        "msg_blast_not_found": "BLAST+ not found in system PATH.",
        "msg_view_install_guide": "Would you like to view the installation guide now?",
        "log_auto_type": "Sequence type auto-detected as: {type}",
        "log_build_start": "Starting build database ({type})...",
        "log_merging": "Merging {count} files...",
        "log_merge_err": "File merge failed: {err}",
        "log_build_done": "Database build complete, switch to 'Run BLAST' tab to start.",
        "log_build_fail": "Build failed",
        "db_history_prompt": "Select from history...",
        "db_history_none": "No history",
        "db_created_tag": "[Created by App]",
        "confirm_delete_hist": "Remove database \"{name}\" from history?",
        "confirm_physical_delete": "\n\n⚠️ Warning: This was created by the app. Clicking 'Yes' will PHYSICALLY DELETE all its index files!",
        "confirm_no_delete": "\n(This won't delete actual database files)",
        "msg_del_hist_prompt": "Please select a history item to remove first.",
        "msg_del_success": "Removed successfully",
        "run_db_frm": "Database",
        "run_db_none": "(No database built/selected)",
        "run_hist_label": "History:",
        "run_del_btn": "Remove Record",
        "run_browse_btn": "Browse Existing...",
        "run_query_frm": "Query Sequence",
        "run_paste_mode": "Paste Sequence",
        "run_file_mode": "Import from FASTA",
        "run_query_prompt": "Input sequence (either paste FASTA content directly below, or select a file to import):",
        "run_import_btn": "Import",
        "run_param_frm": "BLAST Parameters",
        "run_qtype_label": "Query Type:",
        "run_prog_label": "BLAST Program:",
        "run_evalue_label": "E-value Threshold:",
        "run_max_targets": "Max Target Seqs:",
        "run_matrix_label": "Score Matrix:",
        "run_extra_label": "Extra Args:",
        "run_short_mode": "Short seq / Primer mode (~15-30bp)",
        "run_remote_chk": "Use NCBI Remote BLAST",
        "run_remote_db": "Remote DB Name:",
        "run_revcomp_btn": "Reverse Comp",
        "run_clean_btn": "Clean Seq",
        "run_trans_btn": "6-Frame Trans",
        "run_clear_btn": "Clear All",
        "btn_search_more_primers": "Search More Primers",
        "run_start_btn": "Start BLAST",
        "run_stop_btn": "Stop BLAST",
        "run_log_label": "Run Log:",
        "run_status_ready": "Ready",
        "run_status_running": "Running {prog}...",
        "run_status_cancel": "BLAST cancelled",
        "run_status_fail": "BLAST failed",
        "run_status_done": "Done, results loaded in 'View Results' tab",
        "primer_design_failed_msg": "No primers could be designed with the current settings. Please adjust your parameters (e.g. Tm range, GC range, product size, or flanking length) and try again.",
        "primer_design_failed_title": "Primer Design Failed",
        "primer_design_timeout_msg": "Primer candidate search reached the time limit before enough valid pairs were found. Narrow the design ranges or product length range, or relax primer constraints and try again.",
        "primer_design_timeout_title": "Primer Design Timed Out",
        "primer_status_parsing_spec": "Parsing specificity BLAST results...",
        "primer_status_calculating_offtarget": "Calculating off-target amplification sites...",
        "primer_design_mode_label": "Design Mode:",
        "primer_design_mode_standard": "Standard Primers",
        "primer_design_mode_sgrna": "sgRNA Design",
        "primer_product_mode_unlimited": "Unlimited",
        "remote_warn_title": "Remote BLAST Warning",
        "remote_warn_msg": "You selected NCBI Remote BLAST.\n\nNote: This will send your sequence to NCBI servers and queue it.\nIt may take MINS or HOURS. Continue?",
        "msg_remote_db_err": "Remote DB name (e.g. nr, nt) is required for remote BLAST.",
        "msg_enter_query": "Please enter query sequence.",
        "msg_db_not_found": "Database '{db}' not found.",
        "msg_no_db_selected": "No database selected.",
        "msg_gene_not_found": "Gene/sequence '{gene}' not found in database '{db}'.",
        "query_placeholder": ">my_query\nATCGATCGATCGATCGATCG\n\n# Or directly input a database gene name to index the whole gene:\n# >genename\n# Or specify a region range and query database:\n# >genename,range=100-200,database=basename\n# >genename,range=100-*,database=basename\n# >genename,range=*-200,database=basename",
        "msg_invalid_seq": "Invalid sequence detected (contains numbers/spaces).\nPlease use 'Clean Seq' first.",
        "msg_select_query_file": "Please select a valid query file.",
        "msg_read_query_err": "Cannot read/validate query file:",
        "msg_auto_prog_err": "Cannot auto-match program, please select manually.",
        "res_hit_list": "Hit List (Click to expand):",
        "res_col_query": "Query / Subject",
        "res_col_identity": "Identity",
        "res_col_evalue": "E-value",
        "res_col_score": "Score",
        "res_col_length": "Length",
        "res_filter_label": "Filter:",
        "res_tab_graph": "Graphical Summary",
        "res_tab_align": "Alignment",
        "res_tab_raw": "Raw Output",
        "res_tab_primer": "Primer Analysis",
        "primer_not_nucl": "Primer analysis is only applicable for nucleotide sequences.",
        "primer_not_short_mode": "Primer analysis is only enabled in Short seq / Primer mode.",
        "primer_no_seq": "Original query sequence not available.",
        "primer_seq": "Primer Sequence (5'-3'):",
        "primer_len": "Length:",
        "primer_gc": "GC Content:",
        "primer_tm": "Tm (Melting Temp):",
        "primer_3gc": "3' End G/C Count (GC Clamp):",
        "primer_dimer": "Self-Dimer Max Duplex:",
        "primer_spec": "BLAST Specificity Check:",
        "primer_verdict": "Usability Verdict:",
        "primer_verdict_ok": "USABLE",
        "primer_verdict_warn": "WARNING / RISKY",
        "primer_verdict_fail": "UNUSABLE",
        "res_hl_label": "Highlight:",
        "res_hl_mismatch": "Mismatch/Gap",
        "res_hl_match": "Exact Match",
        "res_copy_sbjct": "📋 Copy Sbjct Sequence",
        "res_export_raw": "Export Raw (.txt)",
        "res_export_align": "Export Alignment (.txt)",
        "res_export_csv": "Export CSV (.csv)",
        "res_export_fasta": "Export Hits (FASTA)",
        "res_import_raw": "Load Raw BLAST (.txt)",
        "msg_import_success_res": "Raw BLAST output loaded successfully.",
        "msg_no_parsed_res": "No advanced view available. Check 'Raw Output' tab.",
        "msg_no_hit_selected": "Please select a valid Hit record first.",
        "msg_copy_success": "Target sequence copied to clipboard!",
        "msg_copy_warn": "Failed to parse sequence from alignment.",
        "msg_save_no_res": "No results to save.",
        "msg_load_success": "Project loaded successfully.",
        "msg_save_success": "Project saved successfully.",
        "msg_export_no_res": "No results to export.",
        "msg_export_success": "Exported successfully to:",
        "msg_copy_clip": "Copied to clipboard",
        "msg_env_check_title": "BLAST+ Environment Check",
        "msg_not_found": "Not Found",
        "install_help_title": "How to Install NCBI BLAST+",
        "trans_result_title": "6-Frame Translation Results",
        "trans_copy_btn": "Copy All to Clipboard",
        "param_help_title": "BLAST Parameter Help",
        "param_help_msg": "【Advanced Parameters Help】\n\nE-value Threshold:\n   Stricter if smaller (default 10). E.g. '1e-5'.\n\nMax Target Seqs:\n   Limit number of hits (default 20).\n\nScore Matrix:\n   For protein searches (blastp/blastx). BLOSUM62 is standard.\n\nExtra Args:\n   Native BLAST command line arguments.\n   E.g. -perc_identity 95 -word_size 11\n\nShort seq / Primer mode:\n   Optimized for 15-30bp queries.",
        "tip_revcomp": "✅ Sequence reverse complemented",
        "tip_clean": "✅ Sequence cleaned",
        "msg_save_project_title": "Save Project",
        "msg_load_project_title": "Load Project",
        "msg_export_raw_title": "Export Raw Report",
        "msg_export_align_title": "Export Alignment View",
        "msg_export_csv_title": "Export result summary table",
        "trans_seq_label": "Select Sequence:",
        "msg_short_seq_warn": "Short Sequence Detected",
        "msg_short_seq_confirm": "One or more sequences are very short (≤ 30bp), but 'Short seq / Primer mode' is not enabled.\n\nStandard BLAST may yield no results for very short sequences.\n\nDo you want to continue anyway?",
        "menu_set_logfile": "Set Log File Path",
        "confirm_logfile_msg": "Current log file path:\n{curr}\n\nDo you want to change it? (Click 'Yes' to change, 'No' to clear log file configuration, 'Cancel' to keep current)",
        "menu_undo": "Undo",
        "menu_redo": "Redo",
        "menu_cut": "Cut",
        "menu_copy": "Copy",
        "menu_paste": "Paste",
        "menu_delete": "Delete",
        "menu_selectall": "Select All",
        "del_db_title": "Delete Database",
        "del_db_msg": "Database \"{name}\" was built by this program.\nDo you want to delete all its index files and remove the record, or only delete the history record?",
        "del_db_yes": "Yes (Delete Files & Record)",
        "del_db_record": "Delete Record Only",
        "del_db_cancel": "Cancel",
        "msg_invalid_blast_fmt": "Invalid BLAST output format. Standard pairwise alignment output (-outfmt 0) is required.",
        "msg_load_raw_fail": "Failed to load raw BLAST output: {err}",
        "msg_save_project_fail": "Save project runtime failure: {err}",
        "msg_load_project_fail": "Load project framework anomaly: {err}",
        "msg_create_dir_fail": "Cannot create output directory: {err}",
        "msg_purge_hist_fail": "History registry purge failed: {err}",
        "msg_export_csv_fail": "CSV serialization engine failed: {err}",
        "ok": "OK",
        "genetic_code_table_label": "Genetic Code Table:",
        "primer_gc_pass": "Good (40%-60%)",
        "primer_gc_warn": "Acceptable (30%-40% / 60%-70%)",
        "primer_gc_fail": "Poor (<30% or >70%)",
        "primer_tm_pass": "Good (50-65°C)",
        "primer_tm_warn": "Acceptable (45-50°C / 65-70°C)",
        "primer_tm_fail": "Poor (<45°C or >70°C)",
        "primer_3gc_pass": "Good GC Clamp (1-3)",
        "primer_3gc_warn": "Acceptable GC Clamp (0 or 4)",
        "primer_3gc_fail": "Poor (5 G/C bases at 3' end)",
        "primer_dimer_pass": "Low risk (≤3 bp)",
        "primer_dimer_warn": "Moderate risk (4 bp)",
        "primer_dimer_fail": "High risk (≥5 bp)",
        "primer_spec_none": "No match found",
        "primer_spec_high_risk": "High off-target risk (3' end matched): {details}",
        "primer_spec_mod_risk": "Moderate off-target risk (3' end mismatched): {details}",
        "primer_spec_multi": "Target matches multiple regions (Multi-locus)",
        "primer_spec_single": "High Specificity (1 target)",
        "primer_spec_high_detail": "{subject_id} (Len:{align_len}bp, Id:{ident_pct:.1f}%, 3'end aligned)",
        "primer_spec_mod_detail": "{subject_id} (Len:{align_len}bp, Id:{ident_pct:.1f}%, 3'end mismatched)",
        "reason_gc_fail": "- GC content is out of standard range (too low/high).",
        "reason_tm_fail": "- Tm melting temperature is out of range.",
        "reason_3gc_fail": "- 3' end GC clamp is too strong, easily causing mispriming.",
        "reason_dimer_fail": "- High risk of primer dimer formation (duplex ≥ 5 bp).",
        "reason_spec_none": "- No target sequence matched in BLAST database.",
        "reason_spec_offtarget": "- Off-target risk: binds to unintended genomic loci / locations.",
        "reason_gc_warn": "- GC content is acceptable but not ideal.",
        "reason_tm_warn": "- Tm value is acceptable but not ideal.",
        "reason_3gc_warn": "- 3' end GC clamp is weak (0) or slightly strong (4).",
        "reason_dimer_warn": "- Moderate self-dimerization risk (4 bp duplex).",
        "reason_spec_multilocus": "- Multiple matches inside the same target gene (multi-locus bind).",
        "reason_excellent_metrics": "- Primer design metrics are excellent.",
        "reason_excellent_spec": "- BLAST database match is highly specific.",
        "run_primer_design_btn": "Primer Design",
        "primer_design_win_title": "Primer Design Tool",
        "primer_param_title": "Primer Design Parameters",
        "primer_spec_db_title": "Specificity Check DB:",
        "primer_enable_specificity": "Run specificity check",
        "primer_start_btn": "Start Primer Design",
        "primer_target_in_segment": "Design Primers in Current Segment:",
        "primer_loc_no": "No",
        "primer_loc_yes": "Yes",
        "primer_loc_must": "Must be in current segment",
        "primer_param_tm_range": "Tm Range",
        "primer_param_opt_tm": "Optimal Tm (°C):",
        "primer_param_gc_range": "GC Range (%)",
        "primer_param_len_range": "Primer Length Range",
        "primer_product_range": "Product Length Range:",
        "primer_product_seqlen": "SeqLen",
        "primer_param_up_down_len": "Flanking Length (bp):",
        "primer_param_max_dimer": "Max Dimer Match (bp):",
        "primer_param_max_tm_diff": "Max Tm Diff (°C):",
        "primer_param_high_risk_threshold": "High-risk 3' Threshold (bp):",
        "primer_param_max_3end_gc": "Max 3'-end 5bp GC count:",
        "primer_design_rust_done": "Primer design completed via Rust engine. Hits details visible in the tree.",
        "primer_browse_db": "Browse...",
        "primer_tab_hit_list": "Hit List",
        "primer_tab_graphic": "Graphical Summary",
        "primer_tab_align": "Alignment Detail",
        "primer_col_tree_query": "Query / Primer",
        "primer_col_tree_tm": "Tm (F/R)",
        "primer_col_tree_gc": "GC (F/R)",
        "primer_col_tree_dimer_off": "Dimer / Off-target",
        "primer_col_tree_product": "Product Size",
        "primer_tree_val_off": "Dimer: {consec} bp / Off: {off}",
        "primer_tree_pair_text": "Pair {idx}",
        "primer_tree_f_text": "Forward Primer",
        "primer_tree_r_text": "Reverse Primer",
        "primer_tree_dimer_loc": "Dimer: {dimer} bp (Loc: {start}-{end})",
        "primer_tab_details": "Primer Details",
        "primer_export_align_btn": "Save Primer Details",
        "primer_export_fasta_btn": "Batch Export Primer Sequences",
        "primer_export_csv_btn": "Export Primer CSV Stats Table",
        "primer_detail_dimer_info": "  Primer Secondary Structure: Cross Dimer: {consec} bp, Forward Self-Dimer: {f_dimer} bp (Hairpin: {f_hairpin} bp), Reverse Self-Dimer: {r_dimer} bp (Hairpin: {r_hairpin} bp)\n",
        "primer_btn_next_gene": "Next Gene",
        "primer_btn_set_target": "Set Target",
        "primer_btn_selected_target": "[Selected]",
        "primer_design_running": "Designing primers & checking specificity...",
        "primer_design_only_running": "Designing primers...",
        "msg_invalid_params": "Please enter valid numeric parameters.",
        "msg_no_primer_spec": "No primer specificity BLAST performed.",
        "msg_no_spec_results": "No specificity check BLAST results.",
        "primer_design_summary": "Primer Design Summary for {subject_id} (Range: {start}-{end})",
        "primer_query_seq_len": "Query Sequence (Length: {length})",
        "primer_gene_nav": "Gene {current}/{total}: {gene}",
        "primer_hsp_align_header": "=== HSP {idx} Alignment (Score: {score} bits, Ident: {ident}) ===   ",
        "primer_designed_pairs_title": "=== Designed Primer Pairs for {q_id} ===\n\n",
        "primer_detail_pair_num": "Pair {idx}:\n",
        "primer_detail_forward": "  Forward: {seq} ({len} bp) (Tm: {tm:.1f}°C, GC: {gc:.1f}%, Position: {start}-{end})\n",
        "primer_detail_reverse": "  Reverse: {seq} ({len} bp) (Tm: {tm:.1f}°C, GC: {gc:.1f}%, Position: {start}-{end})\n",
        "primer_detail_product": "  Product Length: {len} bp\n",
        "primer_detail_offtarget": "  Off-target PCR sites: {count}\n\n",
        "primer_pair_detail_title": "=== Primer Pair {idx} Details ===\n\n",
        "primer_detail_f_label": "Forward Primer: {seq}\n",
        "primer_detail_r_label": "Reverse Primer: {seq}\n",
        "primer_detail_f_len": "  Length: {len} bp\n",
        "primer_detail_r_len": "  Length: {len} bp\n",
        "primer_detail_f_tm": "  Tm: {tm:.1f}°C\n",
        "primer_detail_r_tm": "  Tm: {tm:.1f}°C\n",
        "primer_detail_f_gc": "  GC Content: {gc:.1f}%\n",
        "primer_detail_r_gc": "  GC Content: {gc:.1f}%\n",
        "primer_detail_f_loc": "  Location (subject): {start}-{end}\n\n",
        "primer_detail_r_loc": "  Location (subject): {start}-{end}\n\n",
        "primer_product_mode": "Product Length Mode:",
        "primer_product_mode_abs": "Absolute Value",
        "primer_product_mode_rel": "Relative to SeqLen",
        "msg_warn_db_prot": "Selected BLAST database is a protein database (nucleotide database is required).",
        "msg_warn_prog_not_blastn": "Selected BLAST program is '{prog}' (blastn or auto is recommended).",
        "msg_warn_short_mode_off": "Short seq / Primer mode is not checked (recommended for primer design).",
        "primer_warn_title": "Non-recommended Parameters Warning",
        "primer_warn_msg": "The following settings are not recommended for primer design:\n\n{issues}\n\nDo you want to apply recommended parameters and continue, continue as is, or cancel?",
        "primer_warn_apply_rec": "Apply Recommended & Continue",
        "primer_warn_continue": "Continue as is",
        "primer_warn_cancel": "Cancel",
        "primer_f_range_label": "Fwd Design Range",
        "primer_r_range_label": "Rev Design Range",
        "primer_mapping_title": "BLAST Mapping Parameters",
        "primer_mapping_program": "BLAST Program:",
        "primer_mapping_db": "BLAST Database:",
        "primer_mapping_evalue": "E-value Threshold:",
        "primer_mapping_max_seqs": "Max Target Seqs:",
        "primer_btn_start_blast": "Start BLAST to Find Locus",
        "primer_btn_rerun_blast": "Re-run BLAST",
        "msg_select_nucl_db": "Please select a nucleotide database first.",
    },
    "zh": {
        "title": "本地 BLAST 图形界面工具",
        "menu_file": "文件",
        "menu_design": "设计",
        "menu_set_rust_path": "设置 primer-designer 路径",
        "rust_bin_not_found_title": "未找到 primer-designer 程序",
        "rust_bin_not_found_msg": "警告：在当前运行目录、脚本所在目录或 target/release/ 下均未检测到引物设计核心组件 ('primer-designer')。\n\n请编译/下载该程序并将其放置到脚本所在目录。\n\n您也可以在菜单栏中点击“设计”菜单手动指定 rust 程序路径。",
        "menu_save_project": "保存当前项目",
        "menu_load_project": "加载项目",
        "menu_import_raw": "载入原始比对结果...",
        "menu_exit": "退出",
        "menu_help": "帮助",
        "menu_install_help": "BLAST+ 安装说明",
        "menu_check_env": "检查 BLAST+ 环境",
        "menu_lang": "语言(Language)",
        "menu_loglevel": "日志等级(LogLevel)",
        "lang_name": "简体中文",
        "tab_db": "① 建立数据库",
        "tab_run": "② 运行 BLAST",
        "tab_result": "③ 查看结果",
        "status_ready": "准备就绪",
        "status_working": "正在处理中...",
        "db_frm_title": "选择 FASTA 文件并建立 BLAST 数据库",
        "db_fasta_label": "FASTA 文件：",
        "db_browse": "浏览...",
        "db_type_label": "序列类型：",
        "db_auto": "自动检测",
        "db_nucl": "核酸 (nucl)",
        "db_prot": "蛋白质 (prot)",
        "db_name_label": "数据库名称：",
        "db_out_dir_label": "输出目录（可选）：",
        "db_browse_dir_title": "选择数据库输出目录",
        "db_build_btn": "构建数据库",
        "db_log_label": "实时日志流 (Log Logger):",
        "db_current_label": "当前数据库：",
        "db_info_btn": "查看库详情",
        "db_info_title": "数据库详情",
        "msg_select_db": "请先构建或选择一个数据库",
        "msg_db_info_err": "无法获取数据库信息:",
        "msg_select_fasta": "请先选择 FASTA 文件",
        "msg_file_not_exist": "文件不存在:",
        "msg_blast_not_found": "未在系统 PATH 中找到 NCBI BLAST+ 工具。",
        "msg_view_install_guide": "是否现在查看安装说明？",
        "log_auto_type": "序列类型自动化判定为: {type}",
        "log_build_start": "开始构建数据库 ({type})...",
        "log_merging": "正在合并 {count} 个文件...",
        "log_merge_err": "文件合并失败: {err}",
        "log_build_done": "✅ 数据库构建完成，可切换到“② 运行 BLAST”标签开始比对",
        "log_build_fail": "❌ 构建失败",
        "db_history_prompt": "请选择历史数据库...",
        "db_history_none": "暂无历史记录",
        "db_created_tag": "[由本程序创建]",
        "confirm_delete_hist": "是否将数据库 \"{name}\" 从历史记录中移除？",
        "confirm_physical_delete": "\n\n⚠️ 注意：此数据库是由本程序创建的，点击“是”将【物理删除】其在磁盘上的所有索引文件！",
        "confirm_no_delete": "\n(这不会删除实际的数据库文件)",
        "msg_del_hist_prompt": "请先在下拉菜单中选择一个要删除的历史记录",
        "msg_del_success": "已成功移除",
        "run_db_frm": "数据库",
        "run_db_none": "(尚未构建/选择数据库)",
        "run_hist_label": "快速选择历史:",
        "run_del_btn": "删除该记录",
        "run_browse_btn": "浏览已有...",
        "run_query_frm": "查询序列 (Query)",
        "run_paste_mode": "直接粘贴序列",
        "run_file_mode": "从 FASTA 文件导入",
        "run_query_prompt": "输入序列（可直接在下方文本框中粘贴 FASTA 序列，也可选择文件导入）：",
        "run_import_btn": "导入序列",
        "run_param_frm": "比对参数",
        "run_qtype_label": "查询序列类型：",
        "run_prog_label": "BLAST 程序：",
        "run_evalue_label": "E-value 阈值：",
        "run_max_targets": "最大显示比对数：",
        "run_matrix_label": "得分矩阵 (Matrix):",
        "run_extra_label": "其他参数:",
        "run_short_mode": "短序列 / 引物模式（适用于 ~15-30bp）",
        "run_remote_chk": "使用 NCBI 远程比对",
        "run_remote_db": "远程库名:",
        "run_revcomp_btn": "反向互补",
        "run_clean_btn": "序列清洗",
        "run_trans_btn": "6-框翻译 (DNA->Prot)",
        "run_clear_btn": "清除全部",
        "btn_search_more_primers": "检索更多引物",
        "run_start_btn": "开始比对 (BLAST)",
        "run_stop_btn": "停止比对",
        "run_log_label": "运行日志：",
        "run_status_ready": "就绪",
        "run_status_running": "正在运行 {prog}...",
        "run_status_cancel": "比对已手动取消",
        "run_status_fail": "比对失败",
        "run_status_done": "完成，结果已加载至“查看结果”标签",
        "primer_design_failed_msg": "未能成功设计出引物。当前参数设置下无法设计出符合要求的引物，请调整参数（例如Tm范围、GC范围、产物长度范围或延伸长度）后重试。",
        "primer_design_failed_title": "设计引物失败",
        "primer_design_timeout_msg": "引物候选搜索达到时间限制，尚未找到足够的有效引物对。请缩小设计范围或产物长度范围，或适当放宽引物筛选条件后重试。",
        "primer_design_timeout_title": "引物设计超时",
        "primer_status_parsing_spec": "正在解析特异性比对结果文本...",
        "primer_status_calculating_offtarget": "正在计算引物对的非特异性扩增位点...",
        "primer_design_mode_label": "设计模式：",
        "primer_design_mode_standard": "标准引物",
        "primer_design_mode_sgrna": "sgRNA 设计",
        "primer_product_mode_unlimited": "不限制",
        "remote_warn_title": "远程比对警告",
        "remote_warn_msg": "您勾选了【使用 NCBI 远程比对】。\n\n注意：这可能需要花费【数十分钟甚至数小时】，是否确定继续？",
        "msg_remote_db_err": "使用远程比对时必须填写远程库名（如 nr, nt）",
        "msg_enter_query": "请输入查询序列",
        "msg_db_not_found": "未找到数据库 '{db}'。",
        "msg_no_db_selected": "未选择数据库。",
        "msg_gene_not_found": "未在数据库 '{db}' 中找到基因/序列 '{gene}'。",
        "query_placeholder": ">my_query\nATCGATCGATCGATCGATCG\n\n# 或直接输入数据库基因名以整个基因作为索引：\n# >基因名\n# 或指定区间范围与查询数据库：\n# >基因名,range=100-200,database=basename\n# >基因名,range=100-*,database=basename\n# >基因名,range=*-200,database=basename",
        "msg_invalid_seq": "检测到序列行中包含非法字符。\n请先点击【序列清洗】按钮清理。",
        "msg_select_query_file": "请选择有效的查询文件",
        "msg_read_query_err": "无法读取或验证查询文件:",
        "msg_auto_prog_err": "无法自动匹配比对程序，请手动选择",
        "res_hit_list": "命中列表（点击树状节点展开）：",
        "res_col_query": "Query / Subject",
        "res_col_identity": "Identity",
        "res_col_evalue": "E-value",
        "res_col_score": "Score",
        "res_col_length": "Length",
        "res_filter_label": "搜索过滤:",
        "res_tab_graph": "图形分布",
        "res_tab_align": "对齐详情",
        "res_tab_raw": "完整原始输出",
        "res_tab_primer": "引物分析",
        "primer_not_nucl": "引物分析仅适用于核苷酸（碱基）序列。",
        "primer_not_short_mode": "引物分析仅在勾选“短序列 / 引物模式”时启用。",
        "primer_no_seq": "未获取到原始查询序列信息。",
        "primer_seq": "引物序列 (5'-3'):",
        "primer_len": "长度:",
        "primer_gc": "GC 含量:",
        "primer_tm": "Tm 值 (熔解温度):",
        "primer_3gc": "3' 端 G/C 数 (GC 夹子):",
        "primer_dimer": "自互补最大二聚体:",
        "primer_spec": "特异性检查 (BLAST):",
        "primer_verdict": "可用性判定结论:",
        "primer_verdict_ok": "可用",
        "primer_verdict_warn": "风险 / 待定",
        "primer_verdict_fail": "不可用",
        "res_hl_label": "高亮底色：",
        "res_hl_mismatch": "错配/缺失不一致处",
        "res_hl_match": "完全一致处",
        "res_copy_sbjct": "📋 复制目标比对序列 (Sbjct)",
        "res_export_raw": "导出完整原始输出 (.txt)",
        "res_export_align": "导出当前对齐文本 (.txt)",
        "res_export_csv": "导出结果统计表 (.csv)",
        "res_export_fasta": "批量导出命中序列 (FASTA)",
        "res_import_raw": "载入原始比对输出 (.txt)",
        "msg_import_success_res": "成功载入原始比对输出。",
        "msg_no_parsed_res": "未找到可解析的高级结果视图。请查看完整原始输出。",
        "msg_no_hit_selected": "请先在左侧选择一个有效的命中(Hit)记录",
        "msg_copy_success": "目标比对纯净序列已成功复制到剪贴板！",
        "msg_copy_warn": "未能从比对文本中解析出有效的目标序列片段",
        "msg_save_no_res": "当前没有比对结果可保存",
        "msg_load_success": "项目已成功加载",
        "msg_save_success": "项目已成功保存",
        "msg_export_no_res": "暂无数据可导出",
        "msg_export_success": "已成功导出至：",
        "msg_copy_clip": "已复制到剪贴板",
        "msg_env_check_title": "BLAST+ 环境检测结果",
        "msg_not_found": "未找到",
        "install_help_title": "BLAST+ 安装说明",
        "trans_result_title": "6-框翻译结果",
        "trans_copy_btn": "复制全部到剪贴板",
        "param_help_title": "参数设置说明",
        "param_help_msg": "【高级比对参数说明】\n\nE-value 阈值:\n   越小越严格（默认10）。比如填写 '1e-5'。\n\n最大显示比对数:\n   限制返回的 Hit 数量（默认20）。\n\n得分矩阵 (Matrix):\n   用于蛋白比对（blastp/blastx）。BLOSUM62适合大多数情况。\n\n其他参数:\n   可以直接填入 BLAST 命令行原生参数。\n   例如：-perc_identity 95 -word_size 11\n\n短序列 / 引物模式:\n   如果查询序列很短（15~30bp），请勾选此项。",
        "tip_revcomp": "✅ 序列已反向互补",
        "tip_clean": "✅ 序列已清洗",
        "msg_save_project_title": "保存当前项目",
        "msg_load_project_title": "加载项目",
        "msg_export_raw_title": "保存完整原始报告",
        "msg_export_align_title": "保存单条对齐视图",
        "msg_export_csv_title": "保存结果统计表",
        "trans_seq_label": "选择序列：",
        "msg_short_seq_warn": "检测到短序列",
        "msg_short_seq_confirm": "检测到一条或多条序列长度较短（≤ 30bp），但您尚未勾选“短序列模式”。\n\n对短序列使用普通比对模式可能导致搜不到结果。\n\n是否仍要继续？",
        "menu_set_logfile": "配置日志文件路径",
        "confirm_logfile_msg": "当前日志文件路径：\n{curr}\n\n是否需要修改？（点击'是'选择新路径，'否'清除配置以停用日志文件，'取消'保持当前状态）",
        "menu_undo": "撤销",
        "menu_redo": "重做",
        "menu_cut": "剪切",
        "menu_copy": "复制",
        "menu_paste": "粘贴",
        "menu_delete": "删除",
        "menu_selectall": "全选",
        "del_db_title": "删除数据库",
        "del_db_msg": "数据库 \"{name}\" 是由本程序构建的。\n您是要【删除全部物理索引文件】并移除记录，还是【仅从历史中删除记录】（保留物理文件）？",
        "del_db_yes": "是 (连同物理文件一起删除)",
        "del_db_record": "仅删除记录",
        "del_db_cancel": "取消",
        "msg_invalid_blast_fmt": "无效的 BLAST 输出格式。需要标准的成对比对文本输出格式 (-outfmt 0)。",
        "msg_load_raw_fail": "载入原始比对输出失败: {err}",
        "msg_save_project_fail": "保存项目失败: {err}",
        "msg_load_project_fail": "加载项目失败: {err}",
        "msg_create_dir_fail": "无法创建输出目录: {err}",
        "msg_purge_hist_fail": "清除历史记录失败: {err}",
        "msg_export_csv_fail": "导出 CSV 统计表失败: {err}",
        "ok": "确定",
        "genetic_code_table_label": "遗传密码子表:",
        "primer_gc_pass": "理想 (40%-60%)",
        "primer_gc_warn": "可接受 (30%-40% 或 60%-70%)",
        "primer_gc_fail": "偏离理想范围 (<30% 或 >70%)",
        "primer_tm_pass": "理想 (50-65°C)",
        "primer_tm_warn": "可接受 (45-50°C 或 65-70°C)",
        "primer_tm_fail": "偏低或偏高 (<45°C 或 >70°C)",
        "primer_3gc_pass": "理想 GC 夹子 (1-3 个)",
        "primer_3gc_warn": "勉强接受 (0 或 4 个)",
        "primer_3gc_fail": "极易非特异性结合 (5 个)",
        "primer_dimer_pass": "极低风险 (≤3 bp)",
        "primer_dimer_warn": "中度风险 (4 bp)",
        "primer_dimer_fail": "高风险 (≥5 bp)",
        "primer_spec_none": "在数据库中未找到任何匹配靶标",
        "primer_spec_high_risk": "高非特异性扩增风险 (3' 端特异结合): {details}",
        "primer_spec_mod_risk": "潜在非特异扩增风险 (3' 端未结合或错配): {details}",
        "primer_spec_multi": "匹配单个基因但存在多处结合区",
        "primer_spec_single": "特异性高 (仅匹配 1 个目的基因)",
        "primer_spec_high_detail": "{subject_id} (长度:{align_len}bp, 一致性:{ident_pct:.1f}%, 3'端结合)",
        "primer_spec_mod_detail": "{subject_id} (长度:{align_len}bp, 一致性:{ident_pct:.1f}%, 3'端未结合/错配)",
        "reason_gc_fail": "- GC 含量严重偏离 30%-70% 的合理范围。",
        "reason_tm_fail": "- 退火熔解温度 (Tm) 过高或过低，可能导致扩增失败。",
        "reason_3gc_fail": "- 3' 端 G/C 碱基过多，极易造成非特异性结合。",
        "reason_dimer_fail": "- 存在高度的引物自互补二聚体形成风险 (最大匹配达 5 bp 及以上)。",
        "reason_spec_none": "- 在数据库中未检索到匹配的特异性靶标片段。",
        "reason_spec_offtarget": "- 特异性差：结合了非预期的基因或基因组位置。",
        "reason_gc_warn": "- GC 含量处于边缘范围，不够理想。",
        "reason_tm_warn": "- 熔解温度 (Tm) 处于边缘范围，不够理想。",
        "reason_3gc_warn": "- 3' 端 GC 夹子过弱 (0) 或偏强 (4)，可能影响扩增效率。",
        "reason_dimer_warn": "- 存在中等程度的自互补二聚体风险 (最大匹配为 4 bp)。",
        "reason_spec_multilocus": "- 在同一靶标基因内匹配到多个位置，可能有非特异性扩增。",
        "reason_excellent_metrics": "- 各项物理指标优秀，无二聚体风险。",
        "reason_excellent_spec": "- BLAST 检索显示特异性良好，仅存在唯一匹配的目的靶标。",
        "run_primer_design_btn": "引物设计",
        "primer_design_win_title": "引物设计工具",
        "primer_param_title": "引物设计参数",
        "primer_spec_db_title": "特异性匹配数据库:",
        "primer_enable_specificity": "进行特异性匹配",
        "primer_start_btn": "开始引物设计",
        "primer_target_in_segment": "是否可在当前序列片段中进行引物设计:",
        "primer_loc_no": "否",
        "primer_loc_yes": "是",
        "primer_loc_must": "必须在当前序列片段",
        "primer_param_tm_range": "Tm值范围",
        "primer_param_opt_tm": "最佳 Tm (°C):",
        "primer_param_gc_range": "GC值范围",
        "primer_param_len_range": "引物长度范围",
        "primer_product_range": "产物长度范围:",
        "primer_product_seqlen": "序列长度",
        "primer_param_up_down_len": "上下游延伸长度 (bp):",
        "primer_param_max_dimer": "最大引物二聚体匹配 (bp):",
        "primer_param_max_tm_diff": "最大退火温度差 (°C):",
        "primer_param_high_risk_threshold": "高危 3' 端匹配阈值 (bp):",
        "primer_param_max_3end_gc": "3'端 5碱基最大GC数:",
        "primer_design_rust_done": "引物设计已通过 Rust 引擎完成。命中详情可在左侧结果树中查看。",
        "primer_browse_db": "浏览...",
        "primer_tab_hit_list": "命中列表",
        "primer_tab_graphic": "图形分布",
        "primer_tab_align": "对齐详情",
        "primer_col_tree_query": "查询序列 / 引物",
        "primer_col_tree_tm": "Tm (上游/下游)",
        "primer_col_tree_gc": "GC含量 (上游/下游)",
        "primer_col_tree_dimer_off": "二聚体 / 脱靶数",
        "primer_col_tree_product": "产物长度",
        "primer_tree_val_off": "二聚体: {consec} bp / 脱靶: {off}",
        "primer_tree_pair_text": "引物对 {idx}",
        "primer_tree_f_text": "正向引物",
        "primer_tree_r_text": "反向引物",
        "primer_tree_dimer_loc": "二聚体: {dimer} bp (位置: {start}-{end})",
        "primer_tab_details": "引物详情",
        "primer_export_align_btn": "保存引物详情",
        "primer_export_fasta_btn": "批量导出引物序列",
        "primer_export_csv_btn": "导出引物结果统计表",
        "primer_detail_dimer_info": "  引物次级结构: 相互二聚体: {consec} bp, 正向自二聚: {f_dimer} bp (发夹: {f_hairpin} bp), 反向自二聚: {r_dimer} bp (发夹: {r_hairpin} bp)\n",
        "primer_btn_next_gene": "下一个基因",
        "primer_btn_set_target": "设为靶位点",
        "primer_btn_selected_target": "[已选择]",
        "primer_design_running": "正在设计引物并检查特异性...",
        "primer_design_only_running": "正在设计引物...",
        "msg_invalid_params": "请输入有效的数值参数。",
        "msg_no_primer_spec": "未进行引物特异性 BLAST 检索。",
        "msg_no_spec_results": "无特异性检查 BLAST 结果。",
        "primer_design_summary": "{subject_id}的引物设计摘要（序列对应范围：{start}-{end}）",
        "primer_query_seq_len": "查询序列 (长度: {length})",
        "primer_gene_nav": "基因 {current}/{total}: {gene}",
        "primer_hsp_align_header": "=== HSP {idx} 对齐详情 (得分: {score} bits, 一致性: {ident}) ===   ",
        "primer_designed_pairs_title": "=== 针对 {q_id} 设计 of 引物对 ===\n\n",
        "primer_detail_pair_num": "引物对 {idx}:\n",
        "primer_detail_forward": "  正向引物: {seq} ({len} bp) (Tm: {tm:.1f}°C, GC: {gc:.1f}%, 位置: {start}-{end})\n",
        "primer_detail_reverse": "  反向引物: {seq} ({len} bp) (Tm: {tm:.1f}°C, GC: {gc:.1f}%, 位置: {start}-{end})\n",
        "primer_detail_product": "  产物长度: {len} bp\n",
        "primer_detail_offtarget": "  非特异性扩增位点数: {count}\n\n",
        "primer_pair_detail_title": "=== 引物对 {idx} 详细信息 ===\n\n",
        "primer_detail_f_label": "正向引物: {seq}\n",
        "primer_detail_r_label": "反向引物: {seq}\n",
        "primer_detail_f_len": "  长度: {len} bp\n",
        "primer_detail_r_len": "  长度: {len} bp\n",
        "primer_detail_f_tm": "  Tm: {tm:.1f}°C\n",
        "primer_detail_r_tm": "  Tm: {tm:.1f}°C\n",
        "primer_detail_f_gc": "  GC 含量: {gc:.1f}%\n",
        "primer_detail_r_gc": "  GC 含量: {gc:.1f}%\n",
        "primer_detail_f_loc": "  基因组位置 (靶序列): {start}-{end}\n\n",
        "primer_detail_r_loc": "  基因组位置 (靶序列): {start}-{end}\n\n",
        "primer_product_mode": "产物长度模式:",
        "primer_product_mode_abs": "绝对值",
        "primer_product_mode_rel": "相对值 (SeqLen+)",
        "msg_warn_db_prot": "当前选择的数据库为蛋白质数据库（必须使用核酸数据库进行引物设计）。",
        "msg_warn_prog_not_blastn": "当前选择的比对程序为 '{prog}'（推荐使用 blastn 或 自动选择）。",
        "msg_warn_short_mode_off": "未勾选 “短序列 / 引物模式”（引物设计强烈推荐开启该模式）。",
        "primer_warn_title": "使用不推荐参数提示",
        "primer_warn_msg": "检测到以下参数设置可能不适合引物设计：\n\n{issues}\n\n您是否要一键应用推荐参数并继续，还是使用当前参数继续，或者取消？",
        "primer_warn_apply_rec": "一键应用推荐参数并继续",
        "primer_warn_continue": "继续使用当前参数",
        "primer_warn_cancel": "取消",
        "primer_f_range_label": "正向序列设计范围",
        "primer_r_range_label": "反向序列设计范围",
        "primer_mapping_title": "BLAST 定位参数",
        "primer_mapping_program": "BLAST 程序:",
        "primer_mapping_db": "BLAST 数据库:",
        "primer_mapping_evalue": "期望值阈值 (E-value):",
        "primer_mapping_max_seqs": "最大比对目标序列数:",
        "primer_btn_start_blast": "开始blast寻找位点",
        "primer_btn_rerun_blast": "重新blast",
        "msg_select_nucl_db": "请选择核酸数据库。",
    }
}

# =========================================================
# Utility Functions and Basic Config (extracted early for logging setup) / 工具函数与基础配置（部分提取以便在日志系统前使用）
# =========================================================

def format_path(path):
    if not path: return ""
    if os.name == 'nt':
        return path.replace('/', '\\')
    else:
        return path.replace('\\', '/')

# =========================================================
# Global Logger Configuration & Custom Handler / 日志系统全局配置与自定义 Handler
# =========================================================

class ConsoleEnglishFormatter(logging.Formatter):
    """
    Formatter to force console logging in English / 强制控制台输出为英文的 Formatter
    Also normalizes log levels (INFO, ERROR, etc.) into English format / 同时负责将日志标记（INFO, ERROR等）统一为英文格式
    """
    def format(self, record):
        # Reserved hook for future log normalization. / 预留给后续日志规范化处理。
        return super().format(record)

class TkinterLogHandler(logging.Handler):
    """Custom Handler: Safely dispatch logs to Tkinter Text widget in real-time / 自定义 Handler：安全地将日志实时推送到 Tkinter Text 组件"""
    def __init__(self, app):
        super().__init__()
        self.app = app
        self.log_queue = []
        self.queue_lock = threading.Lock()
        self.timer_scheduled = False

    def emit(self, record):
        try:
            msg = self.format(record)
            if hasattr(self.app, "db_log_history"):
                self.app.db_log_history.append(msg + "\n")
            with self.queue_lock:
                self.log_queue.append(msg + "\n")
                if not self.timer_scheduled:
                    self.timer_scheduled = True
                    self.app.after(50, self._flush_logs)
        except Exception:
            self.handleError(record)

    def _flush_logs(self):
        with self.queue_lock:
            messages = "".join(self.log_queue)
            self.log_queue.clear()
            self.timer_scheduled = False
        
        widget = getattr(self.app, "db_log", None)
        if widget and widget.winfo_exists() and messages:
            widget.config(state="normal")
            widget.insert("end", messages)
            widget.see("end")
            widget.config(state="disabled")

# Initialize the root logger. / 初始化根日志对象。
logger = logging.getLogger("BlastGUI")
logger.setLevel(logging.INFO)

# Keep console log metadata in English for easier external debugging. / 控制台日志元信息保持英文，便于外部排查。
console_handler = logging.StreamHandler(sys.stdout)
console_formatter = ConsoleEnglishFormatter('%(asctime)s [%(levelname)s] (%(filename)s:%(lineno)d) %(message)s', datefmt='%Y-%m-%d %H:%M:%S')
console_handler.setFormatter(console_formatter)
logger.addHandler(console_handler)

file_handler = None

def setup_file_logger(logfile_path):
    global file_handler
    if file_handler:
        logger.removeHandler(file_handler)
        file_handler.close()
        file_handler = None
    
    if logfile_path:
        try:
            logfile_path = format_path(logfile_path)
            parent_dir = os.path.dirname(logfile_path)
            if parent_dir and not os.path.exists(parent_dir):
                os.makedirs(parent_dir, exist_ok=True)
                
            file_handler = logging.FileHandler(logfile_path, encoding="utf-8")
            file_handler.setFormatter(logging.Formatter('%(asctime)s [%(levelname)s] %(message)s'))
            file_handler.setLevel(logger.getEffectiveLevel())
            logger.addHandler(file_handler)
            logger.info(f"File logger successfully initialized: {logfile_path}")
        except Exception as e:
            print(f"Failed to initialize file log: {e}", file=sys.stderr)


# =========================================================
# Utility Functions and Basic Configurations / 工具函数与基础配置
# =========================================================

BLAST_PROGRAMS = ["blastn", "blastp", "blastx", "tblastn", "tblastx"]
BLAST_BUILD_TOOL = "makeblastdb"
CONFIG_FILE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "local_blast_dbs", "config.json")
DNA_COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")
# Limit the maximum number of candidate primer pairs for specificity check to 50 to prevent BLAST timeouts on large databases (e.g. timeout after 600 seconds with code -1).
# 将特异性检查的候选引物对上限限制为 50 对，以防止在大型数据库上发生 BLAST 超时（例如 600 秒超时导致 code -1）。
PRIMER_SPECIFICITY_PAIR_LIMIT = 50
PRIMER_DESIGN_QUERY_TIME_LIMIT_SEC = 45.0
PRIMER_FORWARD_CANDIDATE_LIMIT = 720
PRIMER_REVERSE_CANDIDATE_LIMIT = 1200
PRIMER_PAIR_WINDOW_LIMIT = 90
PRIMER_PAIR_POOL_MULTIPLIER = 4


def format_alignment_hit(h, query_name, qlen):
    qseq = h.get("qseq")
    sseq = h.get("sseq")
    if not qseq or not sseq:
        sbjct = h.get("subject_id", "?")
        hs = h.get("sstart", "?")
        he = h.get("send", "?")
        strand = h.get("sstrand", h.get("strand", "?"))
        bitscore = h.get("bitscore", h.get("score_bits", "-"))
        pident = h.get("pident", h.get("identity", "-"))
        return f"> {sbjct}\n Score = {bitscore} bits, Identity = {pident}%, Location = {hs}-{he} ({strand})\n"
        
    qstart = h.get("q_start", 1)
    qend = h.get("q_end", 1)
    sstart = h.get("sstart", 1)
    send = h.get("send", 1)
    
    midline = []
    for q_char, s_char in zip(qseq, sseq):
        if q_char.upper() == s_char.upper() and q_char != "-":
            midline.append("|")
        else:
            midline.append(" ")
    midline_str = "".join(midline)
    
    out = []
    sbjct = h.get("subject_id", "?")
    bitscore = h.get("bitscore", h.get("score_bits", "-"))
    pident = h.get("pident", h.get("identity", "-"))
    evalue = h.get("evalue", "-")
    length = h.get("length", 0)
    
    out.append(f"> {sbjct}\n")
    out.append(f" Score = {bitscore} bits, Expect = {evalue}, Identity = {pident}%, Length = {length}\n\n")
    
    chunk_size = 60
    for i in range(0, len(qseq), chunk_size):
        q_chunk = qseq[i:i+chunk_size]
        s_chunk = sseq[i:i+chunk_size]
        m_chunk = midline_str[i:i+chunk_size]
        
        q_chars_count = len([c for c in q_chunk if c != "-"])
        s_chars_count = len([c for c in s_chunk if c != "-"])
        
        curr_qstart = qstart + len([c for c in qseq[:i] if c != "-"])
        curr_qend = curr_qstart + q_chars_count - 1 if q_chars_count > 0 else curr_qstart
        
        is_reverse = sstart > send
        if not is_reverse:
            curr_sstart = sstart + len([c for c in sseq[:i] if c != "-"])
            curr_send = curr_sstart + s_chars_count - 1 if s_chars_count > 0 else curr_sstart
        else:
            curr_sstart = sstart - len([c for c in sseq[:i] if c != "-"])
            curr_send = curr_sstart - s_chars_count + 1 if s_chars_count > 0 else curr_sstart
            
        out.append(f"Query  {curr_qstart:<6} {q_chunk} {curr_qend}\n")
        out.append(f"              {m_chunk}\n")
        out.append(f"Sbjct  {curr_sstart:<6} {s_chunk} {curr_send}\n\n")
        
    return "".join(out)


def reverse_complement(seq):
    return seq.translate(DNA_COMPLEMENT)[::-1]


def clean_dna_seq(seq):
    return re.sub(r"[^ACGTUN]", "", seq.upper().strip())


def detect_rust_binary():
    import sys
    # 1. Check manually configured path
    config_data = load_all_config_data()
    manual_path = config_data.get("rust_bin_path", "")
    if manual_path and os.path.exists(manual_path) and os.path.isfile(manual_path):
        return manual_path

    # 2. Determine binary name by platform
    bin_name = "primer-designer.exe" if sys.platform.startswith("win") else "primer-designer"

    # 3. Check current working directory
    cwd_path = os.path.join(os.getcwd(), bin_name)
    if os.path.exists(cwd_path) and os.path.isfile(cwd_path):
        return cwd_path

    # 4. Check script directory
    script_dir = os.path.dirname(os.path.abspath(__file__))
    script_path = os.path.join(script_dir, bin_name)
    if os.path.exists(script_path) and os.path.isfile(script_path):
        return script_path

    # 5. Check target/release folder as fallback
    target_bin = "primer_designer.exe" if sys.platform.startswith("win") else "primer_designer"
    fallback_path = os.path.join(script_dir, "primer_designer", "target", "release", target_bin)
    if os.path.exists(fallback_path) and os.path.isfile(fallback_path):
        return fallback_path
    
    fallback_path_win = os.path.join(script_dir, "primer_designer", "target", "x86_64-pc-windows-gnu", "release", "primer_designer.exe")
    if os.path.exists(fallback_path_win) and os.path.isfile(fallback_path_win):
        return fallback_path_win

    return None


def center_window_on_parent(window, parent):
    window.update_idletasks()
    width = window.winfo_width()
    height = window.winfo_height()
    parent_width = max(parent.winfo_width(), 1)
    parent_height = max(parent.winfo_height(), 1)
    x = parent.winfo_rootx() + (parent_width - width) // 2
    y = parent.winfo_rooty() + (parent_height - height) // 2
    window.geometry(f"+{x}+{y}")


def pack_dialog_icon(parent, kind="info"):
    palette = {
        "info": ("i", "#2f6f9f"),
        "warning": ("!", "#b7791f"),
        "error": ("x", "#b83232"),
        "question": ("?", "#2f6f9f"),
    }
    text, color = palette.get(kind, palette["info"])
    icon = ttk.Label(parent, text=text, font=("TkDefaultFont", 26, "bold"), foreground=color, width=2, anchor="center")
    icon.pack(side="left", anchor="n", padx=(0, 14), pady=(2, 0))
    return icon

# =========================================================
# Selectable UI Components / 可选择的界面组件
# =========================================================

class SelectableMessageDialog(tk.Toplevel):
    def __init__(self, parent, title, message, is_error=False, kind=None):
        super().__init__(parent)
        self.title(title)
        self.geometry("500x250")
        self.minsize(380, 160)
        self.transient(parent)
        self.grab_set()
        
        content_frm = ttk.Frame(self, padding=15)
        content_frm.pack(fill="both", expand=True)
        
        pack_dialog_icon(content_frm, kind or ("error" if is_error else "info"))
        
        text_frm = ttk.Frame(content_frm)
        text_frm.pack(side="left", fill="both", expand=True)
        
        bg = ttk.Style().lookup("TFrame", "background")
        msg_text = scrolledtext.ScrolledText(
            text_frm, wrap="word", borderwidth=0, relief="flat", 
            highlightthickness=0, background=bg, font=("Helvetica", 10)
        )
        msg_text.pack(fill="both", expand=True)
        msg_text.insert("1.0", message)
        msg_text.config(state="disabled")
        
        if hasattr(parent, "_show_context_menu"):
            msg_text.bind("<Button-3>", parent._show_context_menu)
            msg_text.bind("<Button-2>", parent._show_context_menu)
            
        btn_frm = ttk.Frame(self, padding=(0, 0, 0, 10))
        btn_frm.pack(side="bottom", fill="x")
        
        lang = getattr(parent, "lang", "en")
        ok_label = I18N.get(lang, I18N["en"]).get("ok", "OK")
        ok_btn = ttk.Button(btn_frm, text=ok_label, command=self.destroy)
        ok_btn.pack(anchor="center")
        ok_btn.focus_set()
        
        self.bind("<Return>", lambda e: self.destroy())
        self.bind("<Escape>", lambda e: self.destroy())
        center_window_on_parent(self, parent)
        
        self.wait_window(self)

class SelectableLabel(tk.Entry):
    def __init__(self, parent, text="", textvariable=None, font=None, foreground=None, anchor=None, relief=None, **kwargs):
        if textvariable is None:
            self.var = tk.StringVar(value=text)
        else:
            self.var = textvariable
            
        bg = None
        try: bg = parent.cget("background")
        except Exception: pass
        if not bg:
            try: bg = ttk.Style().lookup("TFrame", "background")
            except Exception: bg = "#f0f0f0"
            
        fg = foreground if foreground else "black"
        bd = 1 if relief else 0
        r_val = relief if relief else "flat"
        
        super().__init__(
            parent, textvariable=self.var, font=font, 
            readonlybackground=bg, foreground=fg, 
            borderwidth=bd, relief=r_val, highlightthickness=0,
            state="readonly", takefocus=False, **kwargs
        )
        
        # Keep readonly labels compact as translated text changes. / 翻译文本变化时保持只读标签宽度紧凑。
        self._trace_id = self.var.trace_add("write", lambda *args: self._adjust_width())
        self._adjust_width()
        
        self.bind("<Button-3>", lambda e: self.winfo_toplevel()._show_context_menu(e) if hasattr(self.winfo_toplevel(), "_show_context_menu") else None)
        self.bind("<Button-2>", lambda e: self.winfo_toplevel()._show_context_menu(e) if hasattr(self.winfo_toplevel(), "_show_context_menu") else None)
        self.bind("<Destroy>", lambda e: self._cleanup_trace())

    def _cleanup_trace(self):
        try:
            if hasattr(self, "_trace_id") and self.var:
                self.var.trace_remove("write", self._trace_id)
        except Exception:
            pass

    def _adjust_width(self):
        try:
            if not self.winfo_exists():
                return
            val = str(self.var.get())
            w_len = 0
            for char in val:
                if ord(char) > 127:
                    w_len += 2
                else:
                    w_len += 1
            self.config(width=max(1, w_len))
        except Exception:
            pass

    def config(self, **kwargs):
        if "text" in kwargs:
            self.var.set(kwargs["text"])
            del kwargs["text"]
        try:
            if self.winfo_exists():
                super().config(**kwargs)
        except Exception:
            pass
        
    def configure(self, **kwargs):
        self.config(**kwargs)

STANDARD_GENETIC_CODE = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K', 'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTT':'L', 'CTG':'L', 'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q', 'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTT':'V', 'GTG':'V', 'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E', 'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S', 'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_', 'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W',
}

def get_genetic_code(table_id=1):
    code = STANDARD_GENETIC_CODE.copy()
    if table_id == 2:
        code.update({'AGA': '_', 'AGG': '_', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 3:
        code.update({'ATA': 'M', 'TGA': 'W', 'CTA': 'T', 'CTC': 'T', 'CTG': 'T', 'CTT': 'T'})
    elif table_id == 4:
        code.update({'TGA': 'W'})
    elif table_id == 5:
        code.update({'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 6:
        code.update({'TAA': 'Q', 'TAG': 'Q'})
    elif table_id == 9:
        code.update({'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 10:
        code.update({'TGA': 'C'})
    elif table_id == 11:
        pass
    elif table_id == 12:
        code.update({'CTG': 'S'})
    elif table_id == 13:
        code.update({'AGA': 'G', 'AGG': 'G', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 14:
        code.update({'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W', 'TAA': 'Y'})
    elif table_id == 16:
        code.update({'TAG': 'L'})
    elif table_id == 21:
        code.update({'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W', 'TAA': 'Y'})
    elif table_id == 22:
        code.update({'TCA': '_', 'TAG': 'L'})
    elif table_id == 23:
        code.update({'TTA': '_'})
    elif table_id == 24:
        code.update({'AGA': 'S', 'AGG': 'K', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 25:
        code.update({'TGA': 'G'})
    elif table_id == 26:
        code.update({'CTG': 'A'})
    elif table_id == 27:
        code.update({'TAA': 'Q', 'TAG': 'Q', 'TGA': 'W'})
    elif table_id == 28:
        code.update({'TAA': 'Q', 'TAG': 'Q', 'TGA': 'W'})
    elif table_id == 29:
        code.update({'TAA': 'Y', 'TAG': 'Y'})
    elif table_id == 30:
        code.update({'TAA': 'E', 'TAG': 'E'})
    elif table_id == 31:
        code.update({'TGA': 'W'})
    elif table_id == 33:
        code.update({'TAG': 'L', 'TCA': '_'})
    return code

IUPAC_DEGENERATE = {
    'A': ['A'], 'C': ['C'], 'G': ['G'], 'T': ['T'], 'U': ['T'],
    'R': ['A', 'G'], 'Y': ['C', 'T'], 'S': ['G', 'C'], 'W': ['A', 'T'],
    'K': ['G', 'T'], 'M': ['A', 'C'], 'B': ['C', 'G', 'T'],
    'D': ['A', 'G', 'T'], 'H': ['A', 'C', 'T'], 'V': ['A', 'C', 'G'],
    'N': ['A', 'C', 'G', 'T']
}

def translate_dna(dna_seq, table_id=1):
    dna_seq = dna_seq.upper().replace('U', 'T')
    code_table = get_genetic_code(table_id)
    protein = []
    
    for i in range(0, len(dna_seq) - 2, 3):
        codon = dna_seq[i:i+3]
        if any(c in IUPAC_DEGENERATE for c in codon) and not all(c in 'ACGT' for c in codon):
            bases_lists = [IUPAC_DEGENERATE.get(c, [c]) for c in codon]
            import itertools
            possible_codons = [''.join(x) for x in itertools.product(*bases_lists)]
            translated_set = {code_table.get(p_codon, 'X') for p_codon in possible_codons}
            if len(translated_set) == 1:
                protein.append(next(iter(translated_set)))
            else:
                protein.append('X')
        else:
            protein.append(code_table.get(codon, 'X'))
    return "".join(protein)

def get_table_display_name(table_id, lang="en"):
    names_en = {
        1: "Table 1: Standard",
        2: "Table 2: Vertebrate Mitochondrial",
        3: "Table 3: Yeast Mitochondrial",
        4: "Table 4: Mold, Protozoan, Coelenterate Mitochondrial and Mycoplasma/Spiroplasma",
        5: "Table 5: Invertebrate Mitochondrial",
        6: "Table 6: Ciliate, Dasycladacean and Hexamita Nuclear",
        9: "Table 9: Echinoderm and Flatworm Mitochondrial",
        10: "Table 10: Euplotid Nuclear",
        11: "Table 11: Bacterial, Archaeal and Plant Plastid",
        12: "Table 12: Alternative Yeast Nuclear",
        13: "Table 13: Ascidian Mitochondrial",
        14: "Table 14: Alternative Flatworm Mitochondrial",
        16: "Table 16: Chlorophycean Mitochondrial",
        21: "Table 21: Trematode Mitochondrial",
        22: "Table 22: Scenedesmus obliquus Mitochondrial",
        23: "Table 23: Thraustochytrium Mitochondrial",
        24: "Table 24: Rhabdopleuridae Mitochondrial",
        25: "Table 25: Candidate Division SR1 and Gracilibacteria",
        26: "Table 26: Pachysolen tannophilus Nuclear",
        27: "Table 27: Karyorelict Nuclear",
        28: "Table 28: Condylostoma Nuclear",
        29: "Table 29: Mesodinium Nuclear",
        30: "Table 30: Peritrich Nuclear",
        31: "Table 31: Microsporidian Mitochondrial",
        33: "Table 33: Green Algal Mitochondrial",
    }
    names_zh = {
        1: "表 1: Standard (标准密码子)",
        2: "表 2: Vertebrate Mitochondrial (脊椎动物线粒体)",
        3: "表 3: Yeast Mitochondrial (酵母线粒体)",
        4: "表 4: Mold/Protozoan/Coelenterate Mitochondrial & Mycoplasma/Spiroplasma (霉菌/原生动物/腔肠动物线粒体及支原体/螺旋体)",
        5: "表 5: Invertebrate Mitochondrial (无脊椎动物线粒体)",
        6: "表 6: Ciliate, Dasycladacean and Hexamita Nuclear (纤毛虫/伞藻/六鞭毛虫核基因)",
        9: "表 9: Echinoderm and Flatworm Mitochondrial (棘皮动物和扁形动物线粒体)",
        10: "表 10: Euplotid Nuclear (游仆虫核基因)",
        11: "表 11: Bacterial, Archaeal and Plant Plastid (细菌/古菌/植物质粒)",
        12: "表 12: Alternative Yeast Nuclear (候选酵母核基因)",
        13: "表 13: Ascidian Mitochondrial (海鞘线粒体)",
        14: "表 14: Alternative Flatworm Mitochondrial (候选扁形动物线粒体)",
        16: "表 16: Chlorophycean Mitochondrial (绿藻线粒体)",
        21: "表 21: Trematode Mitochondrial (吸虫线粒体)",
        22: "表 22: Scenedesmus obliquus Mitochondrial",
        23: "表 23: Thraustochytrium Mitochondrial",
        24: "表 24: Rhabdopleuridae Mitochondrial",
        25: "表 25: Candidate Division SR1 and Gracilibacteria",
        26: "表 26: Pachysolen tannophilus Nuclear",
        27: "表 27: Karyorelict Nuclear",
        28: "表 28: Condylostoma Nuclear",
        29: "表 29: Mesodinium Nuclear",
        30: "表 30: Peritrich Nuclear",
        31: "表 31: Microsporidian Mitochondrial",
        33: "表 33: Green Algal Mitochondrial",
    }
    if lang == "zh":
        return names_zh.get(table_id, names_en.get(table_id, f"Table {table_id}"))
    return names_en.get(table_id, f"Table {table_id}")





def ensure_local_db_dir(dir_path):
    try:
        if not os.path.exists(dir_path):
            os.makedirs(dir_path, exist_ok=True)
        gitignore_path = os.path.join(dir_path, ".gitignore")
        if not os.path.exists(gitignore_path):
            with open(gitignore_path, "w", encoding="utf-8") as f:
                f.write("*\n")
        return True
    except PermissionError:
        return False
    except Exception:
        return False

def load_all_config_data():
    global CONFIG_FILE_PATH
    if not os.path.exists(CONFIG_FILE_PATH):
        config_dir = os.path.dirname(CONFIG_FILE_PATH)
        if config_dir and not os.path.exists(config_dir):
            ensure_local_db_dir(config_dir)
        return {"lang": "en", "loglevel": "INFO", "logfile": "", "rust_bin_path": "", "db_records": []}
    try:
        with open(CONFIG_FILE_PATH, "r", encoding="utf-8") as f:
            data = json.load(f)
            if not isinstance(data, dict):
                data = {}
            if "lang" not in data: data["lang"] = "en"
            if "loglevel" not in data: data["loglevel"] = "INFO"
            if "logfile" not in data: data["logfile"] = ""
            if "rust_bin_path" not in data: data["rust_bin_path"] = ""
            if "db_records" not in data: data["db_records"] = []
            return data
    except Exception as e:
        logger.error(f"Failed to load config from {CONFIG_FILE_PATH}: {e}")
        return {"lang": "en", "loglevel": "INFO", "logfile": "", "rust_bin_path": "", "db_records": []}

def save_all_config_data(data):
    global CONFIG_FILE_PATH
    try:
        config_dir = os.path.dirname(CONFIG_FILE_PATH)
        if config_dir and not os.path.exists(config_dir):
            ensure_local_db_dir(config_dir)
        with open(CONFIG_FILE_PATH, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=4, ensure_ascii=False)
    except Exception as e:
        logger.error(f"Failed to save config to {CONFIG_FILE_PATH}: {e}")

def load_db_records():
    data = load_all_config_data()
    records = []
    updated = False
    new_db_records = []
    for item in data["db_records"]:
        prefix = item.get("prefix", "")
        is_created = item.get("is_created", False)
        if not prefix: continue
        prefix = format_path(prefix)
        if os.path.exists(prefix + ".nin") or os.path.exists(prefix + ".pin"):
            records.append((prefix, is_created))
            item["prefix"] = prefix
            new_db_records.append(item)
        else:
            updated = True
    if updated:
        data["db_records"] = new_db_records
        save_all_config_data(data)
    return records

def save_db_record(prefix, is_created=False):
    prefix = format_path(prefix)
    data = load_all_config_data()
    found = False
    for item in data["db_records"]:
        if format_path(item.get("prefix")) == prefix:
            found = True
            item["is_created"] = item.get("is_created", False) or is_created
            break
    if not found:
        data["db_records"].append({"prefix": prefix, "is_created": is_created})
    save_all_config_data(data)

def load_config():
    data = load_all_config_data()
    return {"lang": data["lang"], "loglevel": data["loglevel"], "logfile": data["logfile"], "rust_bin_path": data.get("rust_bin_path", "")}

def save_config(key, value):
    data = load_all_config_data()
    if key == "lang":
        data["lang"] = value
    elif key == "loglevel":
        data["loglevel"] = value
    elif key == "logfile":
        data["logfile"] = format_path(value)
    elif key == "rust_bin_path":
        data["rust_bin_path"] = format_path(value)
    save_all_config_data(data)


def which_blast_tools():
    tools = [BLAST_BUILD_TOOL] + BLAST_PROGRAMS
    result = {}
    for t in tools:
        result[t] = shutil.which(t)
    return result


def blast_is_installed():
    tools = which_blast_tools()
    if not tools[BLAST_BUILD_TOOL]:
        return False
    if not any(tools[p] for p in BLAST_PROGRAMS):
        return False
    return True


def parse_fasta(path_or_text, is_file=True):
    if is_file:
        with open(path_or_text, "r", encoding="utf-8", errors="ignore") as fh:
            text = fh.read()
    else:
        text = path_or_text
    records = []
    seq_id = None
    header = None
    seq_chunks = []
    for line in text.splitlines():
        line = line.rstrip()
        if not line: continue
        if line.startswith(">"):
            if seq_id is not None:
                records.append((seq_id, header, "".join(seq_chunks)))
            header = line[1:].strip()
            seq_id = header.split()[0] if header else "unknown"
            seq_chunks = []
        else:
            seq_chunks.append(line.strip())
    if seq_id is not None:
        records.append((seq_id, header, "".join(seq_chunks)))
    return records


def detect_sequence_type(path_or_text, is_file=True, sample_size=2000):
    records = parse_fasta(path_or_text, is_file=is_file)
    if not records: return None
    sample = "".join(seq for _, _, seq in records)[:sample_size].upper()
    if not sample: return None
    nucl_chars = set("ACGTUN")
    nucl_count = sum(1 for c in sample if c in nucl_chars)
    ratio = nucl_count / len(sample)
    return "nucl" if ratio >= 0.90 else "prot"


def choose_blast_program(db_type, query_type):
    mapping = {
        ("nucl", "nucl"): "blastn",
        ("nucl", "prot"): "tblastn",
        ("prot", "nucl"): "blastx",
        ("prot", "prot"): "blastp",
    }
    return mapping.get((db_type, query_type))


def get_monospace_font():
    import tkinter.font as tkfont
    try:
        available = tkfont.families()
        for f in ["Consolas", "Courier New", "DejaVu Sans Mono", "Menlo", "Monaco", "Liberation Mono"]:
            if f in available:
                return (f, 10)
    except Exception:
        pass
    return "TkFixedFont"


# =========================================================
# Core Refactoring: System Call Functions with Elegant Logging Support / 核心重构：支持优雅 Logging 的系统调用函数
# =========================================================

def to_windows_path(path):
    if not path:
        return path
    if sys.platform != "win32" and isinstance(path, str) and (path.startswith("/") or "/" in path):
        if path.startswith("-"):
            return path
        try:
            proc = subprocess.run(["wslpath", "-w", path], capture_output=True, text=True)
            if proc.returncode == 0:
                return proc.stdout.strip()
        except Exception:
            pass
    return path


def run_command(cmd_list, timeout=None, proc_store=None):
    """Asynchronously stream process output to logs at appropriate log levels / 通过系统标准流，将进程流以不同的日志级别异步输出"""
    if cmd_list and len(cmd_list) > 0:
        exe = cmd_list[0]
        resolved_exe = shutil.which(exe)
        if not resolved_exe and sys.platform != "win32":
            resolved_exe = shutil.which(exe + ".exe")
        if resolved_exe:
            cmd_list = [resolved_exe] + cmd_list[1:]
            
            # Convert Linux paths when WSL launches Windows BLAST binaries. / 当 WSL 调用 Windows 版 BLAST 时转换路径。
            if sys.platform != "win32" and resolved_exe.lower().endswith(".exe"):
                new_cmd = [resolved_exe]
                for arg in cmd_list[1:]:
                    new_cmd.append(to_windows_path(str(arg)))
                cmd_list = new_cmd

    cmd_str = " ".join(str(x) for x in cmd_list)
    logger.info(f"Executing external command: {cmd_str}")
    
    out_lines, err_lines = [], []
    
    def read_stdout(stream):
        try:
            for line in stream:
                out_lines.append(line)
                logger.debug(f"[BLAST STDOUT] {line.rstrip()}")
        except Exception:
            pass

    def read_stderr(stream):
        try:
            for line in stream:
                err_lines.append(line)
                logger.warning(f"[BLAST STDERR] {line.rstrip()}")
        except Exception:
            pass

    try:
        proc = subprocess.Popen(
            cmd_list,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            errors="ignore",
            bufsize=1
        )
        if proc_store is not None:
            proc_store.append(proc)
        
        t_out = threading.Thread(target=read_stdout, args=(proc.stdout,))
        t_err = threading.Thread(target=read_stderr, args=(proc.stderr,))
        t_out.start()
        t_err.start()
        
        try:
            proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
            logger.error(f"Process automatically timed out after {timeout} seconds.")
            return -1, "".join(out_lines), "Command timeout expiration."

        t_out.join()
        t_err.join()
        return proc.returncode, "".join(out_lines), "".join(err_lines)

    except FileNotFoundError:
        err_msg = f"Target execution environment tool '{cmd_list[0]}' not found inside system paths."
        logger.error(err_msg)
        return -1, "", err_msg
    except Exception as e:
        err_msg = f"Runtime command failure trace: {e}"
        logger.error(err_msg)
        return -1, "", err_msg


def build_database(fasta_path, db_type, db_prefix):
    out_dir = os.path.dirname(db_prefix)
    if out_dir and not os.path.isdir(out_dir):
        os.makedirs(out_dir, exist_ok=True)

    cmd = [BLAST_BUILD_TOOL, "-in", fasta_path, "-dbtype", db_type, "-out", db_prefix, "-parse_seqids"]
    code, out, err = run_command(cmd, timeout=300)
    if code == 0:
        logger.info("Database built successfully via makeblastdb.")
        return True, out.strip() or "Database built successfully."
    else:
        logger.error(f"makeblastdb failed with returncode {code}.")
        return False, (err.strip() or out.strip() or "Database build failed.")


def run_blast_search(program, query_path, db_prefix, evalue="10", max_target_seqs="20",
                     matrix="BLOSUM62", extra_args_str=None, timeout=600, short_seq_mode=False,
                     remote=False, proc_store=None):
    cmd = [program, "-query", query_path]
    if remote:
        cmd.extend(["-db", db_prefix, "-remote"])
    else:
        cmd.extend(["-db", db_prefix])

    if short_seq_mode:
        effective_evalue = "1000"
        if program == "blastn":
            cmd.extend(["-task", "blastn-short", "-word_size", "7"])
        elif program == "blastp":
            cmd.extend(["-task", "blastp-short", "-word_size", "2"])
    else:
        effective_evalue = str(evalue)

    cmd.extend(["-evalue", effective_evalue, "-max_target_seqs", str(max_target_seqs), "-outfmt", "0"])
    if program in ["blastp", "blastx", "tblastn", "tblastx"]:
        cmd.extend(["-matrix", matrix])

    if extra_args_str:
        import shlex
        try: cmd.extend(shlex.split(extra_args_str))
        except Exception as e: logger.warning(f"Failed to parse extra args via shlex: {e}")

    code, out, err = run_command(cmd, timeout=timeout, proc_store=proc_store)
    if code == 0:
        logger.info(f"BLAST program ({program}) finished execution without errors.")
        return True, out
    else:
        logger.error(f"BLAST program execution ended with crash code {code}.")
        return False, (err.strip() or out.strip() or "BLAST core processing failed.")


# =========================================================
# Parse BLAST text results (-outfmt 0) / 解析 BLAST 文本结果（-outfmt 0）
# =========================================================

SCORE_RE = re.compile(r"Score\s*=\s*([\d.]+)\s*bits\s*\((\d+)\),\s*Expect\s*=\s*([\d.eE+\-]+)")
IDENTITY_RE = re.compile(r"Identities\s*=\s*(\d+)/(\d+)\s*\((\d+)%\)")
LENGTH_RE = re.compile(r"^Length\s*=\s*(\d+)", re.MULTILINE)
QUERY_COORD_RE = re.compile(r"Query\s+(\d+)\s+.*\s+(\d+)")

def parse_blast_text(raw_text):
    try:
        if not raw_text or "Query=" not in raw_text: return None
        query_split = re.split(r"\nQuery=\s*", "\n" + raw_text)
        query_blocks = [q for q in query_split[1:] if q.strip()]
        results = []
        for qblock in query_blocks:
            lines = qblock.splitlines()
            query_desc = lines[0].strip() if lines else "unknown"
            query_id = query_desc.split()[0] if query_desc else "unknown"
            q_len_match = LENGTH_RE.search(qblock)
            query_length = int(q_len_match.group(1)) if q_len_match else 0
            block_text = qblock
            if "***** No hits found *****" in block_text:
                results.append({"query_id": query_id, "query_length": query_length, "no_hits": True, "hits": []})
                continue
            stats_pos = block_text.find("\nLambda")
            if stats_pos != -1: block_text = block_text[:stats_pos]
            parts = re.split(r"\n>\s*", block_text)
            hits = []
            for part in parts[1:]:
                sub_lines = part.splitlines()
                sub_desc = sub_lines[0].strip() if sub_lines else "unknown"
                subject_id = sub_desc.split()[0] if sub_desc else "unknown"
                length_m = LENGTH_RE.search(part)
                sbjct_len = length_m.group(1) if length_m else ""
                hsp_parts = re.split(r"\n\s*Score\s*=\s*", "\n" + part)
                for h_idx, h_part in enumerate(hsp_parts[1:]):
                    h_content = "Score = " + h_part
                    score_m = SCORE_RE.search(h_content)
                    identity_m = IDENTITY_RE.search(h_content)
                    coords = QUERY_COORD_RE.findall(h_content)
                    if coords:
                        all_nums = []
                        for c in coords: all_nums.extend([int(c[0]), int(c[1])])
                        q_start, q_end = min(all_nums), max(all_nums)
                    else:
                        q_start = q_end = 0
                    hit = {
                        "subject_id": subject_id,
                        "description": sub_desc,
                        "score_bits": score_m.group(1) if score_m else "",
                        "evalue": score_m.group(3) if score_m else "",
                        "identity": f"{identity_m.group(1)}/{identity_m.group(2)} ({identity_m.group(3)}%)" if identity_m else "",
                        "length": sbjct_len,
                        "q_start": q_start, "q_end": q_end, "hsp_index": h_idx + 1,
                        "alignment_text": "> " + sub_desc + "\n" + h_content.strip(),
                    }
                    hits.append(hit)
            results.append({"query_id": query_id, "query_length": query_length, "no_hits": False, "hits": hits})
        return results if results else None
    except Exception as e:
        logger.error(f"Error occurred while parsing alignment results: {e}")
        return None

def normalize_rust_blast_hit(hit, hsp_index=1):
    normalized = dict(hit or {})
    subject_id = normalized.get("subject_id") or normalized.get("sseqid") or normalized.get("subject") or "unknown"
    normalized["subject_id"] = str(subject_id)

    def as_int_value(*keys, default=0):
        for key in keys:
            if key in normalized and normalized[key] not in (None, ""):
                try:
                    return int(float(normalized[key]))
                except Exception:
                    pass
        return default

    def as_float_value(*keys, default=0.0):
        for key in keys:
            if key in normalized and normalized[key] not in (None, ""):
                try:
                    return float(normalized[key])
                except Exception:
                    pass
        return default

    q_start = as_int_value("q_start", "qstart", default=0)
    q_end = as_int_value("q_end", "qend", default=0)
    sstart = as_int_value("sstart", "s_start", default=0)
    send = as_int_value("send", "s_end", default=0)
    length = as_int_value("length", default=max(0, abs(q_end - q_start) + 1 if q_start and q_end else 0))
    nident = as_int_value("nident", default=0)
    pident = as_float_value("pident", "identity_pct", default=(nident * 100.0 / length if length else 0.0))
    bitscore = as_float_value("score_bits", "bitscore", default=0.0)

    normalized["q_start"] = q_start
    normalized["q_end"] = q_end
    normalized["sstart"] = sstart
    normalized["send"] = send
    normalized["length"] = length
    normalized["nident"] = nident
    normalized["pident"] = pident
    normalized["score_bits"] = bitscore
    normalized["bitscore"] = bitscore
    normalized["evalue"] = str(normalized.get("evalue", "-"))
    normalized["hsp_index"] = normalized.get("hsp_index", hsp_index)

    if not normalized.get("identity"):
        if nident and length:
            normalized["identity"] = f"{nident}/{length} ({pident:.1f}%)"
        elif length:
            normalized["identity"] = f"{pident:.1f}%"
        else:
            normalized["identity"] = f"{pident:.1f}%"

    if not normalized.get("alignment_text"):
        qseq = normalized.get("qseq")
        sseq = normalized.get("sseq")
        strand = "-" if sstart and send and sstart > send else "+"
        lines = [
            f"> {normalized['subject_id']}",
            f" Score = {bitscore:g} bits, Expect = {normalized['evalue']}, Identity = {normalized['identity']}, Length = {length}",
            f" Location = {sstart}-{send} ({strand})",
        ]
        if qseq and sseq:
            midline = "".join("|" if qc.upper() == sc.upper() and qc != "-" else " " for qc, sc in zip(str(qseq), str(sseq)))
            lines.extend([
                "",
                f"Query  {q_start:<6} {qseq} {q_end}",
                f"             {midline}",
                f"Sbjct  {sstart:<6} {sseq} {send}",
            ])
        normalized["alignment_text"] = "\n".join(lines)

    return normalized

def normalize_rust_hit_list(hits):
    return [normalize_rust_blast_hit(hit, idx + 1) for idx, hit in enumerate(hits or [])]

def normalize_rust_design_results(raw_results, mode):
    if mode == "sgrna":
        items = raw_results if isinstance(raw_results, list) else []
        for sg in items:
            sg["hits"] = normalize_rust_hit_list(sg.get("hits", []))
        return items

    if mode == "unlimited":
        results = raw_results if isinstance(raw_results, dict) else {}
        for direction in ("forward", "reverse"):
            for primer in results.get(direction, []) or []:
                primer["hits"] = normalize_rust_hit_list(primer.get("hits", []))
        return results

    pairs = raw_results if isinstance(raw_results, list) else []
    for pair in pairs:
        pair["F_hits"] = normalize_rust_hit_list(pair.get("F_hits", pair.get("forward_hits", [])))
        pair["R_hits"] = normalize_rust_hit_list(pair.get("R_hits", pair.get("reverse_hits", [])))
        pair["off_targets"] = normalize_rust_hit_list(pair.get("off_targets", []))
    return pairs

def extract_sbjct_sequence(alignment_text):
    if not alignment_text: return ""
    sbjct_lines = []
    for line in alignment_text.splitlines():
        if line.strip().startswith("Sbjct"):
            parts = line.split()
            if len(parts) >= 3:
                sbjct_lines.append(parts[2].replace("-", ""))
    return "".join(sbjct_lines)


def extract_sbjct_start(alignment_text):
    if not alignment_text: return None
    for line in alignment_text.splitlines():
        if line.strip().startswith("Sbjct"):
            parts = line.split()
            if len(parts) >= 2:
                try: return parts[1]
                except Exception: pass
    return None


def calculate_primer_metrics(seq):
    seq = clean_dna_seq(seq)
    length = len(seq)
    if length == 0:
        return {
            "length": 0, "gc": 0.0, "tm": 0.0, "gc_3end": 0, 
            "dimer_consec": 0, "dimer_total": 0, "seq": ""
        }
    
    g_count = seq.count('G')
    c_count = seq.count('C')
    gc = (g_count + c_count) / length * 100.0 if length > 0 else 0.0
    
    a_count = seq.count('A')
    t_count = seq.count('T') or seq.count('U')
    if length < 14:
        tm = 2.0 * (a_count + t_count) + 4.0 * (g_count + c_count)
    else:
        tm = 64.9 + 41.0 * (g_count + c_count - 16.4) / length
        
    last_5 = seq[-5:] if length >= 5 else seq
    gc_3end = last_5.count('G') + last_5.count('C')
    
    rev_seq = reverse_complement(seq)
    
    dimer_consec = 0
    dimer_total = 0
    for offset in range(-length + 1, length):
        current_consec = 0
        current_total = 0
        for i in range(length):
            j = i + offset
            if 0 <= j < length:
                is_match = (
                    (seq[i] == 'A' and rev_seq[j] == 'T') or
                    (seq[i] == 'T' and rev_seq[j] == 'A') or
                    (seq[i] == 'G' and rev_seq[j] == 'C') or
                    (seq[i] == 'C' and rev_seq[j] == 'G')
                )
                if is_match:
                    current_consec += 1
                    current_total += 1
                    if current_consec > dimer_consec:
                        dimer_consec = current_consec
                else:
                    current_consec = 0
        if current_total > dimer_total:
            dimer_total = current_total
            
    return {
        "length": length,
        "gc": gc,
        "tm": tm,
        "gc_3end": gc_3end,
        "dimer_consec": dimer_consec,
        "dimer_total": dimer_total,
        "seq": seq
    }


# =========================================================
# Custom Triple-Button Delete Dialog / 自定义三键删除对话框
# =========================================================
class CustomDeleteDialog(tk.Toplevel):
    def __init__(self, parent, title, message, yes_text, record_text, cancel_text):
        super().__init__(parent)
        self.title(title)
        self.geometry("500x175")
        self.resizable(False, False)
        self.transient(parent)
        self.grab_set()
        
        self.result = "cancel"
        
        content_frm = ttk.Frame(self, padding=20)
        content_frm.pack(fill="both", expand=True)
        pack_dialog_icon(content_frm, "warning")
        lbl = ttk.Label(content_frm, text=message, justify="left", wraplength=400)
        lbl.pack(side="left", fill="both", expand=True)
        
        btn_frm = ttk.Frame(self)
        btn_frm.pack(fill="x", side="bottom", pady=(0, 15))
        
        def on_yes():
            self.result = "yes"
            self.destroy()
            
        def on_record():
            self.result = "record"
            self.destroy()
            
        def on_cancel():
            self.result = "cancel"
            self.destroy()
            
        ttk.Button(btn_frm, text=yes_text, command=on_yes).pack(side="left", padx=(20, 10))
        ttk.Button(btn_frm, text=record_text, command=on_record).pack(side="left", padx=10)
        ttk.Button(btn_frm, text=cancel_text, command=on_cancel).pack(side="right", padx=(10, 20))
        
        self.protocol("WM_DELETE_WINDOW", on_cancel)
        center_window_on_parent(self, parent)
        self.wait_window(self)


# =========================================================
# Graphical User Interface Class / 图形界面类
# =========================================================

class BlastGUI(tk.Tk):
    def __init__(self, default_level=logging.INFO):
        super().__init__()
        
        # Load persisted UI language before building widgets. / 构建控件前先加载持久化语言设置。
        self.app_config = load_config()
        self.lang = self.app_config.get("lang", "en")
        
        self.title(self.t("title"))
        self.geometry("1020x750")
        self.minsize(920, 650)

        # Tkinter variables back widgets and survive language refreshes. / Tkinter 变量绑定控件，并在语言刷新时保留状态。
        self.db_prefix_var = tk.StringVar()
        self.db_type_var = tk.StringVar(value="auto")
        self.query_mode_var = tk.StringVar(value="text")
        self.query_type_var = tk.StringVar(value="auto")
        self.program_var = tk.StringVar(value="auto")
        self.query_type_var.trace_add("write", self._update_matrix_state)
        self.program_var.trace_add("write", self._update_matrix_state)
        self.evalue_var = tk.StringVar(value="10")
        self.max_targets_var = tk.StringVar(value="20")
        self.short_seq_mode_var = tk.BooleanVar(value=False)
        self.remote_var = tk.BooleanVar(value=False)
        self.remote_db_var = tk.StringVar(value="nr")
        self.highlight_mode_var = tk.StringVar(value="mismatch")

        self.db_fasta_var = tk.StringVar()
        self.db_name_var = tk.StringVar(value="mydb")
        self.db_out_dir_var = tk.StringVar()
        self.query_file_var = tk.StringVar()
        self.matrix_var = tk.StringVar(value="BLOSUM62")
        self.extra_args_var = tk.StringVar()
        self.status_var = tk.StringVar(value=self.t("status_ready"))
        self.run_db_label_var = tk.StringVar(value=self.t("run_db_none"))
        self._run_status_key = "run_status_ready"
        self._run_status_kwargs = {}
        self.run_status_var = tk.StringVar(value=self.t("run_status_ready"))
        self.filter_var = tk.StringVar()
        self.filter_var.trace_add("write", lambda *args: self._populate_results() if hasattr(self, "result_tree") else None)
        self.action_tips_var = tk.StringVar()

        # Runtime caches for parsed BLAST results and lazy raw-output rendering. / 运行期缓存 BLAST 解析结果，并支持原始输出延迟渲染。
        self.last_raw_output = ""
        self.last_parsed = None
        self.current_query_seqs = {}
        self.hit_map = {}
        self.gene_info_map = {}
        self.hit_to_gene_map = {}
        self.current_selected_alignment = ""
        self._paste_cache = ""
        self._historical_records = load_db_records()
        self._raw_lines = []
        self._loaded_lines_count = 0
        self.db_log_history = []

        self._build_menu()
        self._build_layout()

        # Stream logs into the Tk text widget without touching Tk from worker threads. / 将日志推送到 Tk 文本框，同时避免工作线程直接操作 Tk。
        self.tk_handler = TkinterLogHandler(self)
        self.tk_handler.setFormatter(logging.Formatter('[%(levelname)s] %(message)s'))
        logger.addHandler(self.tk_handler)

        self._update_log_level_state(default_level)

        logger.info("Application framework completely booted inside MainThread.")
        self._check_env_on_start()

        # Add lightweight undo/redo to Entry widgets that lack native history. / 为缺少原生历史的 Entry 控件补充轻量撤销/重做。
        def on_entry_focus(event):
            widget = event.widget
            if not hasattr(widget, "_undo_stack"):
                widget._undo_stack = [widget.get()]
                widget._redo_stack = []

        def on_entry_key(event):
            widget = event.widget
            if event.keysym in ("Control_L", "Control_R", "Shift_L", "Shift_R", "Alt_L", "Alt_R", "Meta_L", "Meta_R"):
                return
            if event.state & 0x4:
                return
            if not hasattr(widget, "_undo_stack"):
                widget._undo_stack = [widget.get()]
                widget._redo_stack = []
            current = widget.get()
            if not widget._undo_stack or widget._undo_stack[-1] != current:
                widget._undo_stack.append(current)
                if len(widget._undo_stack) > 100:
                    widget._undo_stack.pop(0)
                widget._redo_stack.clear()

        def on_entry_undo(event):
            widget = event.widget
            if not hasattr(widget, "_undo_stack") or not widget._undo_stack:
                return "break"
            current = widget.get()
            if widget._undo_stack[-1] == current:
                widget._redo_stack.append(widget._undo_stack.pop())
            if not widget._undo_stack:
                widget.delete(0, "end")
                return "break"
            val = widget._undo_stack.pop()
            widget._redo_stack.append(current)
            widget.delete(0, "end")
            widget.insert(0, val)
            return "break"

        def on_entry_redo(event):
            widget = event.widget
            if not hasattr(widget, "_redo_stack") or not widget._redo_stack:
                return "break"
            current = widget.get()
            val = widget._redo_stack.pop()
            widget._undo_stack.append(current)
            widget.delete(0, "end")
            widget.insert(0, val)
            return "break"

        for entry_cls in ("Entry", "TEntry"):
            self.bind_class(entry_cls, "<FocusIn>", on_entry_focus)
            self.bind_class(entry_cls, "<KeyRelease>", on_entry_key)
            self.bind_class(entry_cls, "<Control-z>", on_entry_undo)
            self.bind_class(entry_cls, "<Control-Z>", on_entry_undo)
            self.bind_class(entry_cls, "<Control-y>", on_entry_redo)
            self.bind_class(entry_cls, "<Control-Y>", on_entry_redo)
            if sys.platform == "darwin":
                self.bind_class(entry_cls, "<Command-z>", on_entry_undo)
                self.bind_class(entry_cls, "<Command-Z>", on_entry_undo)
                self.bind_class(entry_cls, "<Command-y>", on_entry_redo)
                self.bind_class(entry_cls, "<Command-Y>", on_entry_redo)

            # Bind one localized context menu to all entry widgets. / 为所有输入框绑定同一个本地化右键菜单。
            self.bind_class(entry_cls, "<Button-3>", self._show_context_menu)
            self.bind_class(entry_cls, "<Button-2>", self._show_context_menu)

        self.bind_class("Text", "<Button-3>", self._show_context_menu)
        self.bind_class("Text", "<Button-2>", self._show_context_menu)
        
        self.after(500, self._check_rust_binary_on_startup)

    def t(self, key, **kwargs):
        text = I18N.get(self.lang, I18N["en"]).get(key, key)
        if kwargs: return text.format(**kwargs)
        return text

    def _set_run_status(self, key, **kwargs):
        self._run_status_key = key
        self._run_status_kwargs = kwargs
        self.run_status_var.set(self.t(key, **kwargs))

    def _change_lang(self, lang_code):
        if self.lang == lang_code: return
        self.lang = lang_code
        save_config("lang", lang_code)
        logger.info(f"Language switched globally to English/Chinese standard identifier: {lang_code}")
        
        self.title(self.t("title"))
        self._refresh_ui_text()

    def _show_context_menu(self, event):
        widget = event.widget
        # Focus first so the active selection is visible before the menu opens. / 先聚焦控件，使菜单打开前选区可见。
        try: widget.focus_set()
        except Exception: pass

        menu = tk.Menu(widget, tearoff=0)

        state = "normal"
        try: state = str(widget.cget("state"))
        except Exception: pass
        is_editable = (state == "normal")
        
        has_selection = False
        if isinstance(widget, (tk.Entry, ttk.Entry)):
            try: has_selection = widget.selection_present()
            except Exception: pass
        else:
            try: has_selection = bool(widget.tag_ranges("sel"))
            except Exception: pass

        has_clipboard = False
        try:
            has_clipboard = bool(self.clipboard_get())
        except Exception:
            pass

        has_undo = False
        has_redo = False
        if is_editable:
            if isinstance(widget, (tk.Entry, ttk.Entry)):
                has_undo = hasattr(widget, "_undo_stack") and len(widget._undo_stack) > 1
                has_redo = hasattr(widget, "_redo_stack") and bool(widget._redo_stack)
            elif isinstance(widget, tk.Text):
                has_undo = True
                has_redo = True

        def do_cut():
            widget.event_generate("<<Cut>>")

        def do_copy():
            widget.event_generate("<<Copy>>")

        def do_paste():
            widget.event_generate("<<Paste>>")

        def do_delete():
            if isinstance(widget, (tk.Entry, ttk.Entry)):
                if has_selection:
                    widget.delete("sel.first", "sel.last")
                else:
                    widget.delete(widget.index("insert"))
            else:
                if has_selection:
                    widget.delete("sel.first", "sel.last")
                else:
                    widget.delete("insert")

        def do_select_all():
            if isinstance(widget, (tk.Entry, ttk.Entry)):
                widget.select_range(0, "end")
                widget.icursor("end")
            else:
                widget.tag_add("sel", "1.0", "end-1c")
                widget.mark_set("insert", "end-1c")

        def do_undo():
            if isinstance(widget, (tk.Entry, ttk.Entry)):
                widget.event_generate("<Control-z>")
            else:
                try: widget.edit_undo()
                except Exception: pass

        def do_redo():
            if isinstance(widget, (tk.Entry, ttk.Entry)):
                widget.event_generate("<Control-y>")
            else:
                try: widget.edit_redo()
                except Exception: pass

        if is_editable:
            menu.add_command(label=self.t("menu_undo"), command=do_undo, state="normal" if has_undo else "disabled")
            menu.add_command(label=self.t("menu_redo"), command=do_redo, state="normal" if has_redo else "disabled")
            menu.add_separator()
            menu.add_command(label=self.t("menu_cut"), command=do_cut, state="normal" if has_selection else "disabled")
            menu.add_command(label=self.t("menu_copy"), command=do_copy, state="normal" if has_selection else "disabled")
            menu.add_command(label=self.t("menu_paste"), command=do_paste, state="normal" if has_clipboard else "disabled")
            menu.add_command(label=self.t("menu_delete"), command=do_delete, state="normal" if has_selection else "disabled")
        else:
            menu.add_command(label=self.t("menu_copy"), command=do_copy, state="normal" if has_selection else "disabled")

        menu.add_separator()
        menu.add_command(label=self.t("menu_selectall"), command=do_select_all)

        menu.post(event.x_root, event.y_root)

    def _update_log_level_state(self, logging_level):
        """Synchronously modify levels for global logger and all associated handlers / 同步修改全局 Logger 及其下属所有组件的日志级别"""
        logger.setLevel(logging_level)
        for h in logger.handlers:
            h.setLevel(logging_level)
        logger.info(f"Global logger filter runtime level shifted onto: {logging.getLevelName(logging_level)}")
        curr_level_name = logging.getLevelName(logging_level)
        if hasattr(self, "log_btn"):
            self.log_btn.config(text=f"{self.t('menu_loglevel')}: {curr_level_name}")
        
        # Avoid rewriting config when the selected level is unchanged. / 日志等级未变化时避免重复写配置。
        if hasattr(self, "app_config"):
            if self.app_config.get("loglevel") != curr_level_name:
                self.app_config["loglevel"] = curr_level_name
                save_config("loglevel", curr_level_name)

    def _refresh_ui_text(self):
        if hasattr(self, "tk_handler"):
            with self.tk_handler.queue_lock:
                self.tk_handler.log_queue.clear()
        try: current_tab = self.notebook.index(self.notebook.select())
        except Exception: current_tab = 0
            
        if hasattr(self, "query_text"):
            self._paste_cache = self._get_query_content()
        
        for widget in self.winfo_children():
            widget.destroy()
        
        self._build_menu()
        self._build_layout()
        self._restore_ui_from_state()
        
        try: self.notebook.select(current_tab)
        except Exception: pass
        self._set_working(False, self.t("status_ready"))

    def _restore_ui_from_state(self):
        if hasattr(self, "query_text"):
            self.query_text.delete("1.0", "end")
            if self._paste_cache: self.query_text.insert("1.0", self._paste_cache)
            else: self._add_placeholder()
            
        db_prefix = getattr(self, "_current_db_prefix", "")
        db_type = getattr(self, "_current_db_type", "")
        if db_prefix:
            fmt_prefix = format_path(db_prefix)
            self.run_db_label_var.set(f"{fmt_prefix} ({self.t('db_type_label')} {db_type})")
            self.db_prefix_var.set(f"{fmt_prefix} ({self.t('db_type_label')} {db_type})")
            self._refresh_db_history(db_prefix)
        else:
            self.run_db_label_var.set(self.t("run_db_none"))
            self.db_prefix_var.set("")

        # Re-render the remembered status key after language changes. / 语言切换后按已记录的状态键重新渲染文本。
        self.run_status_var.set(self.t(getattr(self, "_run_status_key", "run_status_ready"), **getattr(self, "_run_status_kwargs", {})))

        if self.last_parsed:
            self._populate_results()
            self._set_raw_text_content(self.last_raw_output)
            if self.current_selected_alignment: self._refresh_alignment_display()

    def _build_menu(self):
        if hasattr(self, "menubar_frame"): self.menubar_frame.destroy()
        self.menubar_frame = ttk.Frame(self)
        self.menubar_frame.pack(side="top", fill="x")
        
        left_menu_frm = ttk.Frame(self.menubar_frame)
        left_menu_frm.pack(side="left")
        
        file_btn = ttk.Menubutton(left_menu_frm, text=self.t("menu_file"))
        file_btn.pack(side="left", padx=5)
        file_menu = tk.Menu(file_btn, tearoff=0)
        file_menu.add_command(label=self.t("menu_save_project"), command=self._on_save_project)
        file_menu.add_command(label=self.t("menu_load_project"), command=self._on_load_project)
        file_menu.add_command(label=self.t("menu_import_raw"), command=self._import_raw)
        file_menu.add_command(label=self.t("menu_set_logfile"), command=self._on_set_logfile)
        file_menu.add_separator()
        file_menu.add_command(label=self.t("menu_exit"), command=self.quit)
        file_btn["menu"] = file_menu
        
        help_btn = ttk.Menubutton(left_menu_frm, text=self.t("menu_help"))
        help_btn.pack(side="left", padx=5)
        help_menu = tk.Menu(help_btn, tearoff=0)
        help_menu.add_command(label=self.t("menu_install_help"), command=self._show_install_help)
        help_menu.add_command(label=self.t("menu_check_env"), command=self._check_env_manual)
        help_btn["menu"] = help_menu
        
        design_btn = ttk.Menubutton(left_menu_frm, text=self.t("menu_design"))
        design_btn.pack(side="left", padx=5)
        design_menu = tk.Menu(design_btn, tearoff=0)
        design_menu.add_command(label=self.t("menu_set_rust_path"), command=self._on_set_rust_path)
        design_btn["menu"] = design_menu
        
        lang_btn = ttk.Menubutton(self.menubar_frame, text=f"{self.t('menu_lang')}: {self.t('lang_name')}")
        lang_btn.pack(side="right", padx=10)
        lang_menu = tk.Menu(lang_btn, tearoff=0)
        lang_menu.add_command(label="English", command=lambda: self._change_lang("en"))
        lang_menu.add_command(label="简体中文", command=lambda: self._change_lang("zh"))
        lang_btn["menu"] = lang_menu

        curr_level_name = logging.getLevelName(logger.getEffectiveLevel())
        self.log_btn = ttk.Menubutton(self.menubar_frame, text=f"{self.t('menu_loglevel')}: {curr_level_name}")
        self.log_btn.pack(side="right", padx=5)
        log_menu = tk.Menu(self.log_btn, tearoff=0)
        log_menu.add_command(label="DEBUG", command=lambda: self._update_log_level_state(logging.DEBUG))
        log_menu.add_command(label="INFO", command=lambda: self._update_log_level_state(logging.INFO))
        log_menu.add_command(label="WARNING", command=lambda: self._update_log_level_state(logging.WARNING))
        log_menu.add_command(label="ERROR", command=lambda: self._update_log_level_state(logging.ERROR))
        self.log_btn["menu"] = log_menu

    def _on_set_logfile(self):
        from tkinter import messagebox, filedialog
        title = self.t("menu_set_logfile")
        curr_log = self.app_config.get("logfile", "")
        choice = messagebox.askyesnocancel(
            title,
            self.t("confirm_logfile_msg", curr=format_path(curr_log) if curr_log else self.t("run_db_none"))
        )
        if choice is True:
            path = filedialog.asksaveasfilename(
                title=title,
                defaultextension=".log",
                filetypes=[("Log files", "*.log"), ("All files", "*.*")],
                initialfile=curr_log if curr_log else "localblast_gui.log"
            )
            if path:
                path = format_path(path)
                self.app_config["logfile"] = path
                save_config("logfile", path)
                setup_file_logger(path)
                logger.info(f"Log file path configured to: {path}")
                messagebox.showinfo(title, f"{self.t('msg_del_success')}: {path}")
        elif choice is False:
            self.app_config["logfile"] = ""
            save_config("logfile", "")
            setup_file_logger("")
            logger.info("Log file path cleared (logging to file disabled).")
            messagebox.showinfo(title, self.t("msg_del_success"))

    def _on_set_rust_path(self):
        from tkinter import messagebox, filedialog
        import sys
        title = self.t("menu_set_rust_path")
        curr_path = self.app_config.get("rust_bin_path", "")
        
        filetypes = [("Executables", "*.exe")] if sys.platform.startswith("win") else [("All files", "*")]
        path = filedialog.askopenfilename(
            title=title,
            filetypes=filetypes,
            initialfile=curr_path if curr_path else ""
        )
        if path:
            path = format_path(path)
            self.app_config["rust_bin_path"] = path
            save_config("rust_bin_path", path)
            messagebox.showinfo(title, f"Successfully set primer-designer path to:\n{path}")

    def _check_rust_binary_on_startup(self):
        from tkinter import messagebox
        rust_bin = detect_rust_binary()
        if not rust_bin:
            messagebox.showwarning(
                self.t("rust_bin_not_found_title"),
                self.t("rust_bin_not_found_msg")
            )

    def show_error(self, title, message):
        logger.error(f"[{title}] {message}")
        SelectableMessageDialog(self, title, message, is_error=True)

    def show_info(self, title, message):
        logger.info(f"[{title}] {message}")
        SelectableMessageDialog(self, title, message, is_error=False)

    def _on_save_project(self):
        if not self.last_raw_output and not getattr(self, "primer_design_results", None):
            self.show_info(self.t("menu_help"), self.t("msg_save_no_res"))
            return
        path = filedialog.asksaveasfilename(
            title=self.t("msg_save_project_title"), defaultextension=".json",
            initialfile=f"blast_project_{datetime.now().strftime('%Y%m%d_%H%M%S')}.json",
            filetypes=[("JSON", "*.json"), (self.t("res_col_query"), "*.*")]
        )
        if not path: return
        import json
        data = {
            "raw_output": self.last_raw_output, "parsed": self.last_parsed,
            "db_prefix": format_path(getattr(self, "_current_db_prefix", "")),
            "db_type": getattr(self, "_current_db_type", ""),
            "timestamp": datetime.now().isoformat(),
            "is_primer_design_project": getattr(self, "is_primer_design_project", False),
            "primer_design_results": getattr(self, "primer_design_results", None),
            "last_parsed_primers": getattr(self, "last_parsed_primers", None),
            "options": {
                "query_mode": "text", "query_text": self._get_query_content(),
                "query_file": format_path(self.query_file_var.get()), "query_type": self.query_type_var.get(),
                "program": self.program_var.get(), "evalue": self.evalue_var.get(),
                "max_targets": self.max_targets_var.get(), "matrix": self.matrix_var.get(),
                "extra_args": self.extra_args_var.get(), "short_seq_mode": self.short_seq_mode_var.get(),
                "remote": self.remote_var.get(), "remote_db": self.remote_db_var.get()
            }
        }
        try:
            with open(path, "w", encoding="utf-8") as f: json.dump(data, f, ensure_ascii=False, indent=2)
            self.show_info(self.t("run_status_done"), self.t("msg_save_success"))
        except Exception as e:
            self.show_error(self.t("run_status_fail"), self.t("msg_save_project_fail", err=e))

    def _on_load_project(self):
        path = filedialog.askopenfilename(
            title=self.t("msg_load_project_title"),
            filetypes=[("JSON", "*.json"), (self.t("res_col_query"), "*.*")]
        )
        if not path: return
        import json
        try:
            with open(path, "r", encoding="utf-8") as f: data = json.load(f)
            self.last_raw_output = data.get("raw_output", "")
            self.last_parsed = data.get("parsed", [])
            self.is_primer_design_project = data.get("is_primer_design_project", False)
            self.primer_design_results = data.get("primer_design_results", None)
            self.last_parsed_primers = data.get("last_parsed_primers", None)
            self._current_db_prefix = format_path(data.get("db_prefix", ""))
            self._current_db_type = data.get("db_type", "")
            self.run_db_label_var.set(f"{self._current_db_prefix} ({self.t('db_type_label')} {self._current_db_type})")
            self._refresh_db_history(self._current_db_prefix)
            options = data.get("options", {})
            if options:
                text_content = options.get("query_text", "")
                self._paste_cache = text_content
                self.query_text.delete("1.0", "end")
                if text_content:
                    self.query_text.insert("1.0", text_content)
                else:
                    self._add_placeholder()
                self.query_file_var.set(format_path(options.get("query_file", "")))
                self.query_type_var.set(options.get("query_type", "auto"))
                self.program_var.set(options.get("program", "auto"))
                self.evalue_var.set(options.get("evalue", "10"))
                self.max_targets_var.set(options.get("max_targets", "20"))
                self.matrix_var.set(options.get("matrix", "BLOSUM62"))
                self.extra_args_var.set(options.get("extra_args", ""))
                self.short_seq_mode_var.set(options.get("short_seq_mode", False))
                self.remote_var.set(options.get("remote", False))
                self.remote_db_var.set(options.get("remote_db", "nr"))
                self._toggle_short_seq_mode()
                self._toggle_remote_mode()
            self._populate_results()
            self._set_raw_text_content(self.last_raw_output)
            self.notebook.select(self.tab_result)
            has_primer = hasattr(self, "primer_tab") and str(self.primer_tab) in self.right_notebook.tabs()
            if self.is_primer_design_project:
                self.right_notebook.select(self.summary_tab)
            elif self.short_seq_mode_var.get() and has_primer:
                self.right_notebook.select(self.primer_tab)
            else:
                self.right_notebook.select(self.summary_tab)
            self.show_info(self.t("run_status_done"), self.t("msg_load_success"))
        except Exception as e:
            self.show_error(self.t("run_status_fail"), self.t("msg_load_project_fail", err=e))

    def _show_install_help(self):
        win = tk.Toplevel(self)
        win.title(self.t("menu_install_help"))
        win.geometry("640x450")
        txt = scrolledtext.ScrolledText(win, wrap="word", font=get_monospace_font())
        txt.pack(fill="both", expand=True, padx=10, pady=10)
        txt.insert("1.0", get_install_help_text(self.lang))
        txt.config(state="disabled")

    def _check_env_on_start(self):
        if not blast_is_installed(): self.after(300, self._warn_not_installed)

    def _warn_not_installed(self):
        if messagebox.askyesno(self.t("msg_blast_not_found"), f"{self.t('msg_blast_not_found')}\n{self.t('msg_view_install_guide')}"):
            self._show_install_help()

    def _check_env_manual(self):
        tools = which_blast_tools()
        lines = [f"{name:14s} : {path if path else self.t('msg_not_found')}" for name, path in tools.items()]
        self.show_info(self.t("msg_env_check_title"), "\n".join(lines))

    def _build_layout(self):
        self.notebook = ttk.Notebook(self)
        self.notebook.pack(fill="both", expand=True, padx=8, pady=(8, 0))
        self.tab_db = ttk.Frame(self.notebook)
        self.tab_run = ttk.Frame(self.notebook)
        self.tab_result = ttk.Frame(self.notebook)
        self.notebook.add(self.tab_db, text=self.t("tab_db"))
        self.notebook.add(self.tab_run, text=self.t("tab_run"))
        self.notebook.add(self.tab_result, text=self.t("tab_result"))

        bottom_frm = ttk.Frame(self)
        bottom_frm.pack(fill="x", side="bottom", padx=8, pady=4)
        self.progress = ttk.Progressbar(bottom_frm, mode="indeterminate", length=200)
        self.progress.pack(side="right", padx=5)
        SelectableLabel(bottom_frm, textvariable=self.status_var, relief="sunken", anchor="w").pack(side="left", fill="x", expand=True)

        self._build_tab_db(self.tab_db)
        self._build_tab_run(self.tab_run)
        self._build_tab_result(self.tab_result)
        self._update_primer_tab_visibility()

    def _set_working(self, is_working, status_text=""):
        if is_working:
            self.progress.start(10)
            self.status_var.set(status_text or self.t("status_working"))
        else:
            self.progress.stop()
            self.status_var.set(status_text or self.t("status_ready"))

    # ---------------- Tab 1: Database Builder / 标签页 1：数据库构建 ----------------
    def _build_tab_db(self, parent):
        pad = {"padx": 8, "pady": 6}
        self.db_frm = ttk.LabelFrame(parent, text=self.t("db_frm_title"))
        self.db_frm.pack(fill="x", **pad)

        self.db_fasta_lbl = SelectableLabel(self.db_frm, text=self.t("db_fasta_label"))
        self.db_fasta_lbl.grid(row=0, column=0, sticky="e", **pad)
        ttk.Entry(self.db_frm, textvariable=self.db_fasta_var, width=60).grid(row=0, column=1, **pad)
        ttk.Button(self.db_frm, text=self.t("db_browse"), command=self._browse_db_fasta).grid(row=0, column=2, **pad)

        SelectableLabel(self.db_frm, text=self.t("db_type_label")).grid(row=1, column=0, sticky="e", **pad)
        type_frm = ttk.Frame(self.db_frm)
        type_frm.grid(row=1, column=1, sticky="w", **pad)
        ttk.Radiobutton(type_frm, text=self.t("db_auto"), variable=self.db_type_var, value="auto").pack(side="left")
        ttk.Radiobutton(type_frm, text=self.t("db_nucl"), variable=self.db_type_var, value="nucl").pack(side="left")
        ttk.Radiobutton(type_frm, text=self.t("db_prot"), variable=self.db_type_var, value="prot").pack(side="left")

        SelectableLabel(self.db_frm, text=self.t("db_name_label")).grid(row=2, column=0, sticky="e", **pad)
        ttk.Entry(self.db_frm, textvariable=self.db_name_var, width=30).grid(row=2, column=1, sticky="w", **pad)

        SelectableLabel(self.db_frm, text=self.t("db_out_dir_label")).grid(row=3, column=0, sticky="e", **pad)
        ttk.Entry(self.db_frm, textvariable=self.db_out_dir_var, width=60).grid(row=3, column=1, sticky="w", **pad)
        ttk.Button(self.db_frm, text=self.t("db_browse"), command=self._browse_db_out_dir).grid(row=3, column=2, **pad)

        ttk.Button(self.db_frm, text=self.t("db_build_btn"), command=self._on_build_db).grid(row=4, column=1, sticky="w", **pad)

        SelectableLabel(parent, text=self.t("db_log_label")).pack(anchor="w", padx=8)
        self.db_log = scrolledtext.ScrolledText(parent, height=15, font=get_monospace_font(), state="normal")
        if getattr(self, "db_log_history", None):
            self.db_log.insert("end", "".join(self.db_log_history))
            self.db_log.see("end")
        self.db_log.config(state="disabled")
        self.db_log.pack(fill="both", expand=True, padx=8, pady=(0, 8))

        status_frm = ttk.Frame(parent)
        status_frm.pack(fill="x", padx=8, pady=(0, 8))
        SelectableLabel(status_frm, text=self.t("db_current_label")).pack(side="left")
        SelectableLabel(status_frm, textvariable=self.db_prefix_var, foreground="blue").pack(side="left")
        ttk.Button(status_frm, text=self.t("db_info_btn"), command=self._on_show_db_info).pack(side="right", padx=5)

    def _on_show_db_info(self):
        prefix = getattr(self, "_current_db_prefix", None)
        if not prefix:
            self.show_info(self.t("menu_help"), self.t("msg_select_db"))
            return
        cmd = ["blastdbcmd", "-db", prefix, "-info"]
        code, out, err = run_command(cmd, timeout=15)
        if code == 0:
            win = tk.Toplevel(self)
            win.title(self.t("db_info_title"))
            win.geometry("500x350")
            txt = scrolledtext.ScrolledText(win, font=get_monospace_font())
            txt.pack(fill="both", expand=True, padx=10, pady=10)
            txt.insert("1.0", out)
            txt.config(state="disabled")
        else:
            self.show_error(self.t("run_status_fail"), f"{self.t('msg_db_info_err')} {err or out}")

    def _browse_db_out_dir(self):
        dir_path = filedialog.askdirectory(title=self.t("db_browse_dir_title"))
        if dir_path:
            self.db_out_dir_var.set(format_path(dir_path))

    def _browse_db_fasta(self):
        paths = filedialog.askopenfilenames(
            title=self.t("db_browse"),
            filetypes=[(self.t("db_fasta_label"), "*.fasta *.fa *.fna *.faa *.txt"), (self.t("res_col_query"), "*.*")],
        )
        if paths:
            formatted_paths = [format_path(p) for p in paths]
            self.db_fasta_var.set("; ".join(formatted_paths))

    def _on_build_db(self):
        fasta_input = self.db_fasta_var.get().strip()
        if not fasta_input:
            self.show_error(self.t("run_status_fail"), self.t("msg_select_fasta"))
            return
        fasta_paths = [p.strip() for p in fasta_input.split(";") if p.strip()]
        for p in fasta_paths:
            if not os.path.isfile(p):
                self.show_error(self.t("run_status_fail"), f"{self.t('msg_file_not_exist')} {p}")
                return
        if not blast_is_installed():
            self.show_error(self.t("run_status_fail"), self.t("msg_blast_not_found"))
            return

        db_type = self.db_type_var.get()
        if db_type == "auto":
            db_type = detect_sequence_type(fasta_paths[0], is_file=True)
            if db_type is None:
                self.show_error(self.t("run_status_fail"), self.t("msg_auto_prog_err"))
                return
            logger.info(self.t("log_auto_type", type=db_type))

        db_name = self.db_name_var.get().strip() or "mydb"
        out_dir = self.db_out_dir_var.get().strip()
        if out_dir:
            if not os.path.exists(out_dir):
                try:
                    os.makedirs(out_dir, exist_ok=True)
                except Exception as e:
                    self.show_error(self.t("run_status_fail"), self.t("msg_create_dir_fail", err=e))
                    return
            db_prefix = os.path.join(out_dir, db_name)
        else:
            project_dir = os.path.dirname(os.path.abspath(__file__))
            local_db_dir = os.path.join(project_dir, "local_blast_dbs")
            try:
                # Keep generated BLAST databases out of git by default. / 默认避免把生成的 BLAST 数据库纳入 git。
                if not os.path.exists(local_db_dir):
                    os.makedirs(local_db_dir, exist_ok=True)
                gitignore_path = os.path.join(local_db_dir, ".gitignore")
                if not os.path.exists(gitignore_path):
                    with open(gitignore_path, "w", encoding="utf-8") as f:
                        f.write("*\n")
                # Use a unique folder so rebuilding never overwrites an existing database. / 使用唯一目录，避免重建时覆盖已有数据库。
                work_dir = tempfile.mkdtemp(prefix="blastdb_", dir=local_db_dir)
                db_prefix = os.path.join(work_dir, db_name)
            except PermissionError as pe:
                logger.info(f"Permission denied creating local_blast_dbs directory. Falling back to system temp directory: {pe}")
                work_dir = tempfile.mkdtemp(prefix="blastdb_")
                db_prefix = os.path.join(work_dir, db_name)
            except Exception as e:
                logger.info(f"Failed to create local_blast_dbs directory. Falling back to system temp directory: {e}")
                work_dir = tempfile.mkdtemp(prefix="blastdb_")
                db_prefix = os.path.join(work_dir, db_name)

        logger.info(self.t("log_build_start", type=db_type))
        self._set_working(True, self.t("status_working"))
        
        def task():
            merged_fasta = None
            input_fasta = fasta_paths[0]
            if len(fasta_paths) > 1:
                logger.info(self.t("log_merging", count=len(fasta_paths)))
                try:
                    tmp_merged = tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False, encoding="utf-8")
                    for p in fasta_paths:
                        with open(p, "r", encoding="utf-8", errors="ignore") as f:
                            content = f.read()
                            tmp_merged.write(content)
                            if not content.endswith("\n"): tmp_merged.write("\n")
                    tmp_merged.close()
                    merged_fasta = tmp_merged.name
                    input_fasta = merged_fasta
                except Exception as e:
                    logger.error(self.t("log_merge_err", err=e))
                    self.after(0, lambda: self.show_error(self.t("run_status_fail"), self.t("log_merge_err", err=e)))
                    self.after(0, lambda: self._set_working(False, self.t("log_build_fail")))
                    return

            success, msg = build_database(input_fasta, db_type, db_prefix)
            if merged_fasta and os.path.exists(merged_fasta):
                try: os.remove(merged_fasta)
                except Exception: pass
            self.after(0, lambda: self._on_build_db_done(success, msg, db_prefix, db_type))
            
        threading.Thread(target=task, daemon=True).start()

    def _on_build_db_done(self, success, msg, db_prefix, db_type):
        self._set_working(False, self.t("log_build_done") if success else self.t("log_build_fail"))
        if success:
            fmt_prefix = format_path(db_prefix)
            self.db_prefix_var.set(f"{fmt_prefix}  ({self.t('db_type_label')} {db_type})")
            self._current_db_prefix, self._current_db_type = db_prefix, db_type
            if hasattr(self, "run_db_label_var"):
                self.run_db_label_var.set(f"{fmt_prefix} ({self.t('db_type_label')} {db_type})")
            save_db_record(db_prefix, is_created=True)
            self._refresh_db_history(db_prefix)
        else:
            self.show_error(self.t("log_build_fail"), msg)

    def _refresh_db_history(self, current_prefix=None):
        self._historical_records = load_db_records()
        if hasattr(self, "db_history_combo"):
            self._db_info_map = {}
            display_names = []
            for prefix, is_created in self._historical_records:
                base = os.path.basename(prefix)
                display_name = f"{base} {self.t('db_created_tag')}" if is_created else base
                self._db_info_map[display_name] = (prefix, is_created)
                display_names.append(display_name)
            self.db_history_combo["values"] = display_names
            if current_prefix:
                for d_name, (prefix, _) in self._db_info_map.items():
                    if prefix == current_prefix:
                        self.db_history_combo.set(d_name)
                        return
            self.db_history_combo.set(self.t("db_history_prompt") if display_names else self.t("db_history_none"))

    def _update_active_db(self, prefix):
        db_type = "nucl" if os.path.exists(prefix + ".nin") else "prot"
        self._current_db_prefix, self._current_db_type = prefix, db_type
        fmt_prefix = format_path(prefix)
        self.run_db_label_var.set(f"{fmt_prefix} ({self.t('db_type_label')} {db_type})")
        self.db_prefix_var.set(f"{fmt_prefix}  ({self.t('db_type_label')} {db_type})")
        save_db_record(prefix, is_created=False)
        self._refresh_db_history(prefix)

    def _on_db_history_selected(self, event):
        display_name = self.db_history_combo.get()
        if not display_name or display_name in (self.t("db_history_prompt"), self.t("db_history_none")): return
        info = getattr(self, "_db_info_map", {}).get(display_name)
        if not info: return
        prefix, is_created = info
        self._update_active_db(prefix)

    def _on_delete_history_item(self):
        display_name = self.db_history_combo.get()
        if not display_name or display_name in (self.t("db_history_prompt"), self.t("db_history_none")):
            self.show_info(self.t("menu_help"), self.t("msg_del_hist_prompt"))
            return
        info = getattr(self, "_db_info_map", {}).get(display_name)
        if not info: return
        prefix, is_created = info
        
        if is_created:
            dialog = CustomDeleteDialog(
                self,
                title=self.t("del_db_title"),
                message=self.t("del_db_msg", name=os.path.basename(prefix)),
                yes_text=self.t("del_db_yes"),
                record_text=self.t("del_db_record"),
                cancel_text=self.t("del_db_cancel")
            )
            choice = dialog.result
        else:
            confirm_msg = self.t("confirm_delete_hist", name=os.path.basename(prefix)) + self.t("confirm_no_delete")
            if not messagebox.askyesno(self.t("run_del_btn"), confirm_msg): return
            choice = "record"
            
        if choice == "cancel":
            return
            
        try:
            if choice == "yes" and is_created:
                exts = [".nhr", ".nin", ".nsq", ".phr", ".pin", ".psq", ".nog", ".nsd", ".nsi", ".nnd", ".nni", ".njs", ".pog", ".psd", ".psi", ".pnd", ".pni", ".pjs"]
                for ext in exts:
                    if os.path.exists(prefix + ext): os.remove(prefix + ext)
                parent_dir = os.path.dirname(prefix)
                if os.path.isdir(parent_dir) and "blastdb_" in os.path.basename(parent_dir):
                    try: 
                        if not os.listdir(parent_dir): os.rmdir(parent_dir)
                    except Exception: pass
            data = load_all_config_data()
            data["db_records"] = [item for item in data["db_records"] if item.get("prefix") != prefix]
            save_all_config_data(data)
            if getattr(self, "_current_db_prefix", None) == prefix:
                self._current_db_prefix = self._current_db_type = None
                self.run_db_label_var.set(self.t("run_db_none"))
                self.db_prefix_var.set("")
            self._refresh_db_history()
            self.show_info(self.t("run_del_btn"), self.t("msg_del_success"))
        except Exception as e:
            self.show_error(self.t("run_status_fail"), self.t("msg_purge_hist_fail", err=e))

    # ---------------- Tab 2: Run BLAST / 标签页 2：运行 BLAST ----------------
    def _build_tab_run(self, parent):
        pad = {"padx": 8, "pady": 6}
        db_frm = ttk.LabelFrame(parent, text=self.t("run_db_frm"))
        db_frm.pack(fill="x", **pad)
        path_frm = ttk.Frame(db_frm)
        path_frm.pack(fill="x", side="top", padx=8, pady=4)
        
        self.run_db_lbl = SelectableLabel(path_frm, textvariable=self.run_db_label_var, foreground="blue")
        self.run_db_lbl.pack(side="left", fill="x", expand=True)

        hist_frm = ttk.Frame(db_frm)
        hist_frm.pack(fill="x", side="top", padx=8, pady=4)

        SelectableLabel(hist_frm, text=self.t("run_hist_label")).pack(side="left", padx=(0, 6))
        self.db_history_combo = ttk.Combobox(hist_frm, width=35, state="readonly")
        self.db_history_combo.pack(side="left", padx=(0, 6))
        self.db_history_combo.bind("<<ComboboxSelected>>", self._on_db_history_selected)
        self._refresh_db_history()
        
        ttk.Button(hist_frm, text=self.t("run_del_btn"), command=self._on_delete_history_item).pack(side="left", padx=(0, 6))
        
        self.db_browse_btn = ttk.Button(hist_frm, text=self.t("run_browse_btn"), command=self._browse_existing_db)
        self.db_browse_btn.pack(side="left", padx=(0, 6))

        q_frm = ttk.LabelFrame(parent, text=self.t("run_query_frm"))
        q_frm.pack(fill="both", expand=True, **pad)
        mode_frm = ttk.Frame(q_frm)
        mode_frm.pack(fill="x", padx=8, pady=4)
        SelectableLabel(mode_frm, text=self.t("run_query_prompt")).pack(side="left")

        self.query_text = scrolledtext.ScrolledText(q_frm, height=6, font=get_monospace_font(), undo=True)
        self.query_text.pack(fill="both", expand=True, padx=8, pady=4)
        self.placeholder_text = self.t("query_placeholder")
        self.query_text.tag_configure("placeholder", foreground="gray", font=(get_monospace_font()[0], 10, "italic"))
        self._add_placeholder()
        self.query_text.bind("<FocusIn>", self._on_query_focus_in)
        self.query_text.bind("<FocusOut>", self._on_query_focus_out)

        file_frm = ttk.Frame(q_frm)
        file_frm.pack(fill="x", padx=8, pady=4)
        self.query_file_entry = ttk.Entry(file_frm, textvariable=self.query_file_var, width=55)
        self.query_file_entry.pack(side="left", padx=(0, 6))
        self.query_file_btn = ttk.Button(file_frm, text=self.t("db_browse"), command=self._browse_query_file)
        self.query_file_btn.pack(side="left", padx=(0, 6))
        self.query_import_btn = ttk.Button(file_frm, text=self.t("run_import_btn"), command=self._import_query_file)
        self.query_import_btn.pack(side="left")

        param_frm = ttk.LabelFrame(parent, text=self.t("run_param_frm"))
        param_frm.pack(fill="x", **pad)
        SelectableLabel(param_frm, text=self.t("run_qtype_label")).grid(row=0, column=0, sticky="e", **pad)
        qtype_frm = ttk.Frame(param_frm)
        qtype_frm.grid(row=0, column=1, sticky="w", **pad)
        ttk.Radiobutton(qtype_frm, text=self.t("db_auto"), variable=self.query_type_var, value="auto").pack(side="left")
        ttk.Radiobutton(qtype_frm, text=self.t("db_nucl"), variable=self.query_type_var, value="nucl").pack(side="left")
        ttk.Radiobutton(qtype_frm, text=self.t("db_prot"), variable=self.query_type_var, value="prot").pack(side="left")

        SelectableLabel(param_frm, text=self.t("run_prog_label")).grid(row=1, column=0, sticky="e", **pad)
        self.program_combo = ttk.Combobox(param_frm, textvariable=self.program_var, width=15, state="readonly", values=["auto"] + BLAST_PROGRAMS)
        self.program_combo.grid(row=1, column=1, sticky="w", **pad)
        self.evalue_label = SelectableLabel(param_frm, text=self.t("run_evalue_label"))
        self.evalue_label.grid(row=1, column=2, sticky="e", **pad)
        self.evalue_entry = ttk.Entry(param_frm, textvariable=self.evalue_var, width=10)
        self.evalue_entry.grid(row=1, column=3, sticky="w", **pad)
        SelectableLabel(param_frm, text=self.t("run_max_targets")).grid(row=1, column=4, sticky="e", **pad)
        ttk.Entry(param_frm, textvariable=self.max_targets_var, width=8).grid(row=1, column=5, sticky="w", **pad)

        SelectableLabel(param_frm, text=self.t("run_matrix_label")).grid(row=2, column=0, sticky="e", **pad)
        self.matrix_combo = ttk.Combobox(param_frm, textvariable=self.matrix_var, width=15, state="readonly", values=["BLOSUM62", "BLOSUM45", "BLOSUM80", "PAM30", "PAM70"])
        self.matrix_combo.grid(row=2, column=1, sticky="w", **pad)
        SelectableLabel(param_frm, text=self.t("run_extra_label")).grid(row=2, column=2, sticky="e", **pad)
        arg_frm = ttk.Frame(param_frm)
        arg_frm.grid(row=2, column=3, columnspan=3, sticky="w", **pad)
        ttk.Entry(arg_frm, textvariable=self.extra_args_var, width=20).pack(side="left")
        ttk.Button(arg_frm, text="?", width=3, command=self._show_param_help).pack(side="left", padx=5)

        short_frm = ttk.Frame(param_frm)
        short_frm.grid(row=3, column=0, columnspan=6, sticky="w", padx=8, pady=(2, 6))
        ttk.Checkbutton(short_frm, text=self.t("run_short_mode"), variable=self.short_seq_mode_var, command=self._toggle_short_seq_mode).pack(side="left")
        self.remote_chk = ttk.Checkbutton(short_frm, text=self.t("run_remote_chk"), variable=self.remote_var, command=self._toggle_remote_mode)
        self.remote_chk.pack(side="left", padx=(20, 5))
        self.remote_db_label = SelectableLabel(short_frm, text=self.t("run_remote_db"))
        self.remote_db_label.pack(side="left")
        self.remote_db_entry = ttk.Entry(short_frm, textvariable=self.remote_db_var, width=10)
        self.remote_db_entry.pack(side="left", padx=5)
        self._toggle_remote_mode()

        tools_frm = ttk.Frame(q_frm)
        tools_frm.pack(fill="x", padx=8, pady=2)
        ttk.Button(tools_frm, text=self.t("run_revcomp_btn"), command=self._on_reverse_complement).pack(side="left", padx=2)
        ttk.Button(tools_frm, text=self.t("run_clean_btn"), command=self._on_clean_sequence).pack(side="left", padx=2)
        ttk.Button(tools_frm, text=self.t("run_trans_btn"), command=self._on_translate_6frame).pack(side="left", padx=2)
        ttk.Button(
            tools_frm, 
            text=self.t("run_primer_design_btn"), 
            command=self._on_primer_design_clicked
        ).pack(side="left", padx=2)
        ttk.Button(
            tools_frm, 
            text=self.t("run_clear_btn"), 
            command=self._on_clear_query,
            width=25
        ).pack(side="left", padx=5)

        run_row_frm = ttk.Frame(parent)
        run_row_frm.pack(fill="x", pady=6)
        
        run_row_frm.columnconfigure(0, weight=1)
        run_row_frm.columnconfigure(1, weight=0)
        run_row_frm.columnconfigure(2, weight=1)

        self.run_btn = ttk.Button(run_row_frm, text=self.t("run_start_btn"), command=self._on_run_blast)
        self.run_btn.grid(row=0, column=1)

        SelectableLabel(parent, textvariable=self.run_status_var, foreground="green").pack()

    def _show_param_help(self):
        messagebox.showinfo(self.t("param_help_title"), self.t("param_help_msg"))

    def _toggle_remote_mode(self):
        if self.remote_var.get():
            self.remote_db_entry.config(state="normal")
            self.db_history_combo.config(state="disabled")
            self.db_browse_btn.config(state="disabled")
        else:
            self.remote_db_entry.config(state="disabled")
            self.db_history_combo.config(state="readonly")
            if hasattr(self, "db_browse_btn"): self.db_browse_btn.config(state="normal")

    def _on_reverse_complement(self):
        content = self._get_query_content()
        if not content: return
        lines = content.splitlines()
        new_lines = []
        comp_map = str.maketrans("ATCGNatcgn", "TAGCNtagcn")
        for line in lines:
            if line.startswith(">"): new_lines.append(line + " (rev_comp)")
            else: new_lines.append(line.translate(comp_map)[::-1])
        self.query_text.delete("1.0", "end")
        self.query_text.insert("1.0", "\n".join(new_lines) + "\n")
        self.action_tips_var.set(self.t("tip_revcomp"))
        self.after(3000, lambda: self.action_tips_var.set(""))

    def _on_clean_sequence(self):
        content = self._get_query_content()
        if not content: return
        lines = content.splitlines()
        new_lines = []
        for line in lines:
            if line.startswith(">"): new_lines.append(line)
            else:
                cleaned = re.sub(r'[^A-Za-z\*\-]', '', line)
                if cleaned: new_lines.append(cleaned)
        self.query_text.delete("1.0", "end")
        self.query_text.insert("1.0", "\n".join(new_lines) + "\n")
        self.action_tips_var.set(self.t("tip_clean"))
        self.after(3000, lambda: self.action_tips_var.set(""))

    def _on_clear_query(self):
        self.query_text.delete("1.0", "end")
        self._add_placeholder()

    def _on_translate_6frame(self):
        content = self._get_query_content()
        if not content: return
        records = parse_fasta(content, is_file=False)
        if not records:
            clean_seq = re.sub(r'[^A-Za-z]', '', content)
            if clean_seq: records = [("unknown", "unknown", clean_seq)]
            else: return

        win = tk.Toplevel(self)
        win.title(self.t("trans_result_title"))
        win.geometry("850x650")
        
        top_frm = ttk.Frame(win)
        top_frm.pack(fill="x", padx=10, pady=5)
        
        row1 = ttk.Frame(top_frm)
        row1.pack(fill="x", pady=2)
        ttk.Label(row1, text=self.t("trans_seq_label")).pack(side="left")
        seq_names = [r[1] for r in records]
        combo = ttk.Combobox(row1, values=seq_names, state="readonly", width=50)
        combo.pack(side="left", padx=5, fill="x", expand=True)
        
        row2 = ttk.Frame(top_frm)
        row2.pack(fill="x", pady=2)
        table_label_text = self.t("genetic_code_table_label")
        ttk.Label(row2, text=table_label_text).pack(side="left")
        
        table_ids = [1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 16, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 33]
        table_displays = [get_table_display_name(tid, self.lang) for tid in table_ids]
        table_combo = ttk.Combobox(row2, values=table_displays, state="readonly", width=65)
        table_combo.pack(side="left", padx=5, fill="x", expand=True)
        table_combo.current(0)
        
        txt = scrolledtext.ScrolledText(win, font=get_monospace_font())
        txt.pack(fill="both", expand=True, padx=10, pady=5)
        
        def update_translation(event=None):
            idx = combo.current()
            tbl_idx = table_combo.current()
            if idx >= 0 and tbl_idx >= 0:
                selected_tid = table_ids[tbl_idx]
                seq_id, header, dna_seq = records[idx]
                dna = dna_seq.upper()
                complement_dict = {
                    'A': 'T', 'T': 'A', 'U': 'A', 'G': 'C', 'C': 'G',
                    'Y': 'R', 'R': 'Y', 'S': 'S', 'W': 'W', 'K': 'M',
                    'M': 'K', 'B': 'V', 'D': 'H', 'H': 'D', 'V': 'B',
                    'N': 'N',
                    'a': 't', 't': 'a', 'u': 'a', 'g': 'c', 'c': 'g',
                    'y': 'r', 'r': 'y', 's': 's', 'w': 'w', 'k': 'm',
                    'm': 'k', 'b': 'v', 'd': 'h', 'h': 'd', 'v': 'b',
                    'n': 'n'
                }
                rev_dna = "".join(complement_dict.get(base, base) for base in reversed(dna))
                results = []
                for i in range(3): results.append(f">Frame_{i+1}_Forward\n" + translate_dna(dna[i:], selected_tid))
                for i in range(3): results.append(f">Frame_{i+1}_Reverse\n" + translate_dna(rev_dna[i:], selected_tid))
                
                txt.config(state="normal")
                txt.delete("1.0", "end")
                txt.insert("1.0", "\n\n".join(results))
                txt.config(state="disabled")

        combo.bind("<<ComboboxSelected>>", update_translation)
        table_combo.bind("<<ComboboxSelected>>", update_translation)
        
        if seq_names:
            combo.current(0)
            update_translation()
            
        btn_frm = ttk.Frame(win)
        btn_frm.pack(fill="x", pady=5)
        ttk.Button(btn_frm, text=self.t("trans_copy_btn"), command=lambda: self._copy_to_clipboard(txt.get("1.0", "end"))).pack(side="left", padx=10)
        ttk.Button(btn_frm, text=self.t("menu_exit"), command=win.destroy).pack(side="right", padx=10)

    def _copy_to_clipboard(self, text):
        self.clipboard_clear()
        self.clipboard_append(text)
        self.show_info(self.t("menu_help"), self.t("msg_copy_clip"))

    def _toggle_short_seq_mode(self):
        if self.short_seq_mode_var.get():
            self._evalue_backup = self.evalue_var.get()
            self.evalue_var.set(f"1000 ({self.t('db_auto')})")
            self.evalue_entry.config(state="disabled")
        else:
            self.evalue_entry.config(state="normal")
            self.evalue_var.set(getattr(self, "_evalue_backup", "10"))
        self._update_primer_tab_visibility()

    def _add_placeholder(self):
        self.placeholder_text = self.t("query_placeholder")
        self.query_text.insert("1.0", self.placeholder_text)
        self.query_text.tag_add("placeholder", "1.0", "end-1c")

    def _on_query_focus_in(self, event):
        if self.query_text.tag_ranges("placeholder"): self.query_text.delete("1.0", "end")

    def _on_query_focus_out(self, event):
        if not self.query_text.get("1.0", "end-1c").strip(): self._add_placeholder()

    def _get_query_content(self):
        if self.query_text.tag_ranges("placeholder"): return ""
        return self.query_text.get("1.0", "end").strip()

    def _browse_query_file(self):
        paths = filedialog.askopenfilenames(
            title=self.t("msg_select_query_file"),
            filetypes=[(self.t("db_fasta_label"), "*.fasta *.fa *.fna *.faa *.txt"), (self.t("res_col_query"), "*.*")],
        )
        if paths:
            formatted_paths = [format_path(p) for p in paths]
            self.query_file_var.set("; ".join(formatted_paths))

    def _import_query_file(self):
        import_paths_str = self.query_file_var.get().strip()
        if not import_paths_str:
            self.show_error(self.t("run_status_fail"), self.t("msg_select_query_file"))
            return
        paths = [p.strip() for p in import_paths_str.split(";") if p.strip()]
        combined_content = []
        for p in paths:
            if not os.path.isfile(p):
                self.show_error(self.t("run_status_fail"), f"{self.t('msg_file_not_exist')} {p}")
                return
            try:
                with open(p, "r", encoding="utf-8", errors="ignore") as f:
                    content = f.read().strip()
                    if content:
                        combined_content.append(content)
            except Exception as e:
                self.show_error(self.t("run_status_fail"), f"{self.t('msg_read_query_err')} {e}")
                return
        if not combined_content:
            return
        
        if self.query_text.tag_ranges("placeholder"):
            self.query_text.delete("1.0", "end")
        
        curr_text = self.query_text.get("1.0", "end-1c")
        if curr_text and not curr_text.endswith("\n"):
            self.query_text.insert("end", "\n")
            
        self.query_text.insert("end", "\n\n".join(combined_content))
        self.query_text.see("end")
        logger.info(f"Successfully imported sequence(s) from: {', '.join(paths)}")

    def _browse_existing_db(self):
        path = filedialog.askopenfilename(
            title=self.t("run_browse_btn"),
            filetypes=[("BLAST Index", "*.nin *.nsq *.nhr *.pin *.psq *.phr"), (self.t("res_col_query"), "*.*")],
        )
        if not path: return
        prefix, ext = os.path.splitext(path)
        prefix = format_path(prefix)
        self._update_active_db(prefix)

    def _clear_alignment_ui(self):
        self.current_selected_alignment = ""
        self.align_text.config(state="normal")
        self.align_text.delete("1.0", "end")
        self.align_text.insert("1.0", f"({self.t('msg_no_hit_selected')})")
        self.align_text.config(state="disabled")

    def _validate_fasta_content(self, content):
        for line in content.splitlines():
            line = line.strip()
            if not line or line.startswith(">"): continue
            if re.search(r'[^A-Za-z\*\-]', line): return False
        return True

    def _on_run_blast(self):
        if getattr(self, "_alignment_in_progress", False):
            return
        self.is_primer_design_project = False
        self.primer_design_results = None
        self._alignment_in_progress = True
        started = False
        try:
            remote = self.remote_var.get()
            if remote:
                db_prefix = self.remote_db_var.get().strip()
                db_type = "nucl"
                if not db_prefix:
                    self.show_error(self.t("run_status_fail"), self.t("msg_remote_db_err"))
                    return
                if not messagebox.askyesno(self.t("remote_warn_title"), self.t("remote_warn_msg")): return
            else:
                db_prefix = getattr(self, "_current_db_prefix", None)
                db_type = getattr(self, "_current_db_type", None)
                if not db_prefix:
                    self.show_error(self.t("run_status_fail"), self.t("msg_select_db"))
                    return

            if not blast_is_installed():
                self.show_error(self.t("run_status_fail"), self.t("msg_blast_not_found"))
                return

            self._clear_alignment_ui()
            query_path = None
            tmp_query_file = None
            
            content = self._get_query_content()
            if not content:
                self.show_error(self.t("run_status_fail"), self.t("msg_enter_query"))
                return

            # Name-only query expansion is local-only because remote BLAST cannot fetch private DB entries. / 仅本地支持名称型 query 展开，因为远程 BLAST 无法读取私有数据库条目。
            try:
                resolved_db_prefix, resolved_gene_name, resolved_content = resolve_name_only_query(content, db_prefix)
                if resolved_gene_name is not None:
                    if remote:
                        self.show_error(self.t("run_status_fail"), "Name-only lookup requires a selected local database.")
                        return
                    content = resolved_content
            except DatabaseResolutionError as e:
                self.show_error(self.t("run_status_fail"), self.t(e.key, **e.kwargs))
                return

            if not content.startswith(">"): content = ">query\n" + content
            if not self._validate_fasta_content(content):
                self.show_error(self.t("msg_invalid_seq"), self.t("msg_invalid_seq"))
                return
            tmp_query_file = tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False, encoding="utf-8")
            tmp_query_file.write(content)
            tmp_query_file.close()
            query_path = tmp_query_file.name

            # Primer analysis reuses the original query sequences after BLAST completes. / BLAST 完成后，引物分析会复用原始 query 序列。
            try:
                parsed_queries = parse_fasta(content, is_file=False)
                self.current_query_seqs = {rec[0]: rec[2] for rec in parsed_queries}
            except Exception:
                self.current_query_seqs = {}

            query_type = self.query_type_var.get()
            if query_type == "auto":
                query_type = detect_sequence_type(query_path, is_file=True)
                if query_type is None:
                    self.show_error(self.t("run_status_fail"), self.t("run_status_fail"))
                    return

            program = self.program_var.get()
            if program == "auto":
                program = choose_blast_program(db_type, query_type)
                if not program:
                    self.show_error(self.t("run_status_fail"), self.t("msg_auto_prog_err"))
                    return

            short_seq_mode = self.short_seq_mode_var.get()
            if not short_seq_mode:
                try:
                    recs = parse_fasta(query_path, is_file=True)
                    if recs and any(len(r[2]) <= 30 for r in recs):
                        if not messagebox.askyesno(self.t("msg_short_seq_warn"), self.t("msg_short_seq_confirm")):
                            if tmp_query_file:
                                try: os.remove(query_path)
                                except Exception: pass
                            return
                except Exception: pass

            raw_evalue = self.evalue_var.get().strip()
            evalue = raw_evalue.split()[0] if raw_evalue else "10"
            max_targets = self.max_targets_var.get().strip() or "20"
            matrix = self.matrix_var.get()
            extra_args = self.extra_args_var.get().strip()

            self._set_run_status("run_status_running", prog=program)
            self.run_btn.config(text=self.t("run_stop_btn"), command=self._on_stop_blast)
            self._set_working(True, self.t("run_status_running", prog=program))
            
            self._current_proc_store = []
            self._is_cancelled = False

            def task():
                success, output = run_blast_search(program, query_path, db_prefix, evalue=evalue, 
                                                   max_target_seqs=max_targets, matrix=matrix,
                                                   extra_args_str=extra_args, short_seq_mode=short_seq_mode,
                                                   remote=remote, proc_store=self._current_proc_store)
                if tmp_query_file:
                    try: os.remove(query_path)
                    except Exception: pass
                self.after(0, lambda: self._on_run_blast_done(success, output, program))

            started = True
            threading.Thread(target=task, daemon=True).start()
        finally:
            if not started:
                self._alignment_in_progress = False

    def _on_stop_blast(self):
        if getattr(self, "_current_proc_store", None):
            proc = self._current_proc_store[0]
            if proc.poll() is None:
                self.run_btn.config(state="disabled")
                try:
                    proc.kill()
                except Exception:
                    pass
                try:
                    proc.stdout.close()
                except Exception:
                    pass
                try:
                    proc.stderr.close()
                except Exception:
                    pass
                self._is_cancelled = True
                self.show_info(self.t("run_status_cancel"), self.t("run_status_cancel"))

    def _on_run_blast_done(self, success, output, program):
        self.run_btn.config(text=self.t("run_start_btn"), command=self._on_run_blast, state="disabled")
        def cooldown_done():
            self._alignment_in_progress = False
            self.run_btn.config(state="normal")
        self.after(500, cooldown_done)
        if getattr(self, "_is_cancelled", False):
            self._set_working(False, self.t("run_status_cancel"))
            self._set_run_status("run_status_cancel")
            self._is_cancelled = False
            return
            
        self._set_working(False, self.t("run_status_done") if success else self.t("run_status_fail"))
        if not success:
            self._set_run_status("run_status_fail")
            self.show_error(self.t("run_status_fail"), output)
            return

        self._set_run_status("run_status_done")
        self.last_raw_output = output
        self.last_parsed = parse_blast_text(output)
        self._populate_results()
        
        self._set_raw_text_content(output)
        self.notebook.select(self.tab_result)
        has_primer = hasattr(self, "primer_tab") and str(self.primer_tab) in self.right_notebook.tabs()
        if self.short_seq_mode_var.get() and has_primer:
            self.right_notebook.select(self.primer_tab)
        else:
            self.right_notebook.select(self.summary_tab)

    # ---------------- Tab 3: Result Viewer / 标签页 3：结果查看 ----------------
    def _build_tab_result(self, parent):
        paned = ttk.PanedWindow(parent, orient="horizontal")
        paned.pack(fill="both", expand=True, padx=8, pady=8)

        left_frm = ttk.Frame(paned)
        paned.add(left_frm, weight=2)
        SelectableLabel(left_frm, text=self.t("res_hit_list")).pack(anchor="w")

        tree_frm = ttk.Frame(left_frm)
        tree_frm.pack(fill="both", expand=True)

        columns = ("identity", "evalue", "score", "length")
        self.result_tree = ttk.Treeview(tree_frm, columns=columns, show="tree headings", height=20)
        self.result_tree.heading("#0", text=self.t("res_col_query"), command=lambda: self._sort_column("#0", False))
        self.result_tree.heading("identity", text=self.t("res_col_identity"), command=lambda: self._sort_column("identity", False))
        self.result_tree.heading("evalue", text=self.t("res_col_evalue"), command=lambda: self._sort_column("evalue", False))
        self.result_tree.heading("score", text=self.t("res_col_score"), command=lambda: self._sort_column("score", False))
        self.result_tree.heading("length", text=self.t("res_col_length"), command=lambda: self._sort_column("length", False))
        self.result_tree.column("#0", width=220)
        self.result_tree.column("identity", width=110)
        self.result_tree.column("evalue", width=90)
        self.result_tree.column("score", width=70)
        self.result_tree.column("length", width=70)

        vsb = ttk.Scrollbar(tree_frm, orient="vertical", command=self.result_tree.yview)
        hsb = ttk.Scrollbar(tree_frm, orient="horizontal", command=self.result_tree.xview)
        self.result_tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)

        self.result_tree.grid(row=0, column=0, sticky="nsew")
        vsb.grid(row=0, column=1, sticky="ns")
        hsb.grid(row=1, column=0, sticky="ew")

        tree_frm.rowconfigure(0, weight=1)
        tree_frm.columnconfigure(0, weight=1)

        self.result_tree.bind("<<TreeviewSelect>>", self._on_select_hit)

        filter_frm = ttk.Frame(left_frm)
        filter_frm.pack(fill="x", pady=2)
        SelectableLabel(filter_frm, text=self.t("res_filter_label")).pack(side="left")
        ttk.Entry(filter_frm, textvariable=self.filter_var).pack(side="left", fill="x", expand=True)

        right_frm = ttk.Frame(paned)
        paned.add(right_frm, weight=3)
        right_nb = ttk.Notebook(right_frm)
        right_nb.pack(fill="both", expand=True)
        self.right_notebook = right_nb

        self.summary_tab = ttk.Frame(right_nb)
        self.align_tab = ttk.Frame(right_nb)
        raw_tab = ttk.Frame(right_nb)
        self.primer_tab = ttk.Frame(right_nb)
        right_nb.add(self.summary_tab, text=self.t("res_tab_graph"))
        right_nb.add(self.align_tab, text=self.t("res_tab_align"))
        right_nb.add(raw_tab, text=self.t("res_tab_raw"))
        right_nb.add(self.primer_tab, text=self.t("res_tab_primer"))
        right_nb.bind("<<NotebookTabChanged>>", self._on_right_tab_changed)

        self.canvas_frm = ttk.Frame(self.summary_tab)
        self.canvas_frm.pack(fill="both", expand=True)
        self.canvas_frm.rowconfigure(0, weight=0)
        self.canvas_frm.rowconfigure(1, weight=1)
        self.canvas_frm.columnconfigure(0, weight=1)

        self.header_canvas = tk.Canvas(self.canvas_frm, bg="white", height=55, highlightthickness=0)
        self.header_canvas.grid(row=0, column=0, sticky="ew", padx=(5, 0), pady=(5, 0))

        self.canvas = tk.Canvas(self.canvas_frm, bg="white", highlightthickness=0)
        self.canvas.grid(row=1, column=0, sticky="nsew", padx=(5, 0), pady=0)
        self.canvas.bind("<Button-1>", self._on_canvas_click)

        def double_xview(*args):
            self.canvas.xview(*args)
            self.header_canvas.xview(*args)

        def double_xscroll(first, last):
            self.hbar.set(first, last)
            self.header_canvas.xview_moveto(first)

        self.hbar = ttk.Scrollbar(self.canvas_frm, orient="horizontal", command=double_xview)
        self.hbar.grid(row=2, column=0, sticky="ew", padx=(5, 0), pady=(0, 5))
        self.vbar = ttk.Scrollbar(self.canvas_frm, orient="vertical", command=self.canvas.yview)
        self.vbar.grid(row=1, column=1, sticky="ns", padx=(0, 5), pady=0)

        self.canvas.config(xscrollcommand=double_xscroll, yscrollcommand=self.vbar.set)

        self.canvas.bind("<Control-MouseWheel>", self._on_canvas_zoom)
        self.canvas.bind("<Control-Button-4>", self._on_canvas_zoom_linux_in)
        self.canvas.bind("<Control-Button-5>", self._on_canvas_zoom_linux_out)
        self.canvas.bind("<MouseWheel>", lambda e: self.canvas.yview_scroll(int(-1*(e.delta/120)), "units"))
        self.canvas.bind("<Shift-MouseWheel>", lambda e: self.canvas.xview_scroll(int(-1*(e.delta/120)), "units"))
        self.canvas.bind("<Button-4>", lambda e: self.canvas.yview_scroll(-1, "units"))
        self.canvas.bind("<Button-5>", lambda e: self.canvas.yview_scroll(1, "units"))

        self.canvas_rect_map = {}
        self.canvas_tooltip = None

        hl_bar = ttk.Frame(self.align_tab)
        hl_bar.pack(fill="x", side="top", padx=4, pady=2)
        SelectableLabel(hl_bar, text=self.t("res_hl_label")).pack(side="left")
        ttk.Radiobutton(hl_bar, text=self.t("res_hl_mismatch"), variable=self.highlight_mode_var, value="mismatch", command=self._refresh_alignment_display).pack(side="left", padx=5)
        ttk.Radiobutton(hl_bar, text=self.t("res_hl_match"), variable=self.highlight_mode_var, value="match", command=self._refresh_alignment_display).pack(side="left", padx=5)
        self.copy_top_btn = ttk.Button(hl_bar, text=self.t("res_copy_sbjct"), command=self._copy_sbjct_sequence)
        self.copy_top_btn.pack(side="right", padx=4)

        self.align_text = scrolledtext.ScrolledText(self.align_tab, font=get_monospace_font(), wrap="none")
        self.align_text.pack(fill="both", expand=True, padx=4, pady=4)
        self.align_text.tag_config("black_hl", background="black", foreground="white")
        self.align_text.insert("1.0", f"({self.t('msg_no_hit_selected')})")
        self.align_text.config(state="disabled")

        self.raw_text = scrolledtext.ScrolledText(raw_tab, font=get_monospace_font(), wrap="none")
        self.raw_text.pack(fill="both", expand=True, padx=4, pady=4)
        self.raw_text.config(state="disabled", yscrollcommand=self._on_raw_text_scroll)

        self.primer_text = scrolledtext.ScrolledText(self.primer_tab, font=get_monospace_font(), wrap="word")
        self.primer_text.pack(fill="both", expand=True, padx=4, pady=4)
        self.primer_text.tag_config("title", font=(get_monospace_font()[0], 12, "bold"))
        self.primer_text.tag_config("header", font=(get_monospace_font()[0], 10, "bold"), underline=True)
        self.primer_text.tag_config("pass", foreground="green", font=(get_monospace_font()[0], 10, "bold"))
        self.primer_text.tag_config("warn", foreground="orange", font=(get_monospace_font()[0], 10, "bold"))
        self.primer_text.tag_config("fail", foreground="red", font=(get_monospace_font()[0], 10, "bold"))
        self.primer_text.tag_config("bold", font=(get_monospace_font()[0], 10, "bold"))
        self.primer_text.tag_config("normal", font=get_monospace_font())
        self.primer_text.insert("1.0", f"({self.t('msg_no_hit_selected')})")
        self.primer_text.config(state="disabled")

        btn_frm = ttk.Frame(parent)
        btn_frm.pack(fill="x", padx=8, pady=(0, 8))
        self.btn_export_raw = ttk.Button(btn_frm, text=self.t("res_export_raw"), command=self._export_raw)
        self.btn_export_raw.pack(side="left", padx=4)
        self.btn_export_align = ttk.Button(btn_frm, text=self.t("res_export_align"), command=self._export_alignment)
        self.btn_export_align.pack(side="left", padx=4)
        self.btn_export_csv = ttk.Button(btn_frm, text=self.t("res_export_csv"), command=self._export_csv)
        self.btn_export_csv.pack(side="left", padx=4)
        self.btn_export_fasta = ttk.Button(btn_frm, text=self.t("res_export_fasta"), command=self._export_all_subjects)
        self.btn_export_fasta.pack(side="left", padx=4)
        SelectableLabel(btn_frm, textvariable=self.action_tips_var, foreground="#228B22").pack(side="right", padx=10)

    def _export_all_subjects(self):
        if getattr(self, "is_primer_design_project", False) and getattr(self, "primer_design_results", None):
            path = filedialog.asksaveasfilename(
                title=self.t("primer_export_fasta_btn"),
                defaultextension=".fasta",
                initialfile=f"designed_primers_{datetime.now().strftime('%Y%m%d_%H%M%S')}.fasta",
                filetypes=[("FASTA", "*.fasta"), (self.t("res_col_query"), "*.*")]
            )
            if not path: return
            self._set_working(True, self.t("status_working"))
            try:
                with open(path, "w", encoding="utf-8") as f:
                    for q in self.primer_design_results:
                        q_id = q["query_id"]
                        for p_idx, pair in enumerate(q.get("pairs", [])):
                            f.write(f">Q_{q_id}_Pair_{p_idx+1}_F len={pair['F_len']} tm={pair['F_tm']:.1f} gc={pair['F_gc']:.1f}%\n{pair['F_seq']}\n")
                            f.write(f">Q_{q_id}_Pair_{p_idx+1}_R len={pair['R_len']} tm={pair['R_tm']:.1f} gc={pair['R_gc']:.1f}%\n{pair['R_seq']}\n")
                self.show_info(self.t("run_status_done"), f"{self.t('msg_export_success')}\n{path}")
            except Exception as e:
                self.show_error(self.t("run_status_fail"), self.t("msg_export_csv_fail", err=e))
            finally:
                self._set_working(False)
            return

        if not self.last_parsed:
            self.show_info(self.t("menu_help"), self.t("msg_export_no_res"))
            return
        path = filedialog.asksaveasfilename(
            title=self.t("res_export_fasta"), defaultextension=".fasta",
            initialfile=f"blast_hits_{datetime.now().strftime('%Y%m%d_%H%M%S')}.fasta",
            filetypes=[("FASTA", "*.fasta"), (self.t("res_col_query"), "*.*")]
        )
        if not path: return
        self._set_working(True, self.t("status_working"))
        try:
            with open(path, "w", encoding="utf-8") as f:
                for q in self.last_parsed:
                    for hit in q["hits"]:
                        seq = extract_sbjct_sequence(hit["alignment_text"])
                        if seq:
                            f.write(f">{hit['subject_id']}_hsp{hit.get('hsp_index', 1)} [from_query:{q['query_id']} score:{hit['score_bits']}]\n")
                            for i in range(0, len(seq), 60): f.write(seq[i:i+60] + "\n")
            self.show_info(self.t("run_status_done"), f"{self.t('msg_export_success')}\n{path}")
        except Exception as e:
            self.show_error(self.t("run_status_fail"), self.t("msg_export_csv_fail", err=e))
        finally: self._set_working(False)


    def _sort_column(self, col, reverse):
        if getattr(self, "is_primer_design_project", False):
            cols_map = {
                "#0": self.t("primer_col_tree_query"),
                "identity": self.t("primer_col_tree_tm"),
                "evalue": self.t("primer_col_tree_gc"),
                "score": self.t("primer_col_tree_dimer_off"),
                "length": self.t("primer_col_tree_product")
            }
        else:
            cols_map = {
                "#0": self.t("res_col_query"),
                "identity": self.t("res_col_identity"),
                "evalue": self.t("res_col_evalue"),
                "score": self.t("res_col_score"),
                "length": self.t("res_col_length")
            }
            
        for c, text in cols_map.items():
            if c != col:
                self.result_tree.heading(c, text=text, command=lambda col_name=c: self._sort_column(col_name, False))
        
        # Show the next sort direction in the active column header. / 在当前列标题中显示下一次排序方向。
        arrow = " ▲" if not reverse else " ▼"
        active_text = cols_map.get(col, "") + arrow
        self.result_tree.heading(col, text=active_text, command=lambda: self._sort_column(col, not reverse))

        top_items = self.result_tree.get_children("")
        def natural_sort_key(s):
            return [int(text) if text.isdigit() else text.lower() for text in re.split(r'(\d+)', s)]

        def parse_numeric(val):
            try:
                m = re.findall(r"[-+]?\d*\.\d+|\d+", val)
                if m:
                    return float(m[0])
            except Exception:
                pass
            return val.lower()

        def get_top_val(k):
            return natural_sort_key(self.result_tree.item(k, "text")) if col == "#0" else []
        sorted_top = sorted(top_items, key=get_top_val, reverse=reverse)
        for index, k in enumerate(sorted_top):
            self.result_tree.move(k, "", index)
            genes = self.result_tree.get_children(k)
            if not genes: continue
            
            def get_gene_val(gk):
                if col == "#0": return natural_sort_key(self.result_tree.item(gk, "text"))
                val = self.result_tree.set(gk, col)
                if getattr(self, "is_primer_design_project", False):
                    return parse_numeric(val)
                try:
                    if "/" in val:
                        parts = val.split("(")
                        percentage = float(parts[-1].replace("%", "").replace(")", ""))
                        align_len = float(parts[0].split("/")[-1]) if "/" in parts[0] else 0.0
                        return (percentage, align_len)
                    return float(val.strip())
                except Exception: return val.lower()
                
            sorted_genes = sorted(genes, key=get_gene_val, reverse=reverse)
            for g_index, gk in enumerate(sorted_genes):
                self.result_tree.move(gk, k, g_index)
                hsps = self.result_tree.get_children(gk)
                if not hsps: continue
                def get_hsp_val(hk):
                    if col == "#0": return natural_sort_key(self.result_tree.item(hk, "text"))
                    val = self.result_tree.set(hk, col)
                    if getattr(self, "is_primer_design_project", False):
                        return parse_numeric(val)
                    try:
                        if "/" in val:
                            parts = val.split("(")
                            percentage = float(parts[-1].replace("%", "").replace(")", ""))
                            align_len = float(parts[0].split("/")[-1]) if "/" in parts[0] else 0.0
                            return (percentage, align_len)
                        return float(val.strip())
                    except Exception: return val.lower()
                sorted_hsps = sorted(hsps, key=get_hsp_val, reverse=reverse)
                for h_index, hk in enumerate(sorted_hsps):
                    self.result_tree.move(hk, gk, h_index)

    def _export_csv(self):
        if getattr(self, "is_primer_design_project", False) and getattr(self, "primer_design_results", None):
            path = filedialog.asksaveasfilename(
                title=self.t("primer_export_csv_btn"),
                defaultextension=".csv",
                initialfile=f"primers_summary_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv",
                filetypes=[("CSV", "*.csv"), (self.t("res_col_query"), "*.*")]
            )
            if not path: return
            import csv
            try:
                with open(path, "w", encoding="utf-8-sig", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow([
                        "Query_ID", "Pair_Index", 
                        "Forward_Seq", "Forward_Len", "Forward_Tm", "Forward_GC", "Forward_Start", "Forward_End",
                        "Reverse_Seq", "Reverse_Len", "Reverse_Tm", "Reverse_GC", "Reverse_Start", "Reverse_End",
                        "Product_Len", "Max_Dimer_Consec", "Max_Dimer_Total", "Off_Target_Sites"
                    ])
                    for q in self.primer_design_results:
                        q_id = q["query_id"]
                        for p_idx, pair in enumerate(q.get("pairs", [])):
                            writer.writerow([
                                q_id, p_idx + 1,
                                pair["F_seq"], pair["F_len"], pair["F_tm"], pair["F_gc"], pair["F_start_abs"], pair["F_end_abs"],
                                pair["R_seq"], pair["R_len"], pair["R_tm"], pair["R_gc"], pair["R_start_abs"], pair["R_end_abs"],
                                pair["product_len"], pair["dimer_consec"], pair["dimer_total"], pair["off_target_sites"]
                            ])
                self.show_info(self.t("run_status_done"), f"{self.t('msg_export_success')}\n{path}")
            except Exception as e:
                self.show_error(self.t("run_status_fail"), self.t("msg_export_csv_fail", err=e))
            return

        if not self.last_parsed:
            self.show_info(self.t("menu_help"), self.t("msg_export_no_res"))
            return
        path = filedialog.asksaveasfilename(
            title=self.t("msg_export_csv_title"), defaultextension=".csv",
            initialfile=f"blast_summary_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv",
            filetypes=[("CSV", "*.csv"), (self.t("res_col_query"), "*.*")]
        )
        if not path: return
        import csv
        try:
            with open(path, "w", encoding="utf-8-sig", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["Query_ID", "Subject_ID", "Identity", "E-value", "Bit_Score", "Subject_Length", "Query_Start", "Query_End"])
                for q in self.last_parsed:
                    for hit in q["hits"]:
                        writer.writerow([q["query_id"], hit["subject_id"], hit["identity"], hit["evalue"], hit["score_bits"], hit["length"], hit["q_start"], hit["q_end"]])
            self.show_info(self.t("run_status_done"), f"{self.t('msg_export_success')}\n{path}")
        except Exception as e:
            self.show_error(self.t("run_status_fail"), self.t("msg_export_csv_fail", err=e))

    def _populate_results(self):
        self._last_drawn_graphical_summary = None
        self._last_drawn_primer_pairs_summary = None
        self.result_tree.delete(*self.result_tree.get_children())
        self.hit_map = {}
        self.gene_info_map = {}
        self.hit_to_gene_map = {}
        self.query_info_map = {}
        self._update_primer_tab_visibility()
        self._clear_alignment_ui()
        self.canvas.delete("all")
        self.canvas_rect_map = {}
        
        if getattr(self, "is_primer_design_project", False) and getattr(self, "primer_design_results", None):
            self._populate_primer_design_results()
            return

        # Reset result controls after leaving primer-design result mode. / 离开引物设计结果模式后恢复标准结果控件。
        self.result_tree.heading("#0", text=self.t("res_col_query"))
        self.result_tree.heading("identity", text=self.t("res_col_identity"))
        self.result_tree.heading("evalue", text=self.t("res_col_evalue"))
        self.result_tree.heading("score", text=self.t("res_col_score"))
        self.result_tree.heading("length", text=self.t("res_col_length"))
        
        if hasattr(self, "right_notebook") and hasattr(self, "align_tab"):
            self.right_notebook.tab(self.align_tab, text=self.t("res_tab_align"))
        if hasattr(self, "btn_export_align"):
            self.btn_export_align.config(text=self.t("res_export_align"))
        if hasattr(self, "btn_export_fasta"):
            self.btn_export_fasta.config(text=self.t("res_export_fasta"))
        if hasattr(self, "btn_export_csv"):
            self.btn_export_csv.config(text=self.t("res_export_csv"))
            
        filter_text = self.filter_var.get().lower()

        if not self.last_parsed: return

        from collections import defaultdict

        for q in self.last_parsed:
            q_matches = filter_text in q['query_id'].lower()
            valid_hits = [hit for hit in q["hits"] if q_matches or filter_text in hit['subject_id'].lower()]
            if not valid_hits and not q_matches: continue

            q_iid = self.result_tree.insert("", "end", text=f"{self.t('res_col_query').split(' / ')[0]}: {q['query_id']}", open=False)
            self.query_info_map[q_iid] = q
            if not valid_hits:
                self.result_tree.insert(q_iid, "end", text=f"({self.t('msg_not_found')})")
                continue
            
            # Group HSPs under each subject so the tree mirrors BLAST hierarchy. / 按 subject 汇总 HSP，使结果树结构贴近 BLAST 层级。
            grouped = defaultdict(list)
            for hit in valid_hits:
                grouped[hit["subject_id"]].append(hit)
                
            for sub_id, hits_list in grouped.items():
                best_hit = max(hits_list, key=lambda h: float(h["score_bits"]) if h["score_bits"] else 0.0)
                gene_iid = self.result_tree.insert(
                    q_iid, "end", 
                    text=sub_id, 
                    values=(best_hit["identity"], best_hit["evalue"], best_hit["score_bits"], best_hit["length"]),
                    open=False
                )
                self.gene_info_map[gene_iid] = (q_iid, sub_id, hits_list)
                
                for hit in hits_list:
                    hsp_text = f"HSP {hit.get('hsp_index', 1)}"
                    hit_iid = self.result_tree.insert(
                        gene_iid, "end",
                        text=hsp_text,
                        values=(hit["identity"], hit["evalue"], hit["score_bits"], hit["length"])
                    )
                    self.hit_map[hit_iid] = hit["alignment_text"]
                    self.hit_to_gene_map[hit_iid] = gene_iid
                    hit["_tree_iid"] = hit_iid
                    hit["_gene_iid"] = gene_iid

        # Select the first query so the right-side panels are never blank after loading. / 自动选择第一个 query，避免载入后右侧面板为空。
        children = self.result_tree.get_children()
        if children:
            for root_iid in children:
                self.result_tree.item(root_iid, open=True)
            self.result_tree.selection_set(children[0])
            self._on_select_hit(None)

    def _on_select_hit(self, event):
        sel = self.result_tree.selection()
        if not sel: return
        iid = sel[0]
        
        # Preserve active tab state (Summary/Align/Primer) to prevent jumping tabs
        is_primer_active = False
        if hasattr(self, "right_notebook"):
            try:
                curr = self.right_notebook.select()
                if curr in (str(self.summary_tab), str(self.align_tab), str(self.primer_tab)):
                    is_primer_active = True
            except Exception:
                pass
                
        # Resolve the selected tree node back to its query for primer metric refresh. / 将选中的树节点解析回 query，用于刷新引物指标。
        query_id = None
        hits = []
        if iid in self.query_info_map:
            q = self.query_info_map[iid]
            query_id = q["query_id"]
            hits = q.get("hits", [])
        elif iid in self.gene_info_map:
            q_iid = self.gene_info_map[iid][0]
            if q_iid in self.query_info_map:
                q = self.query_info_map[q_iid]
                query_id = q["query_id"]
                hits = q.get("hits", [])
        elif iid in self.hit_to_gene_map:
            gene_iid = self.hit_to_gene_map[iid]
            if gene_iid in self.gene_info_map:
                q_iid = self.gene_info_map[gene_iid][0]
                if q_iid in self.query_info_map:
                    q = self.query_info_map[q_iid]
                    query_id = q["query_id"]
                    hits = q.get("hits", [])
        elif iid in self.primer_pair_map:
            q_id, idx, pair = self.primer_pair_map[iid]
            if pair.get("__is_f_child") or pair.get("__is_r_child"):
                is_f = pair.get("__is_f_child", False)
                query_id = f"Q_{q_id}_UP_{idx+1}" if is_f else f"Q_{q_id}_DN_{idx+1}"
                hits = pair.get("F_hits" if is_f else "R_hits", [])
            elif "pam" in pair:  # sgRNA child
                query_id = f"Q_{q_id}_SG_{idx+1}"
                if iid in self.query_info_map:
                    hits = self.query_info_map[iid].get("hits", [])
                else:
                    hits = pair.get("hits", [])
            elif "seq" in pair:  # unlimited mode Upstream/Downstream child node
                p_type = "UP" if "UP" in self.query_info_map.get(iid, {}).get("query_id", "") else "DN"
                query_id = f"Q_{q_id}_{p_type}_{idx+1}"
                if iid in self.query_info_map:
                    hits = self.query_info_map[iid].get("hits", [])
                else:
                    hits = pair.get("hits", [])
                    
        if hasattr(self, "primer_text"):
            self._update_primer_tab(query_id, hits)
        
        if getattr(self, "is_primer_design_project", False):
            if iid in self.query_info_map and ("pairs" in self.query_info_map[iid] or "sgrnas" in self.query_info_map[iid] or "forward_primers" in self.query_info_map[iid]):
                if hasattr(self, "right_notebook") and hasattr(self, "align_tab"):
                    self.right_notebook.tab(self.align_tab, text=self.t("primer_tab_details"))
                if hasattr(self, "btn_export_align"):
                    self.btn_export_align.config(text=self.t("primer_export_align_btn"))
                q = self.query_info_map[iid]
                q_id = q["query_id"]
                self.align_text.config(state="normal")
                self.align_text.delete("1.0", "end")
                
                if q.get("is_sgrna"):
                    self.align_text.insert("end", f"=== sgRNA Design Report ({q_id}) ===\n\n", "header")
                    for sg_idx, sg in enumerate(q.get("sgrnas", [])):
                        self.align_text.insert("end", f"sgRNA {sg_idx+1}: {sg['seq']}  PAM: {sg['pam']}  Strand: {sg['strand']}  GC: {sg['gc']:.1f}%  Tm: {sg['tm']:.1f}°C  Off-targets: {sg.get('off_target_sites', 0)}\n")
                elif q.get("is_unlimited"):
                    self.align_text.insert("end", f"=== Single Primers Report ({q_id}) ===\n\n", "header")
                    self.align_text.insert("end", "--- Upstream Primers ---\n", "bold")
                    for f_idx, p in enumerate(q.get("forward_primers", [])):
                        self.align_text.insert("end", f"Upstream {f_idx+1}: {p['seq']}  Len: {p['len']}  Tm: {p['tm']:.1f}°C  GC: {p['gc']:.1f}%  Pos: {p['start']}-{p['end']}  Off-targets: {p.get('off_target_sites', 0)}\n")
                    self.align_text.insert("end", "\n--- Downstream Primers ---\n", "bold")
                    for r_idx, p in enumerate(q.get("reverse_primers", [])):
                        self.align_text.insert("end", f"Downstream {r_idx+1}: {p['seq']}  Len: {p['len']}  Tm: {p['tm']:.1f}°C  GC: {p['gc']:.1f}%  Pos: {p['start']}-{p['end']}  Off-targets: {p.get('off_target_sites', 0)}\n")
                else:
                    self.align_text.insert("end", self.t("primer_designed_pairs_title", q_id=q_id))
                    for p_idx, pair in enumerate(q.get("pairs", [])):
                        self.align_text.insert("end", self.t("primer_detail_pair_num", idx=p_idx+1))
                        self.align_text.insert("end", self.t("primer_detail_forward", seq=pair['F_seq'], len=pair['F_len'], tm=pair['F_tm'], gc=pair['F_gc'], start=pair['F_start_abs'], end=pair['F_end_abs']))
                        self.align_text.insert("end", self.t("primer_detail_reverse", seq=pair['R_seq'], len=pair['R_len'], tm=pair['R_tm'], gc=pair['R_gc'], start=pair['R_start_abs'], end=pair['R_end_abs']))
                        self.align_text.insert("end", self.t("primer_detail_product", len=pair['product_len']))
                        self.align_text.insert("end", self.t("primer_detail_dimer_info", consec=pair['dimer_consec'], f_dimer=pair['F_dimer'], r_dimer=pair['R_dimer'], f_hairpin=pair.get('F_hairpin', 0), r_hairpin=pair.get('R_hairpin', 0)))
                        self.align_text.insert("end", self.t("primer_detail_offtarget", count=pair['off_target_sites']))
                
                self.align_text.config(state="disabled")
                self.current_selected_alignment = self.align_text.get("1.0", "end-1c")
                
                self._draw_primer_pairs_summary(q_id)
                if hasattr(self, "summary_tab") and not is_primer_active:
                    self.summary_tab.master.select(self.summary_tab)
                return
                
            elif iid in self.primer_pair_map:
                if hasattr(self, "right_notebook") and hasattr(self, "align_tab"):
                    self.right_notebook.tab(self.align_tab, text=self.t("primer_tab_details"))
                if hasattr(self, "btn_export_align"):
                    self.btn_export_align.config(text=self.t("primer_export_align_btn"))
                q_id, idx, pair = self.primer_pair_map[iid][0], self.primer_pair_map[iid][1], self.primer_pair_map[iid][2]
                
                self.align_text.config(state="normal")
                self.align_text.delete("1.0", "end")
                
                if "pam" in pair: # sgRNA
                    self.align_text.insert("end", f"=== sgRNA Details (Index: {idx+1}) ===\n\n", "header")
                    self.align_text.insert("end", f"Sequence (5'-3'): {pair['seq']}\n")
                    self.align_text.insert("end", f"PAM Site (3'): {pair['pam']}\n")
                    self.align_text.insert("end", f"Strand: {pair['strand']}\n")
                    self.align_text.insert("end", f"Length: {len(pair['seq'])} bp\n")
                    self.align_text.insert("end", f"GC Content: {pair['gc']:.1f} %\n")
                    self.align_text.insert("end", f"Estimated Tm: {pair['tm']:.1f} °C\n")
                    self.align_text.insert("end", f"Off-target site count: {pair.get('off_target_sites', 0)}\n\n")
                    
                    q_hits = self.query_info_map.get(iid, {}).get("hits", [])
                    align_texts = [h["alignment_text"] for h in q_hits if h.get("alignment_text")]
                    if align_texts:
                        self.align_text.insert("end", "=== Specificity Hit Alignments ===\n\n", "header")
                        self.align_text.insert("end", "\n\n============================================================\n\n".join(align_texts))
                        
                    self.align_text.config(state="disabled")
                    self.current_selected_alignment = self.align_text.get("1.0", "end-1c")
                    
                    self._draw_graphical_summary(iid, highlight_hit_iid="__none__")
                    if hasattr(self, "summary_tab") and not is_primer_active:
                        self.summary_tab.master.select(self.summary_tab)
                    return
                elif "seq" in pair: # Single primer (unlimited mode UP/DN)
                    # Determine direction label based on tree text
                    p_type = "Upstream" if "UP" in self.query_info_map.get(iid, {}).get("query_id", "") else "Downstream"
                    p_label = f"{p_type} Primer {idx+1}"
                    self.align_text.insert("end", f"=== {p_label} Details ===\n\n", "header")
                    self.align_text.insert("end", f"Sequence (5'-3'): {pair['seq']}\n")
                    self.align_text.insert("end", f"Length: {pair['len']} bp\n")
                    self.align_text.insert("end", f"GC Content: {pair['gc']:.1f} %\n")
                    self.align_text.insert("end", f"Tm: {pair['tm']:.1f} °C\n")
                    self.align_text.insert("end", f"Position: {pair.get('start', '?')}-{pair.get('end', '?')}\n")
                    self.align_text.insert("end", f"Off-target site count: {pair.get('off_target_sites', 0)}\n\n")

                    raw_hits = self.query_info_map.get(iid, {}).get("hits", [])
                    if raw_hits:
                        self.align_text.insert("end", f"=== Specificity BLAST Alignments ({len(raw_hits)} hits) ===\n\n", "header")
                        for h_idx, h in enumerate(raw_hits):
                            formatted_hit = format_alignment_hit(h, p_label, pair['len'])
                            self.align_text.insert("end", f"--- Hit {h_idx+1} ---\n{formatted_hit}\n")
                    else:
                        self.align_text.insert("end", "No specificity BLAST hits found.\n")

                    self.align_text.config(state="disabled")
                    self.current_selected_alignment = self.align_text.get("1.0", "end-1c")

                    # Build a dummy query node with q_start/q_end for _draw_graphical_summary
                    dummy_q_id = f"dummy_{q_id}_{idx}_{p_type}"
                    prepared_hits = []
                    for h_idx, h in enumerate(raw_hits):
                        h_copy = dict(h)
                        h_copy["_tree_iid"] = f"{iid}_hit_{h_idx}"
                        h_copy["_gene_iid"] = iid
                        prepared_hits.append(h_copy)

                    self.query_info_map[dummy_q_id] = {
                        "query_id": p_label,
                        "query_length": pair['len'],
                        "hits": prepared_hits
                    }
                    # Store mapping so _on_right_tab_changed can re-draw
                    if not hasattr(self, "_primer_iid_to_dummy_q"):
                        self._primer_iid_to_dummy_q = {}
                    self._primer_iid_to_dummy_q[iid] = dummy_q_id

                    self._draw_graphical_summary(dummy_q_id)
                    if hasattr(self, "summary_tab") and not is_primer_active:
                        self.summary_tab.master.select(self.summary_tab)
                    return
                else: # Standard pair or F/R child node
                    is_f_child = pair.get("__is_f_child", False)
                    is_r_child = pair.get("__is_r_child", False)
                    
                    if is_f_child or is_r_child:
                        label = "Forward Primer (F)" if is_f_child else "Reverse Primer (R)"
                        seq_key = "F_seq" if is_f_child else "R_seq"
                        hits_key = "F_hits" if is_f_child else "R_hits"
                        self.align_text.insert("end", f"=== {label} Details (Pair {idx+1}) ===\n\n", "header")
                        self.align_text.insert("end", f"Sequence (5'-3'): {pair[seq_key]}\n")
                        self.align_text.insert("end", f"Length: {pair['F_len' if is_f_child else 'R_len']} bp\n")
                        self.align_text.insert("end", f"Tm: {pair['F_tm' if is_f_child else 'R_tm']:.1f} °C\n")
                        self.align_text.insert("end", f"GC: {pair['F_gc' if is_f_child else 'R_gc']:.1f} %\n")
                        self.align_text.insert("end", f"Position (abs): {pair['F_start_abs' if is_f_child else 'R_start_abs']} - {pair['F_end_abs' if is_f_child else 'R_end_abs']}\n")
                        self.align_text.insert("end", f"Self-Dimer: {pair['F_dimer' if is_f_child else 'R_dimer']} bp\n")
                        self.align_text.insert("end", f"Hairpin: {pair.get('F_hairpin' if is_f_child else 'R_hairpin', 0)} bp\n")
                        raw_hits = pair.get(hits_key, [])
                        self.align_text.insert("end", f"Specificity hits: {len(raw_hits)}\n")
                        if raw_hits:
                            self.align_text.insert("end", "\n=== Specificity Alignment Details ===\n\n", "header")
                            for h_idx, h in enumerate(raw_hits):
                                formatted_hit = format_alignment_hit(h, f"{label} (Pair {idx+1})", pair['F_len' if is_f_child else 'R_len'])
                                self.align_text.insert("end", f"--- Hit {h_idx+1} ---\n{formatted_hit}\n")
                        self.align_text.config(state="disabled")
                        self.current_selected_alignment = self.align_text.get("1.0", "end-1c")
                        
                        # Prepare dummy query node to draw its blast hits distribution on Canvas
                        dummy_q_id = f"dummy_{q_id}_{idx}_{hits_key}"
                        prepared_hits = []
                        for h_idx, h in enumerate(raw_hits):
                            h_copy = dict(h)
                            h_copy["_tree_iid"] = f"{iid}_hit_{h_idx}"
                            h_copy["_gene_iid"] = iid
                            prepared_hits.append(h_copy)
                        
                        primer_len = pair['F_len' if is_f_child else 'R_len']
                        self.query_info_map[dummy_q_id] = {
                            "query_id": f"{label} (Pair {idx+1})",
                            "query_length": primer_len,
                            "hits": prepared_hits
                        }
                        self._draw_graphical_summary(dummy_q_id)
                        
                        if hasattr(self, "summary_tab") and not is_primer_active:
                            self.summary_tab.master.select(self.summary_tab)
                        return
                    
                    self.align_text.insert("end", self.t("primer_pair_detail_title", idx=idx+1))
                    self.align_text.insert("end", self.t("primer_detail_f_label", seq=pair['F_seq']))
                    self.align_text.insert("end", self.t("primer_detail_f_len", len=pair['F_len']))
                    self.align_text.insert("end", self.t("primer_detail_f_tm", tm=pair['F_tm']))
                    self.align_text.insert("end", self.t("primer_detail_f_gc", gc=pair['F_gc']))
                    self.align_text.insert("end", self.t("primer_detail_f_loc", start=pair['F_start_abs'], end=pair['F_end_abs']))
                    self.align_text.insert("end", self.t("primer_detail_r_label", seq=pair['R_seq']))
                    self.align_text.insert("end", self.t("primer_detail_r_len", len=pair['R_len']))
                    self.align_text.insert("end", self.t("primer_detail_r_tm", tm=pair['R_tm']))
                    self.align_text.insert("end", self.t("primer_detail_r_gc", gc=pair['R_gc']))
                    self.align_text.insert("end", self.t("primer_detail_r_loc", start=pair['R_start_abs'], end=pair['R_end_abs']))
                    self.align_text.insert("end", self.t("primer_detail_product", len=pair['product_len']))
                    self.align_text.insert("end", self.t("primer_detail_dimer_info", consec=pair['dimer_consec'], f_dimer=pair['F_dimer'], r_dimer=pair['R_dimer'], f_hairpin=pair.get('F_hairpin', 0), r_hairpin=pair.get('R_hairpin', 0)))
                    self.align_text.insert("end", self.t("primer_detail_offtarget", count=pair['off_target_sites']))
                    
                    self.align_text.config(state="disabled")
                    self.current_selected_alignment = self.align_text.get("1.0", "end-1c")
                    
                    self._draw_primer_pairs_summary(q_id, highlight_pair_idx=idx)
                    if hasattr(self, "summary_tab") and not is_primer_active:
                        self.summary_tab.master.select(self.summary_tab)
                    return
                
            elif iid in self.query_info_map and "hits" in self.query_info_map[iid]:
                if hasattr(self, "right_notebook") and hasattr(self, "align_tab"):
                    self.right_notebook.tab(self.align_tab, text=self.t("res_tab_align"))
                if hasattr(self, "btn_export_align"):
                    self.btn_export_align.config(text=self.t("res_export_align"))
                q = self.query_info_map[iid]
                q_hits = q.get("hits", [])
                align_texts = [h["alignment_text"] for h in q_hits if h.get("alignment_text")]
                if align_texts:
                    self.current_selected_alignment = "\n\n============================================================\n\n".join(align_texts)
                    self._refresh_alignment_display()
                else:
                    self._clear_alignment_ui()
                # Primer node: draw its specificity hits without forcing a target highlight. / 单条引物节点：绘制特异性命中但不强制高亮靶区。
                self._draw_graphical_summary(iid, highlight_hit_iid="__none__")
                if hasattr(self, "summary_tab") and not is_primer_active:
                    self.summary_tab.master.select(self.summary_tab)
                return

        if iid in self.query_info_map:
            q = self.query_info_map[iid]
            q_hits = q.get("hits", [])
            align_texts = [h["alignment_text"] for h in q_hits if h.get("alignment_text")]
            if align_texts:
                self.current_selected_alignment = "\n\n============================================================\n\n".join(align_texts)
                self._refresh_alignment_display()
            else:
                self._clear_alignment_ui()
            self._draw_graphical_summary(iid)
            if hasattr(self, "summary_tab") and not is_primer_active:
                self.summary_tab.master.select(self.summary_tab)
            return
            
        if iid in self.gene_info_map:
            q_iid, sub_id, hits_list = self.gene_info_map[iid]
            align_texts = [h["alignment_text"] for h in hits_list if h.get("alignment_text")]
            if align_texts:
                self.current_selected_alignment = "\n\n============================================================\n\n".join(align_texts)
                self._refresh_alignment_display()
            else:
                self._clear_alignment_ui()
            self._draw_graphical_summary(q_iid, highlight_gene_iid=iid)
            if hasattr(self, "summary_tab") and not is_primer_active:
                self.summary_tab.master.select(self.summary_tab)
            return
            
        text = self.hit_map.get(iid)
        if text is None:
            self._clear_alignment_ui()
            return
        self.current_selected_alignment = text
        self._refresh_alignment_display()
        
        gene_iid = self.hit_to_gene_map.get(iid)
        if gene_iid:
            q_iid = self.gene_info_map[gene_iid][0]
            if self.result_tree.exists(gene_iid):
                self._draw_graphical_summary(q_iid, highlight_hit_iid=iid)
            else:
                self._draw_graphical_summary(gene_iid, highlight_hit_iid=iid)
            
        if hasattr(self, "summary_tab") and not is_primer_active:
            self.summary_tab.master.select(1)

    def _get_score_color(self, score_bits):
        try: val = float(score_bits)
        except Exception: return "black"
        if val >= 200: return "red"
        if val >= 80:  return "magenta"
        if val >= 50:  return "green"
        if val >= 40:  return "blue"
        return "black"

    def _on_right_tab_changed(self, event):
        nb = event.widget
        if nb.index(nb.select()) == 0:
            sel = self.result_tree.selection()
            if sel:
                iid = sel[0]
                if getattr(self, "is_primer_design_project", False):
                    if iid in self.query_info_map and "pairs" in self.query_info_map[iid]:
                        q = self.query_info_map[iid]
                        self._draw_primer_pairs_summary(q["query_id"])
                    elif iid in self.primer_pair_map:
                        q_id, idx, pair = self.primer_pair_map[iid]
                        # Unlimited mode single primer: re-draw graphical summary from stored dummy id
                        if "seq" in pair and not pair.get("__is_f_child") and not pair.get("__is_r_child"):
                            dummy_q_id = getattr(self, "_primer_iid_to_dummy_q", {}).get(iid)
                            if dummy_q_id and dummy_q_id in self.query_info_map:
                                self._draw_graphical_summary(dummy_q_id)
                            else:
                                # Fallback: reconstruct dummy from query_info_map hits
                                q_info = self.query_info_map.get(iid, {})
                                raw_hits = q_info.get("hits", [])
                                p_type = "Upstream" if "UP" in q_info.get("query_id", "") else "Downstream"
                                rebulit_q_id = f"dummy_{q_id}_{idx}_{p_type}"
                                prepared_hits = []
                                for h_idx, h in enumerate(raw_hits):
                                    h_copy = dict(h)
                                    h_copy["_tree_iid"] = f"{iid}_hit_{h_idx}"
                                    h_copy["_gene_iid"] = iid
                                    prepared_hits.append(h_copy)
                                self.query_info_map[rebulit_q_id] = {
                                    "query_id": f"{p_type} Primer {idx+1}",
                                    "query_length": pair.get('len', 20),
                                    "hits": prepared_hits
                                }
                                self._draw_graphical_summary(rebulit_q_id)
                        elif pair.get("__is_f_child") or pair.get("__is_r_child"):
                            hits_key = "F_hits" if pair.get("__is_f_child") else "R_hits"
                            label = "Forward Primer (F)" if pair.get("__is_f_child") else "Reverse Primer (R)"
                            raw_hits = pair.get(hits_key, [])
                            dummy_q_id = f"dummy_{q_id}_{idx}_{hits_key}"
                            if dummy_q_id not in self.query_info_map:
                                prepared_hits = []
                                for h_idx, h in enumerate(raw_hits):
                                    h_copy = dict(h)
                                    h_copy["_tree_iid"] = f"{iid}_hit_{h_idx}"
                                    h_copy["_gene_iid"] = iid
                                    prepared_hits.append(h_copy)
                                primer_len = pair['F_len' if pair.get("__is_f_child") else 'R_len']
                                self.query_info_map[dummy_q_id] = {
                                    "query_id": f"{label} (Pair {idx+1})",
                                    "query_length": primer_len,
                                    "hits": prepared_hits
                                }
                            self._draw_graphical_summary(dummy_q_id)
                        else:
                            self._draw_primer_pairs_summary(q_id, highlight_pair_idx=idx)
                    elif iid in self.query_info_map and "hits" in self.query_info_map[iid]:
                        self._draw_graphical_summary(iid, highlight_hit_iid="__none__")
                else:
                    curr = iid
                    while True:
                        p = self.result_tree.parent(curr)
                        if not p:
                            break
                        curr = p
                    query_iid = curr
                    
                    if iid in self.gene_info_map:
                        self._draw_graphical_summary(query_iid, highlight_gene_iid=iid)
                    elif iid in self.hit_map:
                        self._draw_graphical_summary(query_iid, highlight_hit_iid=iid)
                    else:
                        self._draw_graphical_summary(query_iid)

    def _draw_graphical_summary(self, query_iid, highlight_gene_iid=None, highlight_hit_iid=None):
        q_data = self.query_info_map.get(query_iid)
        if not q_data or q_data.get("no_hits"):
            self.canvas.delete("all")
            self.header_canvas.delete("all")
            self._last_drawn_graphical_summary = None
            return

        self.update_idletasks()
        base_width = self.canvas.winfo_width() - 40
        if base_width < 100: base_width = 600

        zoom_factor = getattr(self, "canvas_zoom_factor", 1.0)
        cache_key = (query_iid, highlight_gene_iid, highlight_hit_iid, zoom_factor, base_width)
        if getattr(self, "_last_drawn_graphical_summary", None) == cache_key:
            return

        self.canvas.delete("all")
        self.header_canvas.delete("all")
        self.canvas_rect_map = {}
        selected_iid = self.result_tree.selection()[0] if self.result_tree.selection() else None

        # Reset zoom when switching queries so each query starts from a readable scale. / 切换 query 时重置缩放，保证新 query 以可读比例显示。
        if not hasattr(self, "current_drawn_query_iid") or self.current_drawn_query_iid != query_iid:
            self.canvas_zoom_factor = 1.0
            zoom_factor = 1.0
            cache_key = (query_iid, highlight_gene_iid, highlight_hit_iid, zoom_factor, base_width)
        self.current_drawn_query_iid = query_iid

        hits = q_data["hits"]
        q_len = q_data["query_length"]
        if q_len <= 0: return

        width = base_width * zoom_factor
        margin_x, margin_y = 20, 30
        
        # The header canvas stays fixed while the HSP canvas scrolls. / 标题画布固定，HSP 主画布可滚动。
        self.header_canvas.create_text(margin_x, 10, text=f"{self.t('res_col_query').split(' / ')[0]}: {q_data['query_id']} ({self.t('res_col_length')}: {q_len}) (Zoom: {int(zoom_factor*100)}%)", anchor="w", font=("Arial", 9, "bold"))
        self.header_canvas.create_rectangle(margin_x, margin_y, margin_x + width, margin_y + 8, fill="lightgray", outline="gray")
        
        steps = 5
        for i in range(steps + 1):
            x = margin_x + (i * width / steps)
            self.header_canvas.create_line(x, margin_y + 8, x, margin_y + 13)
            self.header_canvas.create_text(x, margin_y + 18, text=str(int(i * q_len / steps)), font=("Arial", 8))

        y_offset, bar_height, spacing = 10, 8, 4
        for hit in hits:
            hit_iid = hit.get("_tree_iid")
            gene_iid = hit.get("_gene_iid")
            if not hit_iid: continue
            
            s, e = hit["q_start"], hit["q_end"]
            if s == 0 and e == 0: continue
            x_start = margin_x + (s / q_len * width)
            x_end = margin_x + (e / q_len * width)
            
            is_highlighted = False
            if highlight_hit_iid and hit_iid == highlight_hit_iid:
                is_highlighted = True
            elif highlight_gene_iid and gene_iid == highlight_gene_iid:
                is_highlighted = True
            elif not highlight_hit_iid and not highlight_gene_iid and selected_iid and (hit_iid == selected_iid or gene_iid == selected_iid):
                if not (hasattr(self, "primer_pair_map") and selected_iid in self.primer_pair_map):
                    is_highlighted = True
            
            if is_highlighted:
                color, outline_color, rect_width = "magenta", "black", 2
            else:
                color = outline_color = self._get_score_color(hit.get("score_bits", hit.get("bitscore", 50.0)))
                rect_width = 1
                
            rect_id = self.canvas.create_rectangle(x_start, y_offset, x_end, y_offset + bar_height, fill=color, outline=outline_color, width=rect_width, activeoutline="cyan", activewidth=2)
            self.canvas_rect_map[rect_id] = hit_iid
            info_text = f"Sbjct: {hit['subject_id']}\nScore: {hit.get('score_bits', hit.get('bitscore', 0.0))}\nE-value: {hit['evalue']}\nRange: {s}-{e}"
            self.canvas.tag_bind(rect_id, "<Enter>", lambda e, txt=info_text: self._show_canvas_tooltip(e, txt))
            self.canvas.tag_bind(rect_id, "<Leave>", lambda e: self._hide_canvas_tooltip())
            y_offset += bar_height + spacing
            
        self.canvas.config(scrollregion=(0, 0, width + 40, y_offset + 20))
        self.header_canvas.config(scrollregion=(0, 0, width + 40, 55))
        self._last_drawn_graphical_summary = cache_key

    def _show_canvas_tooltip(self, event, text):
        self._hide_canvas_tooltip()
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        x, y = cx + 15, cy + 10
        lines = text.split("\n")
        tw, th = max(len(l) for l in lines) * 7, len(lines) * 15
        rect = self.canvas.create_rectangle(x, y, x + tw, y + th, fill="#FFFFE0", outline="black")
        txt = self.canvas.create_text(x + 5, y + 5, text=text, anchor="nw", font=("Arial", 8))
        self.canvas_tooltip = [rect, txt]

    def _hide_canvas_tooltip(self):
        if getattr(self, "canvas_tooltip", None):
            for item in self.canvas_tooltip: self.canvas.delete(item)
            self.canvas_tooltip = None

    def _on_canvas_click(self, event):
        item = self.canvas.find_closest(event.x, event.y)
        if not item: return
        hit_iid = self.canvas_rect_map.get(item[0])
        if hit_iid:
            self.result_tree.selection_set(hit_iid)
            self.result_tree.see(hit_iid)
            self.summary_tab.master.select(1)

    def _on_canvas_zoom(self, event):
        if event.delta > 0:
            self.canvas_zoom_factor = min(self.canvas_zoom_factor * 1.2, 10.0)
        else:
            self.canvas_zoom_factor = max(self.canvas_zoom_factor / 1.2, 0.2)
        self._redraw_current_graphical_summary()

    def _on_canvas_zoom_linux_in(self, event):
        self.canvas_zoom_factor = min(self.canvas_zoom_factor * 1.2, 10.0)
        self._redraw_current_graphical_summary()

    def _on_canvas_zoom_linux_out(self, event):
        self.canvas_zoom_factor = max(self.canvas_zoom_factor / 1.2, 0.2)
        self._redraw_current_graphical_summary()

    def _redraw_current_graphical_summary(self):
        if hasattr(self, "current_drawn_query_iid") and self.current_drawn_query_iid:
            self._draw_graphical_summary(self.current_drawn_query_iid)

    def _update_matrix_state(self, *args):
        if not hasattr(self, "matrix_combo"):
            return
        program = self.program_var.get()
        db_type = getattr(self, "_current_db_type", None)
        query_type = self.query_type_var.get()
        
        disable_matrix = False
        if program == "blastn":
            disable_matrix = True
        elif program == "auto":
            if db_type == "nucl" and query_type == "nucl":
                disable_matrix = True
            elif db_type == "nucl" and query_type == "auto":
                content = self._get_query_content()
                if content:
                    guessed_qtype = detect_sequence_type(content, is_file=False)
                    if guessed_qtype == "nucl":
                        disable_matrix = True
                        
        if disable_matrix:
            self.matrix_combo.config(state="disabled")
        else:
            self.matrix_combo.config(state="readonly")

    def _set_raw_text_content(self, text):
        self._raw_lines = text.splitlines(keepends=True) if text else []
        self._loaded_lines_count = 0
        self.raw_text.config(state="normal")
        self.raw_text.delete("1.0", "end")
        self.raw_text.config(state="disabled")
        self._load_next_raw_lines(chunk_size=1000)

    def _load_next_raw_lines(self, chunk_size=1000):
        if getattr(self, "_loading_raw", False):
            return
        if self._loaded_lines_count >= len(self._raw_lines):
            return
        self._loading_raw = True
        try:
            start = self._loaded_lines_count
            end = min(start + chunk_size, len(self._raw_lines))
            chunk = "".join(self._raw_lines[start:end])
            self.raw_text.config(state="normal")
            self.raw_text.insert("end", chunk)
            self.raw_text.config(state="disabled")
            self._loaded_lines_count = end
        finally:
            self._loading_raw = False

    def _on_raw_text_scroll(self, first, last):
        if hasattr(self.raw_text, "vbar") and self.raw_text.vbar.winfo_exists():
            self.raw_text.vbar.set(first, last)
        try:
            bottom_fraction = float(last)
            if bottom_fraction >= 0.90:
                self._load_next_raw_lines()
        except Exception:
            pass

    def _refresh_alignment_display(self):
        if not self.current_selected_alignment: return
        self.align_text.config(state="normal")
        self.align_text.delete("1.0", "end")
        self.align_text.insert("1.0", self.current_selected_alignment)
        mode = self.highlight_mode_var.get()
        lines = self.current_selected_alignment.splitlines()
        
        for idx, line in enumerate(lines):
            if line.strip().startswith("Query") and idx + 2 < len(lines):
                mid_line, sbj_line = lines[idx + 1], lines[idx + 2]
                if "Sbjct" in sbj_line:
                    q_match = re.search(r"Query\s+\d+\s+", line)
                    s_match = re.search(r"Sbjct\s+\d+\s+", sbj_line)
                    if q_match and s_match:
                        start_idx = q_match.end()
                        content_len = min([len(line) - start_idx, len(mid_line) - start_idx, len(sbj_line) - start_idx])
                        for i in range(content_len):
                            current_pos = start_idx + i
                            is_match = (mid_line[current_pos] != " ")
                            should_highlight = (mode == "mismatch" and not is_match) or (mode == "match" and is_match)
                            if should_highlight:
                                self.align_text.tag_add("black_hl", f"{idx + 1}.{current_pos}", f"{idx + 1}.{current_pos + 1}")
                                self.align_text.tag_add("black_hl", f"{idx + 3}.{current_pos}", f"{idx + 3}.{current_pos + 1}")
        self.align_text.config(state="disabled")

    def _copy_sbjct_sequence(self):
        if not self.current_selected_alignment:
            self.show_info(self.t("menu_help"), self.t("msg_no_hit_selected"))
            return
        cleaned_sequence = extract_sbjct_sequence(self.current_selected_alignment)
        if not cleaned_sequence:
            messagebox.showwarning(self.t("run_status_fail"), self.t("msg_copy_warn"))
            return
        self.clipboard_clear()
        self.clipboard_append(cleaned_sequence)
        self.update()
        self.action_tips_var.set(self.t("msg_copy_success"))
        self.after(3500, lambda: self.action_tips_var.set(""))

    def _export_raw(self):
        if not self.last_raw_output:
            self.show_info(self.t("menu_help"), self.t("msg_export_no_res"))
            return
        path = filedialog.asksaveasfilename(
            title=self.t("msg_export_raw_title"), defaultextension=".txt",
            initialfile=f"blast_raw_result_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt",
            filetypes=[("Text", "*.txt"), (self.t("res_col_query"), "*.*")]
        )
        if path:
            with open(path, "w", encoding="utf-8") as fh: fh.write(self.last_raw_output)
            self.show_info(self.t("run_status_done"), f"{self.t('msg_export_success')}\n{path}")

    def _update_primer_tab_visibility(self):
        if not hasattr(self, "right_notebook") or not hasattr(self, "primer_tab"):
            return
        
        show_primer = False
        
        if getattr(self, "is_primer_design_project", False):
            show_primer = True
        elif self.short_seq_mode_var.get():
            show_primer = True
            if self.last_parsed:
                for q in self.last_parsed:
                    if q.get("query_length", 0) > 100:
                        show_primer = False
                        break
                    
        is_visible = str(self.primer_tab) in self.right_notebook.tabs()
        if show_primer:
            if not is_visible:
                self.right_notebook.add(self.primer_tab, text=self.t("res_tab_primer"))
        else:
            if is_visible:
                try:
                    current_tab_str = self.right_notebook.select()
                    if current_tab_str == str(self.primer_tab):
                        self.right_notebook.select(self.summary_tab)
                except Exception:
                    pass
                self.right_notebook.forget(self.primer_tab)

    def _import_raw(self):
        path = filedialog.askopenfilename(
            title=self.t("res_import_raw"),
            filetypes=[("Text", "*.txt;*.out;*.blast"), (self.t("res_col_query"), "*.*")]
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8", errors="ignore") as f:
                output = f.read()
            if not output or "Query=" not in output:
                self.show_error(self.t("run_status_fail"), self.t("msg_invalid_blast_fmt"))
                return
            
            self.is_primer_design_project = False
            self.primer_design_results = None
            self.last_raw_output = output
            self.last_parsed = parse_blast_text(output)
            self._populate_results()
            
            self._set_raw_text_content(output)
            self.notebook.select(self.tab_result)
            
            # Keep the visible tab consistent with primer-mode availability. / 根据引物模式可见性保持当前标签页一致。
            has_primer = hasattr(self, "primer_tab") and str(self.primer_tab) in self.right_notebook.tabs()
            if self.short_seq_mode_var.get() and has_primer:
                self.right_notebook.select(self.primer_tab)
            else:
                self.right_notebook.select(self.summary_tab)
                
            self.show_info(self.t("run_status_done"), self.t("msg_import_success_res"))
        except Exception as e:
            self.show_error(self.t("run_status_fail"), self.t("msg_load_raw_fail", err=e))

    def _export_alignment(self):
        if not self.current_selected_alignment:
            self.show_info(self.t("menu_help"), self.t("msg_no_hit_selected"))
            return
        
        is_primer_detail = False
        if hasattr(self, "btn_export_align"):
            is_primer_detail = (self.btn_export_align["text"] == self.t("primer_export_align_btn"))
            
        initial_file = "primer_detail.txt" if is_primer_detail else "alignment_detail.txt"
        title_text = self.t("primer_export_align_btn") if is_primer_detail else self.t("msg_export_align_title")
        
        path = filedialog.asksaveasfilename(
            title=title_text, defaultextension=".txt",
            initialfile=initial_file,
            filetypes=[("Text", "*.txt"), (self.t("res_col_query"), "*.*")]
        )
        if path:
            with open(path, "w", encoding="utf-8") as fh: fh.write(self.current_selected_alignment)
            self.show_info(self.t("run_status_done"), f"{self.t('msg_export_success')}\n{path}")

    def _ensure_query_seqs(self):
        if not getattr(self, "current_query_seqs", None):
            self.current_query_seqs = {}
        content = self._get_query_content()
        if content:
            if not content.startswith(">"):
                content = ">query\n" + content
            try:
                parsed = parse_fasta(content, is_file=False)
                for rec in parsed:
                    seq_id = rec[0]
                    seq_val = rec[2]
                    existing_val = self.current_query_seqs.get(seq_id, "")
                    if seq_val and (not existing_val):
                        self.current_query_seqs[seq_id] = seq_val
            except Exception:
                pass

    def _update_primer_tab(self, query_id, hits):
        self._ensure_query_seqs()
        
        self.primer_text.config(state="normal")
        self.primer_text.delete("1.0", "end")
        
        if not query_id:
            self.primer_text.insert("end", self.t("msg_no_hit_selected") + "\n")
            self.primer_text.config(state="disabled")
            return
            
        seq = ""
        if getattr(self, "is_primer_design_project", False):
            sel = self.result_tree.selection()
            if sel:
                node_iid = sel[0]
                if node_iid in self.primer_pair_map:
                    _, _, pair = self.primer_pair_map[node_iid]
                    if "seq" in pair:
                        seq = pair["seq"]
                    elif pair.get("__is_f_child"):
                        seq = pair.get("F_seq", "")
                    elif pair.get("__is_r_child"):
                        seq = pair.get("R_seq", "")
                    else:
                        seq = pair.get("F_seq", "")
        if not seq:
            seq = self.current_query_seqs.get(query_id, "")
        if not seq:
            self.primer_text.insert("end", f"{self.t('primer_no_seq')}\n", "warn")
            self.primer_text.config(state="disabled")
            return
            
        clean_seq = re.sub(r"[^ACGTUNacgtunUu]", "", seq)
        nucl_chars = set("ACGTUNU")
        nucl_count = sum(1 for c in clean_seq.upper() if c in nucl_chars)
        is_nucleotide = (nucl_count / len(clean_seq)) >= 0.85 if clean_seq else False
        
        if not is_nucleotide:
            self.primer_text.insert("end", f"{self.t('primer_not_nucl')}\n\n", "fail")
            self.primer_text.insert("end", f"Sequence: {seq}\n")
            self.primer_text.config(state="disabled")
            return
            
        if not self.short_seq_mode_var.get():
            self.primer_text.insert("end", f"[{self.t('primer_not_short_mode')}]\n\n", "warn")
            
        metrics = calculate_primer_metrics(seq)
        gc_val = metrics["gc"]
        tm_val = metrics["tm"]
        gc_3end = metrics["gc_3end"]
        dimer_consec = metrics["dimer_consec"]
        
        if 40.0 <= gc_val <= 60.0:
            gc_status = "pass"
            gc_desc = self.t("primer_gc_pass")
        elif 30.0 <= gc_val <= 70.0:
            gc_status = "warn"
            gc_desc = self.t("primer_gc_warn")
        else:
            gc_status = "fail"
            gc_desc = self.t("primer_gc_fail")
            
        if 50.0 <= tm_val <= 65.0:
            tm_status = "pass"
            tm_desc = self.t("primer_tm_pass")
        elif 45.0 <= tm_val <= 70.0:
            tm_status = "warn"
            tm_desc = self.t("primer_tm_warn")
        else:
            tm_status = "fail"
            tm_desc = self.t("primer_tm_fail")
            
        if 1 <= gc_3end <= 3:
            gc_3end_status = "pass"
            gc_3end_desc = self.t("primer_3gc_pass")
        elif gc_3end == 0 or gc_3end == 4:
            gc_3end_status = "warn"
            gc_3end_desc = self.t("primer_3gc_warn")
        else:
            gc_3end_status = "fail"
            gc_3end_desc = self.t("primer_3gc_fail")
            
        if dimer_consec <= 3:
            dimer_status = "pass"
            dimer_desc = self.t("primer_dimer_pass")
        elif dimer_consec == 4:
            dimer_status = "warn"
            dimer_desc = self.t("primer_dimer_warn")
        else:
            dimer_status = "fail"
            dimer_desc = self.t("primer_dimer_fail")
            
        sig_subjects = set()
        sig_hsps_count = 0
        high_risk_details = []
        mod_risk_details = []
        
        high_risk_threshold = 8
        if getattr(self, "is_primer_design_project", False):
            sel = self.result_tree.selection()
            if sel:
                node_iid = sel[0]
                if node_iid in self.primer_pair_map:
                    q_id, _, _ = self.primer_pair_map[node_iid]
                    q_iid = f"Query_{q_id}"
                    high_risk_threshold = self.query_info_map.get(q_iid, {}).get("high_risk_threshold", 8)
        else:
            try:
                high_risk_threshold = int(self.high_risk_threshold_var.get())
            except Exception:
                high_risk_threshold = 8
        
        for idx, h in enumerate(hits):
            subject_id = h["subject_id"]
            sbj_start = extract_sbjct_start(h.get("alignment_text", ""))
            location_str = f"{subject_id} (Pos:{sbj_start})" if sbj_start else subject_id
            
            ident_str = h.get("identity", "")
            match_count = 0
            align_len = 0
            ident_pct = 0.0
            m = re.match(r"(\d+)/(\d+)\s*\((\d+(?:\.\d+)?)\%\)", ident_str)
            if m:
                match_count = int(m.group(1))
                align_len = int(m.group(2))
                ident_pct = float(m.group(3))
            else:
                align_len = abs(h.get("q_end", 0) - h.get("q_start", 0)) + 1
                match_count = align_len
                ident_pct = 100.0
            
            try:
                e_val_str = h.get("evalue", "10").strip()
                if e_val_str.startswith("e"): e_val_str = "1" + e_val_str
                e_val = float(e_val_str)
            except ValueError:
                e_val = 10.0
                
            q_end = h.get("q_end", 0)
            query_length = metrics["length"]
            three_end_aligned = (q_end >= query_length - 2)
            
            if idx > 0:
                q_end = h.get("q_end", 0)
                q_start = h.get("q_start", 0)
                max_q = max(q_start, q_end)
                k = query_length - max_q if query_length >= max_q else 0
                
                errors = max(0, align_len - match_count)
                threshold_high = high_risk_threshold + 2 * k + 3 * errors
                threshold_mod = max(8, high_risk_threshold - 2) + 2 * k + 3 * errors
                
                if align_len >= threshold_high and e_val <= 10.0:
                    detail = self.t("primer_spec_high_detail", subject_id=location_str, align_len=align_len, ident_pct=ident_pct)
                    high_risk_details.append(detail)
                    sig_subjects.add(location_str)
                    sig_hsps_count += 1
                elif align_len >= threshold_mod and e_val <= 10.0:
                    detail = self.t("primer_spec_mod_detail", subject_id=location_str, align_len=align_len, ident_pct=ident_pct)
                    mod_risk_details.append(detail)
                    sig_subjects.add(location_str)
                    sig_hsps_count += 1
            else:
                if e_val <= 1.0 or ident_pct >= 75.0:
                    sig_subjects.add(location_str)
                    sig_hsps_count += 1
                    
        num_targets = len(sig_subjects)
        if not hits:
            spec_status = "fail"
            spec_desc = self.t("primer_spec_none")
        elif high_risk_details:
            spec_status = "fail"
            spec_desc = self.t("primer_spec_high_risk", details=", ".join(high_risk_details))
        elif mod_risk_details:
            spec_status = "warn"
            spec_desc = self.t("primer_spec_mod_risk", details=", ".join(mod_risk_details))
        else:
            spec_status = "pass"
            if sig_hsps_count > 1:
                spec_status = "warn"
                spec_desc = self.t("primer_spec_multi")
            else:
                spec_desc = self.t("primer_spec_single")
            
        statuses = [gc_status, tm_status, gc_3end_status, dimer_status, spec_status]
        if "fail" in statuses:
            verdict = "fail"
            verdict_text = self.t("primer_verdict_fail")
        elif "warn" in statuses:
            verdict = "warn"
            verdict_text = self.t("primer_verdict_warn")
        else:
            verdict = "pass"
            verdict_text = self.t("primer_verdict_ok")
            
        self.primer_text.insert("end", f"=== {self.t('res_tab_primer')} Report ===\n", "title")
        self.primer_text.insert("end", f"Query Primer ID: {query_id}\n", "bold")
        self.primer_text.insert("end", f"Sequence (5'-3'): {metrics['seq']}\n", "normal")
        self.primer_text.insert("end", f"Length: {metrics['length']} bp\n\n", "normal")
        
        self.primer_text.insert("end", "--- Primer Design Metrics ---\n", "header")
        
        self.primer_text.insert("end", f"{self.t('primer_gc')} {gc_val:.1f} %  -> ")
        self.primer_text.insert("end", f"{gc_desc}\n", gc_status)
        
        self.primer_text.insert("end", f"{self.t('primer_tm')} {tm_val:.1f} °C  -> ")
        self.primer_text.insert("end", f"{tm_desc}\n", tm_status)
        
        self.primer_text.insert("end", f"{self.t('primer_3gc')} {gc_3end} / 5 bp  -> ")
        self.primer_text.insert("end", f"{gc_3end_desc}\n", gc_3end_status)
        
        self.primer_text.insert("end", f"{self.t('primer_dimer')} {dimer_consec} bp (max complement: {metrics['dimer_total']} bp)  -> ")
        self.primer_text.insert("end", f"{dimer_desc}\n\n", dimer_status)
        
        self.primer_text.insert("end", "--- Specificity & BLAST Check ---\n", "header")
        self.primer_text.insert("end", f"{self.t('primer_spec')} ")
        self.primer_text.insert("end", f"{spec_desc}\n", spec_status)
        if sig_subjects:
            self.primer_text.insert("end", f"Matched Targets: {', '.join(sorted(sig_subjects))}\n\n", "normal")
        else:
            self.primer_text.insert("end", "\n", "normal")
            
        self.primer_text.insert("end", f"=====================================\n", "normal")
        self.primer_text.insert("end", f"{self.t('primer_verdict')} ", "bold")
        self.primer_text.insert("end", f" {verdict_text} \n", verdict)
        self.primer_text.insert("end", f"=====================================\n", "normal")
        
        reasons = []
        if verdict == "fail":
            if gc_status == "fail":
                reasons.append(self.t("reason_gc_fail"))
            if tm_status == "fail":
                reasons.append(self.t("reason_tm_fail"))
            if gc_3end_status == "fail":
                reasons.append(self.t("reason_3gc_fail"))
            if dimer_status == "fail":
                reasons.append(self.t("reason_dimer_fail"))
            if spec_status == "fail":
                if num_targets == 0:
                    reasons.append(self.t("reason_spec_none"))
                else:
                    reasons.append(self.t("reason_spec_offtarget"))
        elif verdict == "warn":
            if gc_status == "warn":
                reasons.append(self.t("reason_gc_warn"))
            if tm_status == "warn":
                reasons.append(self.t("reason_tm_warn"))
            if gc_3end_status == "warn":
                reasons.append(self.t("reason_3gc_warn"))
            if dimer_status == "warn":
                reasons.append(self.t("reason_dimer_warn"))
            if spec_status == "warn":
                reasons.append(self.t("reason_spec_multilocus"))
        else:
            reasons.append(self.t("reason_excellent_metrics"))
            reasons.append(self.t("reason_excellent_spec"))
            
        self.primer_text.insert("end", "\n".join(reasons) + "\n", "normal")
        self.primer_text.config(state="disabled")

    def _on_primer_design_clicked(self):
        # Primer design needs a nucleotide database only when locus mapping is requested. / 只有需要定位时，引物设计才依赖核酸数据库。
        db_prefix = getattr(self, "_current_db_prefix", None)
        if not db_prefix:
            self.show_error(self.t("run_status_fail"), self.t("msg_select_db"))
            return
            
        issues = []
        if getattr(self, "_current_db_type", None) == "prot":
            issues.append(self.t("msg_warn_db_prot"))
        if self.program_var.get() not in ["blastn", "auto"]:
            issues.append(self.t("msg_warn_prog_not_blastn", prog=self.program_var.get()))
            
        if issues:
            def apply_rec():
                self.program_var.set("blastn")
                if getattr(self, "_current_db_type", None) == "prot":
                    self.show_error(self.t("run_status_fail"), self.t("msg_select_nucl_db"))
                    return
                self._start_primer_design_flow()
                
            def continue_current():
                if getattr(self, "_current_db_type", None) == "prot":
                    self.show_error(self.t("run_status_fail"), self.t("msg_select_nucl_db"))
                    return
                self._start_primer_design_flow()
                
            PrimerParamWarningDialog(self, issues, apply_rec, continue_current)
        else:
            self._start_primer_design_flow()

    def _start_primer_design_flow(self):
        db_prefix = getattr(self, "_current_db_prefix", None)
        
        content = self._get_query_content()
        if not content:
            self.show_error(self.t("run_status_fail"), self.t("msg_enter_query"))
            return

        # Name-only queries are resolved before primer-design mapping starts. / 进入引物定位前先解析仅含名称的 query。
        try:
            resolved_db_prefix, resolved_gene_name, resolved_content = resolve_name_only_query(content, db_prefix)
            if resolved_gene_name is not None:
                content = resolved_content
            else:
                if not db_prefix:
                    self.show_error(self.t("run_status_fail"), self.t("msg_select_db"))
                    return
                if not content.startswith(">"):
                    content = ">query\n" + content
        except DatabaseResolutionError as e:
            self.show_error(self.t("run_status_fail"), self.t(e.key, **e.kwargs))
            return

        if not self._validate_fasta_content(content):
            self.show_error(self.t("msg_invalid_seq"), self.t("msg_invalid_seq"))
            return
            
        try:
            parsed_queries = parse_fasta(content, is_file=False)
            self.current_query_seqs = {rec[0]: rec[2] for rec in parsed_queries}
        except Exception as e:
            self.show_error(self.t("run_status_fail"), f"Failed to parse FASTA: {e}")
            return
            
        parsed = []
        for q_id, seq in self.current_query_seqs.items():
            parsed.append({
                "query_id": q_id,
                "query_length": len(seq),
                "no_hits": True,
                "hits": []
            })
            
        PrimerDesignDialog(self, parsed)

    def _populate_primer_design_results(self):
        self.result_tree.delete(*self.result_tree.get_children())
        self.query_info_map = {}
        self.gene_info_map = {}
        self.hit_map = {}
        self.hit_to_gene_map = {}
        self.primer_pair_map = {}
        self._primer_iid_to_dummy_q = {}  # Reset dummy-query cache for unlimited mode
        
        # Switch the shared result tree into primer-design mode. / 将共享结果树切换到引物设计结果模式。
        self.result_tree.heading("#0", text=self.t("primer_col_tree_query"))
        self.result_tree.heading("identity", text=self.t("primer_col_tree_tm"))
        self.result_tree.heading("evalue", text=self.t("primer_col_tree_gc"))
        self.result_tree.heading("score", text=self.t("primer_col_tree_dimer_off"))
        self.result_tree.heading("length", text=self.t("primer_col_tree_product"))
        
        if hasattr(self, "right_notebook") and hasattr(self, "align_tab"):
            self.right_notebook.tab(self.align_tab, text=self.t("primer_tab_details"))
        if hasattr(self, "btn_export_align"):
            self.btn_export_align.config(text=self.t("primer_export_align_btn"))
        if hasattr(self, "btn_export_fasta"):
            self.btn_export_fasta.config(text=self.t("primer_export_fasta_btn"))
        if hasattr(self, "btn_export_csv"):
            self.btn_export_csv.config(text=self.t("primer_export_csv_btn"))
        
        for q in self.primer_design_results:
            q_id = q["query_id"]
            q_iid = self.result_tree.insert("", "end", text=f"Query: {q_id}", open=False)
            self.query_info_map[q_iid] = q
            
            if q.get("is_sgrna"):
                sgrnas = q.get("sgrnas", [])
                for sg_idx, sg in enumerate(sgrnas):
                    val_tm = f"{sg['tm']:.1f}°C"
                    val_gc = f"{sg['gc']:.1f}%"
                    val_pam = f"{sg['pam']} (Strand: {sg['strand']})"
                    val_len = f"{sg['end'] - sg['start']} bp"
                    
                    sg_text = f"sgRNA {sg_idx+1}: 5'-{sg['seq']}-3'"
                    sg_iid = self.result_tree.insert(
                        q_iid, "end",
                        text=sg_text,
                        values=(val_tm, val_gc, val_pam, val_len),
                        open=False
                    )
                    self.primer_pair_map[sg_iid] = (q_id, sg_idx, sg)
                    
                    self.query_info_map[sg_iid] = {
                        "query_id": f"Q_{q_id}_SG_{sg_idx+1}",
                        "query_length": len(sg["seq"]),
                        "hits": sg.get("hits", []),
                        "no_hits": len(sg.get("hits", [])) == 0
                    }
                    for h in sg.get("hits", []):
                        h["_tree_iid"] = sg_iid
                        h["_gene_iid"] = sg_iid

            elif q.get("is_unlimited"):
                up_iid = self.result_tree.insert(q_iid, "end", text="Upstream Primers (上游引物)", open=True)
                dn_iid = self.result_tree.insert(q_iid, "end", text="Downstream Primers (下游引物)", open=True)
                
                for f_idx, p in enumerate(q.get("forward_primers", [])):
                    val_tm = f"{p['tm']:.1f}°C"
                    val_gc = f"{p['gc']:.1f}%"
                    val_off = f"Off-targets: {p.get('off_target_sites', 0)}"
                    val_len = f"{p['len']} bp"
                    p_text = f"Upstream {f_idx+1}: 5'-{p['seq']}-3'"
                    p_iid = self.result_tree.insert(
                        up_iid, "end",
                        text=p_text,
                        values=(val_tm, val_gc, val_off, val_len),
                        open=False
                    )
                    self.primer_pair_map[p_iid] = (q_id, f_idx, p)
                    self.query_info_map[p_iid] = {
                        "query_id": f"Q_{q_id}_UP_{f_idx+1}",
                        "query_length": p["len"],
                        "hits": p.get("hits", []),
                        "no_hits": len(p.get("hits", [])) == 0
                    }
                    for h in p.get("hits", []):
                        h["_tree_iid"] = p_iid
                        h["_gene_iid"] = p_iid
                        
                for r_idx, p in enumerate(q.get("reverse_primers", [])):
                    val_tm = f"{p['tm']:.1f}°C"
                    val_gc = f"{p['gc']:.1f}%"
                    val_off = f"Off-targets: {p.get('off_target_sites', 0)}"
                    val_len = f"{p['len']} bp"
                    p_text = f"Downstream {r_idx+1}: 5'-{p['seq']}-3'"
                    p_iid = self.result_tree.insert(
                        dn_iid, "end",
                        text=p_text,
                        values=(val_tm, val_gc, val_off, val_len),
                        open=False
                    )
                    self.primer_pair_map[p_iid] = (q_id, r_idx, p)
                    self.query_info_map[p_iid] = {
                        "query_id": f"Q_{q_id}_DN_{r_idx+1}",
                        "query_length": p["len"],
                        "hits": p.get("hits", []),
                        "no_hits": len(p.get("hits", [])) == 0
                    }
                    for h in p.get("hits", []):
                        h["_tree_iid"] = p_iid
                        h["_gene_iid"] = p_iid

            else:
                pairs = q.get("pairs", [])
                for p_idx, pair in enumerate(pairs):
                    val_tm = f"{pair['F_tm']:.1f} / {pair['R_tm']:.1f}°C"
                    val_gc = f"{pair['F_gc']:.1f} / {pair['R_gc']:.1f}%"
                    val_off = self.t("primer_tree_val_off", consec=pair['dimer_consec'], off=pair['off_target_sites'])
                    val_len = f"{pair['product_len']} bp"
                    
                    pair_text = self.t("primer_tree_pair_text", idx=p_idx+1, consec=pair['dimer_consec'])
                    
                    pair_iid = self.result_tree.insert(
                        q_iid, "end",
                        text=pair_text,
                        values=(val_tm, val_gc, val_off, val_len),
                        open=False
                    )
                    self.primer_pair_map[pair_iid] = (q_id, p_idx, pair)
                    
                    f_text = self.t("primer_tree_f_text")
                    r_text = self.t("primer_tree_r_text")
                    
                    f_iid = self.result_tree.insert(
                        pair_iid, "end",
                        text=f_text,
                        values=(
                            f"Tm: {pair['F_tm']:.1f}°C",
                            f"GC: {pair['F_gc']:.1f}%",
                            self.t("primer_tree_dimer_loc", dimer=pair['F_dimer'], start=pair['F_start_abs'], end=pair['F_end_abs']),
                            f"{pair['F_len']} bp"
                        )
                    )
                    r_iid = self.result_tree.insert(
                        pair_iid, "end",
                        text=r_text,
                        values=(
                            f"Tm: {pair['R_tm']:.1f}°C",
                            f"GC: {pair['R_gc']:.1f}%",
                            self.t("primer_tree_dimer_loc", dimer=pair['R_dimer'], start=pair['R_start_abs'], end=pair['R_end_abs']),
                            f"{pair['R_len']} bp"
                        )
                    )
                    
                    self.primer_pair_map[f_iid] = (q_id, p_idx, {"__is_f_child": True, "pair_idx": p_idx, **pair})
                    self.primer_pair_map[r_iid] = (q_id, p_idx, {"__is_r_child": True, "pair_idx": p_idx, **pair})
                    
                    self.query_info_map[f_iid] = {
                        "query_id": f"Q_{q_id}_P_{p_idx+1}_F",
                        "query_length": pair["F_len"],
                        "hits": pair.get("F_hits", []),
                        "no_hits": len(pair.get("F_hits", [])) == 0
                    }
                    self.query_info_map[r_iid] = {
                        "query_id": f"Q_{q_id}_P_{p_idx+1}_R",
                        "query_length": pair["R_len"],
                        "hits": pair.get("R_hits", []),
                        "no_hits": len(pair.get("R_hits", [])) == 0
                    }
                    
                    for h in pair.get("F_hits", []):
                        h["_tree_iid"] = f_iid
                        h["_gene_iid"] = f_iid
                    for h in pair.get("R_hits", []):
                        h["_tree_iid"] = r_iid
                        h["_gene_iid"] = r_iid

        children = self.result_tree.get_children()
        if children:
            for root_iid in children:
                self.result_tree.item(root_iid, open=True)
            self.result_tree.selection_set(children[0])
            self._on_select_hit(None)

    def _draw_primer_pairs_summary(self, q_id, highlight_pair_idx=None):
        q_data = None
        for q in getattr(self, "primer_design_results", []):
            if q["query_id"] == q_id:
                q_data = q
                break
        if not q_data:
            self.canvas.delete("all")
            self.header_canvas.delete("all")
            self._last_drawn_primer_pairs_summary = None
            return

        self.update_idletasks()
        base_width = self.canvas.winfo_width() - 40
        if base_width < 100: base_width = 600

        cache_key = (q_id, highlight_pair_idx, base_width)
        if getattr(self, "_last_drawn_primer_pairs_summary", None) == cache_key:
            return

        self.canvas.delete("all")
        self.header_canvas.delete("all")
        self.canvas_rect_map = {}
            
        def parse_abs_coord_string(val):
            if isinstance(val, (int, float)):
                return int(val)
            if isinstance(val, str):
                if ":" in val:
                    try:
                        return int(val.split(":")[-1])
                    except ValueError:
                        pass
                try:
                    return int(val)
                except ValueError:
                    pass
            return 0

        start_extract = q_data.get("start_extract", 1)
        end_extract = q_data.get("end_extract", 100)
        target_start = q_data.get("target_start_abs", start_extract)
        target_end = q_data.get("target_end_abs", end_extract)
        subject_id = q_data.get("target_subject_id", "unknown")
        strand = q_data.get("strand", "+")

        start_val = parse_abs_coord_string(start_extract)
        end_val = parse_abs_coord_string(end_extract)
        
        template_len = q_data.get("template_len")
        if template_len is None:
            template_len = max(1, abs(end_val - start_val) + 1)
            
        target_start_rel = q_data.get("target_start_rel")
        target_end_rel = q_data.get("target_end_rel")
        if target_start_rel is None or target_end_rel is None:
            ts_abs = parse_abs_coord_string(target_start)
            te_abs = parse_abs_coord_string(target_end)
            if strand == "+":
                target_start_rel = ts_abs - start_val
                target_end_rel = te_abs - start_val
            else:
                target_start_rel = start_val - te_abs
                target_end_rel = start_val - ts_abs
                
        if template_len <= 0: return
        
        self.update_idletasks()
        base_width = self.canvas.winfo_width() - 40
        if base_width < 100: base_width = 700
        
        zoom_factor = getattr(self, "canvas_zoom_factor", 1.0)
        width = base_width * zoom_factor
        margin_x, margin_y = 20, 30
        
        self.header_canvas.create_text(
            margin_x, 10,
            text=self.t("primer_design_summary", q_id=q_id, subject_id=subject_id, start=target_start_rel, end=target_end_rel),
            anchor="w", font=("Arial", 9, "bold")
        )
        self.header_canvas.create_rectangle(margin_x, margin_y, margin_x + width, margin_y + 8, fill="lightgray", outline="gray")
        
        if target_start_rel is not None and target_end_rel is not None:
            x_target_s = margin_x + (target_start_rel / template_len * width)
            x_target_e = margin_x + (target_end_rel / template_len * width)
            self.header_canvas.create_rectangle(x_target_s, margin_y, x_target_e, margin_y + 8, fill="#a0c4ff", outline="#1d3557")
            
        steps = 5
        for i in range(steps + 1):
            x = margin_x + (i * width / steps)
            self.header_canvas.create_line(x, margin_y + 8, x, margin_y + 13)
            ruler_val = int(i * template_len / steps)
            self.header_canvas.create_text(x, margin_y + 18, text=str(ruler_val), font=("Arial", 8))
            
        y_offset, bar_height, spacing = 20, 15, 45
        
        if q_data.get("is_sgrna"):
            sgrnas = q_data.get("sgrnas", [])
            for idx, sg in enumerate(sgrnas):
                y = y_offset + idx * spacing
                is_highlighted = (highlight_pair_idx is not None and idx == highlight_pair_idx)
                color = "#e63946" if is_highlighted else "#457b9d"
                thickness = 2 if is_highlighted else 1
                font_weight = "bold" if is_highlighted else "normal"
                
                s_rel = sg["start"]
                e_rel = sg["end"]
                x_start = margin_x + (s_rel / template_len * width)
                x_end = margin_x + (e_rel / template_len * width)
                
                tag = f"pair_elem_{idx}"
                arrow_dir = "last" if sg["strand"] == "+" else "first"
                
                line_id = self.canvas.create_line(x_start, y + bar_height/2, x_end, y + bar_height/2, fill=color, width=thickness+2, arrow=arrow_dir, arrowshape=(8, 10, 3), tags=tag)
                txt_id = self.canvas.create_text(x_start, y - 5, text=f"sgRNA {idx+1} ({sg['strand']}) {s_rel}-{e_rel}", anchor="w", fill=color, font=("Arial", 8, font_weight), tags=tag)
                
                sg_tooltip = (
                    f"sgRNA {idx+1}:\n"
                    f"Sequence: 5'-{sg['seq']}-3'\n"
                    f"PAM Site (3'): {sg['pam']}\n"
                    f"Strand: {sg['strand']}\n"
                    f"GC: {sg['gc']:.1f}%, Tm: {sg['tm']:.1f}°C\n"
                    f"Off-target sites: {sg.get('off_target_sites', 0)}"
                )
                self.canvas.tag_bind(tag, "<Enter>", lambda e, txt=sg_tooltip: self._show_canvas_tooltip(e, txt))
                self.canvas.tag_bind(tag, "<Leave>", lambda e: self._hide_canvas_tooltip())
                
                sg_iid = None
                for iid, val in self.primer_pair_map.items():
                    if val[0] == q_id and val[1] == idx:
                        sg_iid = iid
                        break
                if sg_iid:
                    self.canvas_rect_map[line_id] = sg_iid
                    self.canvas_rect_map[txt_id] = sg_iid
                    
            total_h = y_offset + len(sgrnas) * spacing + 30
            self.canvas.config(scrollregion=(0, 0, width + 40, total_h))
            self._last_drawn_primer_pairs_summary = cache_key
            return

        if q_data.get("is_unlimited"):
            for_primers = q_data.get("forward_primers", [])
            rev_primers = q_data.get("reverse_primers", [])
            all_primers = []
            for idx, p in enumerate(for_primers):
                all_primers.append(("UP", idx, p))
            for idx, p in enumerate(rev_primers):
                all_primers.append(("DN", idx, p))
                
            for idx, (p_type, p_idx, p) in enumerate(all_primers):
                y = y_offset + idx * spacing
                is_highlighted = (highlight_pair_idx is not None and idx == highlight_pair_idx)
                color = "#e63946" if is_highlighted else ("#457b9d" if p_type == "UP" else "#2a9d8f")
                thickness = 2 if is_highlighted else 1
                font_weight = "bold" if is_highlighted else "normal"
                
                s_rel = p["start"]
                e_rel = p["end"]
                x_start = margin_x + (s_rel / template_len * width)
                x_end = margin_x + (e_rel / template_len * width)
                
                tag = f"pair_elem_{idx}"
                arrow_dir = "last" if p_type == "UP" else "first"
                
                line_id = self.canvas.create_line(x_start, y + bar_height/2, x_end, y + bar_height/2, fill=color, width=thickness+2, arrow=arrow_dir, arrowshape=(8, 10, 3), tags=tag)
                txt_id = self.canvas.create_text(x_start, y - 5, text=f"{'Upstream' if p_type == 'UP' else 'Downstream'} {p_idx+1} {s_rel}-{e_rel}", anchor="w", fill=color, font=("Arial", 8, font_weight), tags=tag)
                
                p_tooltip = (
                    f"{'Upstream' if p_type == 'UP' else 'Downstream'} Primer {p_idx+1}:\n"
                    f"Sequence: 5'-{p['seq']}-3'\n"
                    f"Length: {p['len']} bp\n"
                    f"GC: {p['gc']:.1f}%, Tm: {p['tm']:.1f}°C\n"
                    f"Off-target sites: {p.get('off_target_sites', 0)}"
                )
                self.canvas.tag_bind(tag, "<Enter>", lambda e, txt=p_tooltip: self._show_canvas_tooltip(e, txt))
                self.canvas.tag_bind(tag, "<Leave>", lambda e: self._hide_canvas_tooltip())
                
                p_iid = None
                for iid, val in self.primer_pair_map.items():
                    if val[0] == q_id and val[2].get("seq") == p["seq"]:
                        p_iid = iid
                        break
                if p_iid:
                    self.canvas_rect_map[line_id] = p_iid
                    self.canvas_rect_map[txt_id] = p_iid
                    
            total_h = y_offset + len(all_primers) * spacing + 30
            self.canvas.config(scrollregion=(0, 0, width + 40, total_h))
            self._last_drawn_primer_pairs_summary = cache_key
            return

        pairs = q_data.get("pairs", [])
        
        for p_idx, pair in enumerate(pairs):
            y = y_offset + p_idx * spacing
            is_highlighted = (highlight_pair_idx is not None and p_idx == highlight_pair_idx)
            color = "#e63946" if is_highlighted else "#457b9d"
            thickness = 2 if is_highlighted else 1
            font_weight = "bold" if is_highlighted else "normal"
            
            fs, fe = pair["F_start_abs"], pair["F_end_abs"]
            rs, re_ = pair["R_start_abs"], pair["R_end_abs"]
            
            fs_rel = pair.get("F_start")
            fe_rel = pair.get("F_end", 1) - 1
            rs_rel = pair.get("R_start")
            re_rel = pair.get("R_end", 1) - 1
            
            if fs_rel is None or fe_rel is None or rs_rel is None or re_rel is None:
                fs_abs = parse_abs_coord_string(fs)
                fe_abs = parse_abs_coord_string(fe)
                rs_abs = parse_abs_coord_string(rs)
                re_abs = parse_abs_coord_string(re_)
                if strand == "+":
                    fs_rel = fs_abs - start_val
                    fe_rel = fe_abs - start_val
                    rs_rel = rs_abs - start_val
                    re_rel = re_abs - start_val
                else:
                    fs_rel = start_val - fs_abs
                    fe_rel = start_val - fe_abs
                    rs_rel = start_val - rs_abs
                    re_rel = start_val - re_abs
            
            x_fs = margin_x + (fs_rel / template_len * width)
            x_fe = margin_x + (fe_rel / template_len * width)
            x_rs = margin_x + (rs_rel / template_len * width)
            x_re = margin_x + (re_rel / template_len * width)
            
            pair_tag = f"pair_elem_{p_idx}"
            
            if strand == "+":
                conn_id = self.canvas.create_line(x_fe, y + bar_height/2, x_rs, y + bar_height/2, dash=(2, 2), fill="gray", tags=pair_tag)
                f_line_id = self.canvas.create_line(x_fs, y + bar_height/2, x_fe, y + bar_height/2, fill=color, width=thickness+1, arrow="last", arrowshape=(8, 10, 3), tags=pair_tag)
                f_txt_id = self.canvas.create_text(x_fs, y - 5, text=f"F ({fs_rel}-{fe_rel})", anchor="w", fill=color, font=("Arial", 8, font_weight), tags=pair_tag)
                
                r_line_id = self.canvas.create_line(x_re, y + bar_height/2, x_rs, y + bar_height/2, fill=color, width=thickness+1, arrow="last", arrowshape=(8, 10, 3), tags=pair_tag)
                r_txt_id = self.canvas.create_text(x_re, y - 5, text=f"R ({rs_rel}-{re_rel})", anchor="e", fill=color, font=("Arial", 8, font_weight), tags=pair_tag)
                mid_x = (x_fe + x_rs) / 2
            else:
                conn_id = self.canvas.create_line(x_fs, y + bar_height/2, x_re, y + bar_height/2, dash=(2, 2), fill="gray", tags=pair_tag)
                f_line_id = self.canvas.create_line(x_fe, y + bar_height/2, x_fs, y + bar_height/2, fill=color, width=thickness+1, arrow="last", arrowshape=(8, 10, 3), tags=pair_tag)
                f_txt_id = self.canvas.create_text(x_fe, y - 5, text=f"F ({fs_rel}-{fe_rel})", anchor="e", fill=color, font=("Arial", 8, font_weight), tags=pair_tag)
                
                r_line_id = self.canvas.create_line(x_rs, y + bar_height/2, x_re, y + bar_height/2, fill=color, width=thickness+1, arrow="last", arrowshape=(8, 10, 3), tags=pair_tag)
                r_txt_id = self.canvas.create_text(x_rs, y - 5, text=f"R ({rs_rel}-{re_rel})", anchor="w", fill=color, font=("Arial", 8, font_weight), tags=pair_tag)
                mid_x = (x_fs + x_re) / 2
            mid_rect_id = self.canvas.create_rectangle(mid_x - 30, y, mid_x + 30, y + bar_height, fill="white", outline="lightgray", tags=pair_tag)
            mid_text_id = self.canvas.create_text(mid_x, y + bar_height/2, text=f"Pair {p_idx+1}\n{pair['product_len']} bp", fill="black", font=("Arial", 8, font_weight), justify="center", tags=pair_tag)
            
            pair_iid = None
            for iid, val in self.primer_pair_map.items():
                if val[0] == q_id and val[1] == p_idx:
                    pair_iid = iid
                    break
            if pair_iid:
                self.canvas_rect_map[conn_id] = pair_iid
                self.canvas_rect_map[f_line_id] = pair_iid
                self.canvas_rect_map[f_txt_id] = pair_iid
                self.canvas_rect_map[r_line_id] = pair_iid
                self.canvas_rect_map[r_txt_id] = pair_iid
                self.canvas_rect_map[mid_rect_id] = pair_iid
                self.canvas_rect_map[mid_text_id] = pair_iid
                
            pair_tooltip = (
                f"Pair {p_idx+1}:\n"
                f"Forward: 5'-{pair['F_seq']}-3' ({pair['F_len']} bp)\n"
                f"  Tm: {pair['F_tm']:.1f}°C, GC: {pair['F_gc']:.1f}%, Pos: {fs}-{fe}\n"
                f"Reverse: 5'-{pair['R_seq']}-3' ({pair['R_len']} bp)\n"
                f"  Tm: {pair['R_tm']:.1f}°C, GC: {pair['R_gc']:.1f}%, Pos: {re_}-{rs}\n"
                f"Product Size: {pair['product_len']} bp\n"
                f"Max Dimer Match: {pair.get('dimer_consec', 0)} bp\n"
                f"Off-target PCR sites: {pair.get('off_target_sites', 0)}"
            )
            
            self.canvas.tag_bind(pair_tag, "<Enter>", lambda e, txt=pair_tooltip: self._show_canvas_tooltip(e, txt))
            self.canvas.tag_bind(pair_tag, "<Leave>", lambda e: self._hide_canvas_tooltip())
            
        total_h = y_offset + len(pairs) * spacing + 30
        self.canvas.config(scrollregion=(0, 0, width + 40, total_h))
        self._last_drawn_primer_pairs_summary = cache_key


def extract_sbjct_range(alignment_text):
    if not alignment_text:
        return None
    coords = []
    for line in alignment_text.splitlines():
        if line.strip().startswith("Sbjct"):
            parts = line.split()
            if len(parts) >= 4:
                try:
                    coords.append(int(parts[1]))
                    coords.append(int(parts[3]))
                except ValueError:
                    pass
    if not coords:
        return None
    return coords[0], coords[-1]


def get_db_sequence(db_prefix, subject_id, start=None, end=None):
    subject_id = subject_id.lstrip(">").strip()
    cmd = ["blastdbcmd", "-db", db_prefix, "-entry", subject_id]
    should_rev = False
    if start is not None and end is not None:
        s, e = int(start), int(end)
        if s > e:
            s, e = e, s
            should_rev = True
        cmd.extend(["-range", f"{s}-{e}"])
        
    code, out, err = run_command(cmd, timeout=30)
    if code != 0:
        logger.error(f"Failed to run blastdbcmd: {err or out}")
        if "-range" in cmd:
            logger.info("Attempting to fetch full sequence as fallback...")
            cmd = ["blastdbcmd", "-db", db_prefix, "-entry", subject_id]
            code, out, err = run_command(cmd, timeout=30)
            if code != 0:
                return ""
        else:
            return ""
            
    lines = out.strip().split("\n")
    seq_lines = [l.strip() for l in lines if l and not l.startswith(">")]
    seq = "".join(seq_lines).upper()
    
    if start is not None and end is not None and "-range" not in cmd:
        s, e = int(start), int(end)
        if s > e:
            sub_seq = seq[e-1:s]
            mapping = str.maketrans("ATGCN", "TACGN")
            sub_seq = sub_seq.translate(mapping)[::-1]
            return sub_seq
        else:
            return seq[s-1:e]
            
    if should_rev:
        mapping = str.maketrans("ATGCN", "TACGN")
        seq = seq.translate(mapping)[::-1]
        
    return seq


_db_entries_cache = {}

def _parse_blastdb_entry_lines(*texts):
    """Extract usable entry IDs even when blastdbcmd writes them to stderr. / 即使 blastdbcmd 将条目写入 stderr，也提取可用 entry ID。"""
    entries = []
    seen = set()
    skip_prefixes = (
        "error:",
        "warning:",
        "blast database error",
        "command timeout",
        "executing external command",
    )
    for text in texts:
        for raw_line in (text or "").splitlines():
            line = raw_line.strip()
            if not line:
                continue
            lower = line.lower()
            if lower.startswith(skip_prefixes) or "[blast" in lower:
                continue
            if any(ch.isspace() for ch in line):
                continue
            if line not in seen:
                entries.append(line)
                seen.add(line)
    return entries


def get_db_entry_list(db_prefix):
    global _db_entries_cache
    if db_prefix in _db_entries_cache:
        return _db_entries_cache[db_prefix]
    
    # Resolve blastdbcmd once so WSL/Windows path handling stays consistent. / 统一解析 blastdbcmd，保持 WSL/Windows 路径处理一致。
    exe = "blastdbcmd"
    resolved_exe = shutil.which(exe)
    if not resolved_exe and sys.platform != "win32":
        resolved_exe = shutil.which(exe + ".exe")
    cmd_name = resolved_exe if resolved_exe else exe
    
    last_code, last_out, last_err = 0, "", ""
    for outfmt in ("%a", "%i"):
        cmd = [cmd_name, "-db", db_prefix, "-entry", "all", "-outfmt", outfmt]
        code, out, err = run_command(cmd, timeout=180)
        last_code, last_out, last_err = code, out, err
        entries = _parse_blastdb_entry_lines(out, err)
        if entries:
            if code != 0:
                logger.warning(
                    f"blastdbcmd returned code {code} while listing entries for {db_prefix}, "
                    f"but {len(entries)} entries were parsed from output."
                )
            _db_entries_cache[db_prefix] = entries
            return entries
        if code == 0:
            break
    
    logger.error(f"Failed to list entries for database {db_prefix}: {last_err or last_out}")
    return []

def find_subject_index(entries, subject_id):
    try:
        return entries.index(subject_id)
    except ValueError:
        pass
    
    # Match both raw and cleaned identifiers because BLAST may add lcl| prefixes. / 同时匹配原始和清洗后的 ID，因为 BLAST 可能添加 lcl| 前缀。
    sub_clean = subject_id.split("|")[-1]
    for idx, entry in enumerate(entries):
        entry_clean = entry.split("|")[-1]
        if entry_clean == sub_clean or entry == sub_clean or entry_clean == subject_id:
            return idx
            
    for idx, entry in enumerate(entries):
        if subject_id in entry or entry in subject_id:
            return idx
            
    return -1

def resolve_db_entry_name(db_prefix, query_name):
    query_name = query_name.lstrip(">").strip()
    entries = get_db_entry_list(db_prefix)
    if not entries:
        return query_name
    
    # Normalize both query and database identifiers before fuzzy matching. / 模糊匹配前先规范化 query 与数据库 ID。
    q_clean = query_name.split("|")[-1].strip()
    
    if query_name in entries:
        return query_name
    if q_clean in entries:
        return q_clean
        
    for entry in entries:
        e_clean = entry.split("|")[-1].strip()
        if e_clean == q_clean or e_clean == query_name:
            return entry
            
    for entry in entries:
        if q_clean.lower() in entry.lower() or entry.lower() in q_clean.lower():
            return entry
            
    return query_name

class DatabaseResolutionError(ValueError):
    def __init__(self, key, **kwargs):
        self.key = key
        self.kwargs = kwargs
        super().__init__(key)

def find_db_prefix_by_name(db_name):
    if not db_name:
        return None
    records = load_db_records()
    for prefix, _ in records:
        base = os.path.basename(prefix)
        if base.lower() == db_name.lower():
            return prefix
    for prefix, _ in records:
        base = os.path.basename(prefix)
        if db_name.lower() in base.lower():
            return prefix
    for prefix, _ in records:
        if db_name.lower() in prefix.lower():
            return prefix
    return None

def resolve_name_only_query(content, default_db_prefix):
    """
    Parses a name-only query, resolves the database and gene name, 
    retrieves the sequence, and returns a tuple:
    (resolved_db_prefix, resolved_gene_name, reconstructed_content)
    
    If the query is not a name-only query, returns (default_db_prefix, None, content).
    Raises DatabaseResolutionError if lookup or database resolution fails.
    """
    lines = [l.strip() for l in content.split("\n") if l.strip()]
    if not lines or not lines[0].startswith(">"):
        return default_db_prefix, None, content
        
    subsequent_non_comment = [l for l in lines[1:] if not l.startswith(">") and not l.startswith("#") and not l.startswith(";")]
    if len(subsequent_non_comment) > 0:
        return default_db_prefix, None, content
        
    name_line = lines[0][1:].strip()
    
    # Options use a compact FASTA header syntax, e.g. gene,range=1-200,database=mydb. / 选项使用紧凑 FASTA 标题语法，例如 gene,range=1-200,database=mydb。
    parts = name_line.split(",")
    gene_name = parts[0].strip()
    options = {}
    for part in parts[1:]:
        part = part.strip()
        if "=" in part:
            k, v = part.split("=", 1)
            options[k.strip().lower()] = v.strip()
        else:
            if not options:
                gene_name += "," + part

    db_prefix = default_db_prefix
    db_specified = options.get("database")
    if db_specified:
        resolved_prefix = find_db_prefix_by_name(db_specified)
        if not resolved_prefix:
            raise DatabaseResolutionError("msg_db_not_found", db=db_specified)
        db_prefix = resolved_prefix

    if not db_prefix:
        raise DatabaseResolutionError("msg_no_db_selected")

    range_start = None
    range_end = None
    range_str = options.get("range")
    if range_str and "-" in range_str:
        r_parts = range_str.split("-")
        if len(r_parts) == 2:
            left_val = r_parts[0].strip()
            right_val = r_parts[1].strip()
            
            if left_val == "*":
                range_start = "*"
            else:
                try:
                    range_start = int(left_val)
                except ValueError:
                    range_start = None
            
            if right_val == "*":
                range_end = "*"
            else:
                try:
                    range_end = int(right_val)
                except ValueError:
                    range_end = None

    resolved_gene_name = resolve_db_entry_name(db_prefix, gene_name)
    
    # Wildcards need the full sequence length before slicing. / 通配符需要先获取完整序列长度再切片。
    gene_len = 0
    if range_start == "*" or range_end == "*":
        full_seq = get_db_sequence(db_prefix, resolved_gene_name)
        gene_len = len(full_seq) if full_seq else 0
        
    if range_start == "*":
        range_start = 1
    if range_end == "*":
        range_end = gene_len if gene_len > 0 else 1

    retrieved_seq = get_db_sequence(db_prefix, resolved_gene_name, range_start, range_end)
    if not retrieved_seq:
        raise DatabaseResolutionError("msg_gene_not_found", gene=gene_name, db=os.path.basename(db_prefix))

    if range_start is not None and range_end is not None:
        reconstructed_content = f">{gene_name},range={range_start}-{range_end}\n{retrieved_seq}\n"
    else:
        reconstructed_content = f">{gene_name}\n{retrieved_seq}\n"
        
    return db_prefix, resolved_gene_name, reconstructed_content

def map_template_index_to_absolute(index, segments):
    """Map 0-based template indexes back to 1-based subject coordinates. / 将 0-based 模板索引映射回 1-based subject 坐标。"""
    accum_len = 0
    for seg in segments:
        seg_len = seg["length"]
        if accum_len <= index < accum_len + seg_len:
            offset = index - accum_len
            sub_id = seg["subject_id"]
            if seg["strand"] == "+":
                abs_coord = seg["start_coord"] + offset
            else:
                abs_coord = seg["end_coord"] - offset
            return sub_id, abs_coord
        accum_len += seg_len
    if segments:
        last = segments[-1]
        return last["subject_id"], last["end_coord"] if last["strand"] == "+" else last["start_coord"]
    return "", 0

def format_absolute_coord(sub_id, abs_coord, main_subject_id):
    if sub_id == main_subject_id:
        return abs_coord
    else:
        return f"{sub_id}:{abs_coord}"

def prepare_primer_template_context(db_prefix, subject_id, sbjct_start, sbjct_end, query_seq, q_start_pos, q_end_pos, flank_len):
    """Build a primer template from the selected HSP and in-subject flanks only. / 仅用所选 HSP 及同一 subject 内侧翼构建引物模板。"""
    sbjct_min = min(sbjct_start, sbjct_end)
    sbjct_max = max(sbjct_start, sbjct_end)
    hsp_len = sbjct_max - sbjct_min + 1
    main_strand = "+" if sbjct_start <= sbjct_end else "-"

    main_seq = get_db_sequence(db_prefix, subject_id)
    if not main_seq:
        return None
    subject_length = len(main_seq)
    # Do not extend across subjects: flank_len is strictly upstream/downstream inside this subject. / 不跨 subject 延伸：flank_len 严格限制在当前 subject 上下游。
    extract_start = max(1, sbjct_min - max(0, flank_len))
    extract_end = min(subject_length, sbjct_max + max(0, flank_len))
    if extract_start > extract_end:
        return None

    if main_strand == "+":
        template_seq = get_db_sequence(db_prefix, subject_id, extract_start, extract_end)
        target_start = sbjct_min - extract_start
        segment_start, segment_end = extract_start, extract_end
    else:
        template_seq = get_db_sequence(db_prefix, subject_id, extract_end, extract_start)
        target_start = extract_end - sbjct_max
        segment_start, segment_end = extract_start, extract_end
    if not template_seq:
        return None
    target_end = target_start + hsp_len - 1

    main_segment = {
        "subject_id": subject_id,
        "start_coord": segment_start,
        "end_coord": segment_end,
        "strand": main_strand,
        "length": len(template_seq),
        "sequence": template_seq,
    }
    all_segments = [main_segment]
    sub_start_ext, start_ext_abs = map_template_index_to_absolute(0, all_segments)
    sub_end_ext, end_ext_abs = map_template_index_to_absolute(len(template_seq) - 1, all_segments)
    query_length = hsp_len

    return {
        "template_seq": template_seq,
        "target_start": target_start,
        "target_end": target_end,
        "all_segments": all_segments,
        "start_extract": format_absolute_coord(sub_start_ext, start_ext_abs, subject_id),
        "end_extract": format_absolute_coord(sub_end_ext, end_ext_abs, subject_id),
        "strand": main_strand,
        "query_length": query_length,
        "q_start_pos": 1,
        "q_end_pos": hsp_len,
    }


def prepare_sequence_primer_context(query_id, query_seq):
    """Use the input query itself as the design template when no mapping BLAST is run. / 未运行定位 BLAST 时，直接用输入 query 作为设计模板。"""
    template_seq = clean_dna_seq(query_seq).replace("U", "T")
    if not template_seq:
        return None
    seq_len = len(template_seq)
    segment = {
        "subject_id": query_id,
        "start_coord": 1,
        "end_coord": seq_len,
        "strand": "+",
        "length": seq_len,
        "sequence": template_seq,
    }
    return {
        "template_seq": template_seq,
        "target_start": 0,
        "target_end": seq_len - 1,
        "all_segments": [segment],
        "start_extract": 1,
        "end_extract": seq_len,
        "strand": "+",
        "query_length": seq_len,
        "q_start_pos": 1,
        "q_end_pos": seq_len,
    }


def check_primer_binding(hit):
    try:
        aln_len = int(hit["length"])
    except Exception:
        return False
    
    ident_pct = 100.0
    if "identity" in hit:
        m = re.search(r"\((\d+)%\)", hit["identity"])
        if m:
            ident_pct = float(m.group(1))
            
    if aln_len >= 12 and ident_pct >= 70.0:
        return True
    return False


def count_off_target_amplifications(pair_idx, hits_F, hits_R, target_subject_id, target_start, target_end, max_product_limit=4000):
    products = []
    from collections import defaultdict
    f_groups = defaultdict(list)
    r_groups = defaultdict(list)
    
    for h in hits_F:
        if check_primer_binding(h):
            f_groups[h["subject_id"]].append(h)
    for h in hits_R:
        if check_primer_binding(h):
            r_groups[h["subject_id"]].append(h)
            
    all_subjects = set(f_groups.keys()).union(r_groups.keys())
    
    for sub_id in all_subjects:
        f_hits = f_groups[sub_id]
        r_hits = r_groups[sub_id]
        if not f_hits or not r_hits:
            continue
            
        f_processed = []
        for fh in f_hits:
            f_range = extract_sbjct_range(fh["alignment_text"])
            if f_range:
                fs, fe = f_range
                f_processed.append({
                    "strand": "+" if fs <= fe else "-",
                    "min": min(fs, fe),
                    "max": max(fs, fe)
                })
                
        r_processed = []
        for rh in r_hits:
            r_range = extract_sbjct_range(rh["alignment_text"])
            if r_range:
                rs, re_ = r_range
                r_processed.append({
                    "strand": "+" if rs <= re_ else "-",
                    "min": min(rs, re_),
                    "max": max(rs, re_)
                })
                
        for f_item in f_processed:
            f_strand = f_item["strand"]
            f_min = f_item["min"]
            f_max = f_item["max"]
            
            for r_item in r_processed:
                r_strand = r_item["strand"]
                r_min = r_item["min"]
                r_max = r_item["max"]
                
                if f_strand == r_strand:
                    continue
                    
                if f_strand == "+" and r_strand == "-":
                    if f_min < r_max:
                        p_len = r_max - f_min + 1
                        if 50 <= p_len <= max_product_limit:
                            is_target = False
                            if sub_id == target_subject_id:
                                if not (r_max < target_start or f_min > target_end):
                                    is_target = True
                            products.append({
                                "subject_id": sub_id,
                                "start": f_min,
                                "end": r_max,
                                "length": p_len,
                                "is_target": is_target
                            })
                            
                elif f_strand == "-" and r_strand == "+":
                    if r_min < f_max:
                        p_len = f_max - r_min + 1
                        if 50 <= p_len <= max_product_limit:
                            is_target = False
                            if sub_id == target_subject_id:
                                if not (f_max < target_start or r_min > target_end):
                                    is_target = True
                            products.append({
                                "subject_id": sub_id,
                                "start": r_min,
                                "end": f_max,
                                "length": p_len,
                                "is_target": is_target
                            })
                            
    return products


class PrimerParamWarningDialog(tk.Toplevel):
    def __init__(self, parent, issues, on_apply_rec, on_continue):
        super().__init__(parent)
        self.title(parent.t("primer_warn_title"))
        self.geometry("520x320")
        self.resizable(False, False)
        self.transient(parent)
        self.grab_set()
        
        main_frm = ttk.Frame(self, padding=20)
        main_frm.pack(fill="both", expand=True)
        
        body_frm = ttk.Frame(main_frm)
        body_frm.pack(fill="both", expand=True)
        pack_dialog_icon(body_frm, "warning")
        text_frm = ttk.Frame(body_frm)
        text_frm.pack(side="left", fill="both", expand=True)

        lbl_title = ttk.Label(text_frm, text=parent.t("primer_warn_title"), font=("TkDefaultFont", 12, "bold"), foreground="#b83232")
        lbl_title.pack(anchor="w", pady=(0, 10))
        
        issues_text = "\n".join([f"• {issue}" for issue in issues])
        msg_text = parent.t("primer_warn_msg", issues=issues_text)
        
        lbl_msg = ttk.Label(text_frm, text=msg_text, justify="left", wrap=430)
        lbl_msg.pack(anchor="w", fill="both", expand=True, pady=(0, 20))
        
        btn_frm = ttk.Frame(main_frm)
        btn_frm.pack(fill="x", side="bottom")
        
        def handle_apply():
            self.destroy()
            on_apply_rec()
            
        def handle_continue():
            self.destroy()
            on_continue()
            
        btn_apply = ttk.Button(btn_frm, text=parent.t("primer_warn_apply_rec"), command=handle_apply)
        btn_apply.pack(side="left", padx=5)
        
        btn_cont = ttk.Button(btn_frm, text=parent.t("primer_warn_continue"), command=handle_continue)
        btn_cont.pack(side="left", padx=5)
        
        btn_cancel = ttk.Button(btn_frm, text=parent.t("primer_warn_cancel"), command=self.destroy)
        btn_cancel.pack(side="right", padx=5)
        center_window_on_parent(self, parent)


# Relative primer-range formatting helpers. / 引物相对范围格式化辅助函数。
def format_rel_val(val, is_reverse, seq_len, is_limit=False):
    if not is_reverse:
        if val < 0:
            return f"*{abs(val)}"
        if val == 0 and is_limit:
            return "*0"
        return str(val)
    else:
        if val > seq_len:
            return f"*{val - seq_len}"
        if val == seq_len and is_limit:
            return "*0"
        return str(val)

def parse_rel_val(s, is_reverse, seq_len, flank_len):
    s = s.strip()
    if not s:
        raise ValueError("Empty value")
    if s.startswith("*"):
        val = int(s[1:].strip())
        if not is_reverse:
            return -val
        else:
            return seq_len + val
    else:
        val = int(s)
        if not is_reverse:
            return val
        else:
            if val < 0:
                raise ValueError("Reverse range values cannot be negative")
            return val

def map_query_rel_to_template(q_pos, q_start, query_length, target_start, T_len):
    q_start_template = target_start - (q_start - 1)
    t_idx = q_start_template + q_pos
    if t_idx < 0:
        t_idx = 0
    if t_idx > T_len:
        t_idx = T_len
    return t_idx

# Double-thumb range slider for primer design windows. / 引物设计窗口使用的双滑块范围控件。
class RangeSlider(tk.Canvas):
    def __init__(self, parent, is_reverse=False, width=150, height=45, callback=None, **kwargs):
        bg = None
        try: bg = parent.cget("background")
        except Exception: pass
        if not bg:
            try: bg = ttk.Style().lookup("TFrame", "background")
            except Exception: bg = "#f0f0f0"
            
        super().__init__(parent, width=width, height=height, bg=bg, highlightthickness=0, **kwargs)
        self.is_reverse = is_reverse
        self.width = width
        self.height = height
        self.callback = callback
        
        self.min_val = 0
        self.max_val = 100
        self.mid_val = 50
        self.low_val = 0
        self.high_val = 100
        
        self.margin = 10
        self.slider_width = self.width - 2 * self.margin
        self.bar_y = 15
        self.thumb_radius = 6
        
        self.active_thumb = None
        
        self._redraw()
        
        self.bind("<Button-1>", self._on_press)
        self.bind("<B1-Motion>", self._on_drag)
        self.bind("<ButtonRelease-1>", self._on_release)
        
    def set_bounds(self, min_val, mid_val, max_val):
        self.min_val = int(min_val)
        self.mid_val = int(mid_val)
        self.max_val = int(max_val)
        self.low_val = max(self.min_val, min(self.max_val, self.low_val))
        self.high_val = max(self.min_val, min(self.max_val, self.high_val))
        if self.low_val > self.high_val:
            self.low_val = self.high_val
        self._redraw()
        
    def set_values(self, low_val, high_val):
        self.low_val = max(self.min_val, min(self.max_val, int(low_val)))
        self.high_val = max(self.min_val, min(self.max_val, int(high_val)))
        if self.low_val > self.high_val:
            self.low_val = self.high_val
        self._redraw()
        
    def _val_to_x(self, val):
        if self.max_val == self.min_val:
            return self.margin
        ratio = (val - self.min_val) / (self.max_val - self.min_val)
        return self.margin + ratio * self.slider_width
        
    def _x_to_val(self, x):
        ratio = (x - self.margin) / self.slider_width
        ratio = max(0.0, min(1.0, ratio))
        return int(self.min_val + ratio * (self.max_val - self.min_val))
        
    def _redraw(self):
        self.delete("all")
        
        self.create_line(self.margin, self.bar_y, self.margin + self.slider_width, self.bar_y, fill="#cccccc", width=4)
        
        x_low = self._val_to_x(self.low_val)
        x_high = self._val_to_x(self.high_val)
        self.create_line(x_low, self.bar_y, x_high, self.bar_y, fill="#457b9d", width=4)
        
        self.create_line(self.margin, self.bar_y - 4, self.margin, self.bar_y + 4, fill="gray")
        lbl_left = self._format_tick_val(self.min_val, is_min=True)
        self.create_text(self.margin, self.bar_y + 16, text=lbl_left, font=("Arial", 7), fill="gray")
        
        x_mid = self._val_to_x(self.mid_val)
        self.create_line(x_mid, self.bar_y - 4, x_mid, self.bar_y + 4, fill="gray")
        lbl_mid = self._format_tick_val(self.mid_val, is_mid=True)
        self.create_text(x_mid, self.bar_y + 16, text=lbl_mid, font=("Arial", 7), fill="gray")
        
        x_right = self.margin + self.slider_width
        self.create_line(x_right, self.bar_y - 4, x_right, self.bar_y + 4, fill="gray")
        lbl_right = self._format_tick_val(self.max_val, is_max=True)
        self.create_text(x_right, self.bar_y + 16, text=lbl_right, font=("Arial", 7), fill="gray")
        
        self.create_oval(x_low - self.thumb_radius, self.bar_y - self.thumb_radius,
                          x_low + self.thumb_radius, self.bar_y + self.thumb_radius,
                          fill="#e63946", outline="#990000", tags="low_thumb")
                          
        self.create_oval(x_high - self.thumb_radius, self.bar_y - self.thumb_radius,
                          x_high + self.thumb_radius, self.bar_y + self.thumb_radius,
                          fill="#1d3557", outline="#0a1128", tags="high_thumb")
                          
    def _format_tick_val(self, val, is_min=False, is_mid=False, is_max=False):
        if not self.is_reverse:
            if is_min:
                if val < 0:
                    return f"*{abs(val)}"
                else:
                    return "*0"
            elif is_mid:
                return "0"
            else:
                return str(val)
        else:
            if is_max:
                if val > self.mid_val:
                    return f"*{val - self.mid_val}"
                else:
                    return "*0"
            elif is_mid:
                return str(self.mid_val)
            else:
                return str(val)
            
    def _on_press(self, event):
        x = event.x
        x_low = self._val_to_x(self.low_val)
        x_high = self._val_to_x(self.high_val)
        
        dist_low = abs(x - x_low)
        dist_high = abs(x - x_high)
        
        if dist_low <= self.thumb_radius + 4 and dist_low <= dist_high:
            self.active_thumb = 'low'
        elif dist_high <= self.thumb_radius + 4:
            self.active_thumb = 'high'
        else:
            self.active_thumb = None
            
    def _on_drag(self, event):
        if not self.active_thumb:
            return
        x = event.x
        val = self._x_to_val(x)
        
        if self.active_thumb == 'low':
            if val > self.high_val:
                val = self.high_val
            self.low_val = val
        else:
            if val < self.low_val:
                val = self.low_val
            self.high_val = val
            
        self._redraw()
        if self.callback:
            self.callback(self.low_val, self.high_val)
            
    def _on_release(self, event):
        self.active_thumb = None

class PrimerDesignDialog(tk.Toplevel):
    def __init__(self, main_app, parsed_queries):
        super().__init__(main_app)
        self.main_app = main_app
        self.parsed_queries = parsed_queries
        
        self.title(self.main_app.t("primer_design_win_title"))
        self.geometry("1200x750")
        self.minsize(1000, 600)
        
        self.transient(main_app)
        self.lift()
        self.focus_force()
        
        self.selected_hsps = {}
        self.gene_indices = {}
        self.query_f_ranges = {}
        self.query_r_ranges = {}
        
        for q in self.parsed_queries:
            q_id = q["query_id"]
            self.gene_indices[q_id] = 0
            if not q.get("no_hits") and q.get("hits"):
                self.selected_hsps[q_id] = q["hits"][0]
            else:
                self.selected_hsps[q_id] = None
                
        # Map to resolve display name back to actual prefix
        self._db_display_map = {}
        historical_records = load_db_records()
        for prefix, is_created in historical_records:
            base = os.path.basename(prefix)
            display_name = f"{base} {self.main_app.t('db_created_tag')}" if is_created else base
            self._db_display_map[display_name] = prefix
            self._db_display_map[base] = prefix
            self._db_display_map[prefix] = prefix

        self._proc_store = []
        self._is_cancelled = False
        self.protocol("WM_DELETE_WINDOW", self._on_dialog_close)

        self._build_ui()
        
    def _create_param_row(self, parent, label_key, var, row):
        lbl = ttk.Label(parent, text=self.main_app.t(label_key))
        lbl.grid(row=row, column=0, sticky="w", padx=5, pady=5)
        entry = ttk.Entry(parent, textvariable=var, width=10)
        entry.grid(row=row, column=1, sticky="w", padx=5, pady=5)
        entry.lbl = lbl
        return entry

    def _create_range_param_row(self, parent, label_key, min_var, max_var, row):
        lbl = ttk.Label(parent, text=self.main_app.t(label_key))
        lbl.grid(row=row, column=0, sticky="w", padx=5, pady=5)
        
        frm = ttk.Frame(parent)
        frm.grid(row=row, column=1, sticky="w", padx=5, pady=5)
        
        entry_min = ttk.Entry(frm, textvariable=min_var, width=8)
        entry_min.pack(side="left")
        
        lbl_dash = ttk.Label(frm, text=" - ")
        lbl_dash.pack(side="left", padx=2)
        
        entry_max = ttk.Entry(frm, textvariable=max_var, width=8)
        entry_max.pack(side="left")
        
        frm.lbl = lbl
        return frm

    def _create_product_range_row(self, parent, label_key, min_var, max_var, row, saved_mode="absolute"):
        frm_lbl = ttk.Frame(parent)
        frm_lbl.grid(row=row, column=0, sticky="w", padx=5, pady=5)
        
        lbl = ttk.Label(frm_lbl, text=self.main_app.t(label_key))
        lbl.pack(side="left")
        
        self.product_mode_combo = ttk.Combobox(
            frm_lbl, 
            state="readonly",
            values=[
                self.main_app.t("primer_product_mode_abs"),
                self.main_app.t("primer_product_mode_rel"),
                self.main_app.t("primer_product_mode_unlimited")
            ],
            width=12
        )
        self.product_mode_combo.pack(side="left", padx=(5, 0))
        
        frm_inputs = ttk.Frame(parent)
        frm_inputs.grid(row=row, column=1, sticky="w", padx=5, pady=5)
        
        self.lbl_prefix1 = ttk.Label(frm_inputs, text="")
        self.lbl_prefix1.pack(side="left")
        
        entry_min = ttk.Entry(frm_inputs, textvariable=min_var, width=5)
        entry_min.pack(side="left")
        
        self.lbl_dash = ttk.Label(frm_inputs, text=" - ")
        self.lbl_dash.pack(side="left", padx=2)
        
        self.lbl_prefix2 = ttk.Label(frm_inputs, text="")
        self.lbl_prefix2.pack(side="left")
        
        entry_max = ttk.Entry(frm_inputs, textvariable=max_var, width=5)
        entry_max.pack(side="left")
        
        self.lbl_suffix = ttk.Label(frm_inputs, text=" bp")
        self.lbl_suffix.pack(side="left", padx=2)
        
        self.product_entry_min = entry_min
        self.product_entry_max = entry_max
        self.product_frm_lbl = frm_lbl
        self.product_frm_inputs = frm_inputs
        
        if saved_mode == "relative":
            self.product_mode_combo.current(1)
            self.lbl_prefix1.config(text=self.main_app.t("primer_product_seqlen") + "+")
            self.lbl_prefix2.config(text=self.main_app.t("primer_product_seqlen") + "+")
        elif saved_mode == "unlimited":
            self.product_mode_combo.current(2)
            self.product_entry_min.config(state="disabled")
            self.product_entry_max.config(state="disabled")
        else:
            self.product_mode_combo.current(0)
        
        def update_labels(*args):
            mode = self.product_mode_combo.get()
            if mode == self.main_app.t("primer_product_mode_rel"):
                self.product_entry_min.config(state="normal")
                self.product_entry_max.config(state="normal")
                self.lbl_prefix1.config(text=self.main_app.t("primer_product_seqlen") + "+")
                self.lbl_prefix2.config(text=self.main_app.t("primer_product_seqlen") + "+")
                if min_var.get() in ("150", "") and max_var.get() in ("300", ""):
                    min_var.set("0")
                    max_var.set("300")
            elif mode == self.main_app.t("primer_product_mode_unlimited"):
                self.product_entry_min.config(state="disabled")
                self.product_entry_max.config(state="disabled")
                self.lbl_prefix1.config(text="")
                self.lbl_prefix2.config(text="")
            else:
                self.product_entry_min.config(state="normal")
                self.product_entry_max.config(state="normal")
                self.lbl_prefix1.config(text="")
                self.lbl_prefix2.config(text="")
                if min_var.get() == "0" and max_var.get() == "300":
                    min_var.set("150")
                    max_var.set("300")
                
        self.product_mode_combo.bind("<<ComboboxSelected>>", update_labels)
        frm_inputs.lbl = frm_lbl
        return frm_inputs

    def _create_slider_range_row(self, label_text, left_var, right_var, is_reverse, row):
        lbl = ttk.Label(self.left_frm, text=label_text)
        lbl.grid(row=row, column=0, sticky="w", padx=5, pady=5)
        
        frm = ttk.Frame(self.left_frm)
        frm.grid(row=row, column=1, sticky="w", padx=5, pady=5)
        
        entry_left = ttk.Entry(frm, textvariable=left_var, width=6)
        entry_left.pack(side="left", padx=(0, 2))
        
        slider = RangeSlider(frm, is_reverse=is_reverse, width=150, height=45)
        slider.pack(side="left", padx=2)
        
        entry_right = ttk.Entry(frm, textvariable=right_var, width=6)
        entry_right.pack(side="left", padx=(2, 0))
        
        def on_slider_move(low, high):
            seq_len = self._get_current_query_len()
            left_var.set(format_rel_val(low, is_reverse, seq_len, is_limit=(not is_reverse)))
            right_var.set(format_rel_val(high, is_reverse, seq_len, is_limit=is_reverse))
            q_id = self.active_query_var.get()
            if q_id:
                if not is_reverse:
                    self.query_f_ranges[q_id] = (low, high)
                else:
                    self.query_r_ranges[q_id] = (low, high)
            
        slider.callback = on_slider_move
        
        def on_entry_change(*args):
            try:
                if not self.blast_run_done:
                    flank_len = 0
                else:
                    flank_len = int(self.flank_len_var.get())
            except ValueError:
                flank_len = 150
            seq_len = self._get_current_query_len()
            
            try:
                low = parse_rel_val(left_var.get(), is_reverse, seq_len, flank_len)
                high = parse_rel_val(right_var.get(), is_reverse, seq_len, flank_len)
                
                min_b = 0 if is_reverse else -flank_len
                max_b = seq_len + flank_len if is_reverse else seq_len
                
                low = max(min_b, min(max_b, low))
                high = max(min_b, min(max_b, high))
                if low > high:
                    low = high
                    
                slider.set_values(low, high)
                left_var.set(format_rel_val(low, is_reverse, seq_len, is_limit=(not is_reverse)))
                right_var.set(format_rel_val(high, is_reverse, seq_len, is_limit=is_reverse))
                
                q_id = self.active_query_var.get()
                if q_id:
                    if not is_reverse:
                        self.query_f_ranges[q_id] = (low, high)
                    else:
                        self.query_r_ranges[q_id] = (low, high)
            except ValueError:
                left_var.set(format_rel_val(slider.low_val, is_reverse, seq_len, is_limit=(not is_reverse)))
                right_var.set(format_rel_val(slider.high_val, is_reverse, seq_len, is_limit=is_reverse))
                
        entry_left.bind("<FocusOut>", on_entry_change)
        entry_left.bind("<Return>", on_entry_change)
        entry_right.bind("<FocusOut>", on_entry_change)
        entry_right.bind("<Return>", on_entry_change)
        
        slider.lbl = lbl
        slider.frm = frm
        return slider

    def _update_range_sliders_bounds_and_defaults(self):
        try:
            if not self.blast_run_done:
                flank_len = 0
            else:
                flank_len = int(self.flank_len_var.get())
        except ValueError:
            flank_len = 150
            
        q_id = self.active_query_var.get()
        if not q_id:
            return
            
        seq_len = self._get_current_query_len()
        
        self.f_slider.set_bounds(-flank_len, 0, seq_len)
        self.r_slider.set_bounds(0, seq_len, seq_len + flank_len)
        
        if q_id in self.query_f_ranges:
            f_low, f_high = self.query_f_ranges[q_id]
            r_low, r_high = self.query_r_ranges[q_id]
            f_low = max(-flank_len, min(seq_len, f_low))
            f_high = max(-flank_len, min(seq_len, f_high))
            if f_low > f_high: f_low = f_high
            r_low = max(0, min(seq_len + flank_len, r_low))
            r_high = max(0, min(seq_len + flank_len, r_high))
            if r_low > r_high: r_low = r_high
        else:
            hsp = self.selected_hsps.get(q_id)
            if hsp:
                q_start = 1
                q_end = seq_len
                
                f_low = -flank_len
                f_high = q_start - 1
                if f_high < f_low: f_high = f_low
                
                r_low = q_end
                r_high = seq_len + flank_len
                if r_high < r_low: r_high = r_low
            else:
                f_low = -flank_len
                f_high = 0
                
                r_low = seq_len
                r_high = seq_len + flank_len
                
            self.query_f_ranges[q_id] = (f_low, f_high)
            self.query_r_ranges[q_id] = (r_low, r_high)
            
        self.f_slider.set_values(f_low, f_high)
        self.r_slider.set_values(r_low, r_high)
        
        self.f_left_var.set(format_rel_val(f_low, False, seq_len, is_limit=True))
        self.f_right_var.set(format_rel_val(f_high, False, seq_len, is_limit=False))
        self.r_left_var.set(format_rel_val(r_low, True, seq_len, is_limit=False))
        self.r_right_var.set(format_rel_val(r_high, True, seq_len, is_limit=True))

    def _get_current_query_len(self):
        q_id = self.active_query_var.get()
        if not q_id:
            return 100
        hsp = self.selected_hsps.get(q_id)
        if getattr(self, "blast_run_done", False) and hsp:
            coords = extract_sbjct_range(hsp.get("alignment_text", ""))
            if coords:
                return abs(coords[1] - coords[0]) + 1
        for q in self.parsed_queries:
            if q["query_id"] == q_id:
                return len(clean_dna_seq(self.main_app.current_query_seqs.get(q_id, ""))) or q.get("query_length", 100)
        return 100

    def _show_blast_params_view(self):
        self.top_bar.pack_forget()
        self.container_frm.pack_forget()
        self.blast_param_frm.pack(fill="both", expand=True, padx=20, pady=20)
        self.flank_entry.config(state="disabled")
        self.blast_run_done = False
        self._update_range_sliders_bounds_and_defaults()
        
    def _show_blast_results_view(self):
        self.blast_param_frm.pack_forget()
        self.top_bar.pack(fill="x", pady=5)
        self.container_frm.pack(fill="both", expand=True)
        self.flank_entry.config(state="normal")
        self.blast_run_done = True

    def _on_click_rerun_blast(self):
        self._show_blast_params_view()

    def _on_run_blast_for_design(self):
        db_val = self.mapping_db_var.get().strip()
        db_prefix = self._db_display_map.get(db_val, db_val)
        if not db_prefix:
            messagebox.showerror(self.main_app.t("run_status_fail"), self.main_app.t("msg_select_db"))
            return
            
        evalue = self.mapping_evalue_var.get().strip()
        max_seqs = self.mapping_max_seqs_var.get().strip()
        program = self.mapping_program_var.get().strip()
        
        if not self.main_app.current_query_seqs:
            messagebox.showerror(self.main_app.t("run_status_fail"), "No query sequences available.")
            return
            
        tmp_query_file = tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False, encoding="utf-8")
        for q_id, seq in self.main_app.current_query_seqs.items():
            tmp_query_file.write(f">{q_id}\n{seq}\n")
        tmp_query_file.close()
        query_path = tmp_query_file.name
        
        self.btn_run_mapping_blast.config(state="disabled")
        self.mapping_status_lbl.config(text="Running BLAST search to find loci...")
        
        def task():
            success, output = run_blast_search(program, query_path, db_prefix, evalue=evalue,
                                               max_target_seqs=max_seqs, matrix="BLOSUM62",
                                               extra_args_str=None, short_seq_mode=True,
                                               remote=False, proc_store=None)
            try: os.remove(query_path)
            except Exception: pass
            
            def done():
                self.btn_run_mapping_blast.config(state="normal")
                self.mapping_status_lbl.config(text="")
                if not success:
                    messagebox.showerror(self.main_app.t("run_status_fail"), f"BLAST failed:\n{output}")
                    return
                    
                parsed = parse_blast_text(output)
                if not parsed:
                    messagebox.showerror(self.main_app.t("run_status_fail"), self.main_app.t("msg_not_found"))
                    return
                    
                self.parsed_queries = parsed
                self.selected_hsps = {}
                self.gene_indices = {}
                self.query_f_ranges = {}
                self.query_r_ranges = {}
                
                self._last_loaded_query_for_hit_list = None
                self._last_loaded_hsp_for_hit_list = None
                self._last_loaded_query_for_graphic = None
                self._last_loaded_hsp_for_graphic = None
                self._last_loaded_query_for_align = None
                self._last_loaded_hsp_for_align = None
                self._last_loaded_gene_idx_for_align = None
                for q in self.parsed_queries:
                    q_id = q["query_id"]
                    self.gene_indices[q_id] = 0
                    if not q.get("no_hits") and q.get("hits"):
                        self.selected_hsps[q_id] = q["hits"][0]
                    else:
                        self.selected_hsps[q_id] = None
                        
                q_ids = [q["query_id"] for q in self.parsed_queries]
                self.query_combo["values"] = q_ids
                if q_ids:
                    self.active_query_var.set(q_ids[0])
                    
                self.enable_specificity_var.set(True)
                self._update_specificity_controls_state()
                self._show_blast_results_view()
                self._refresh_right_display()
                self._update_range_sliders_bounds_and_defaults()
                
            self.after(0, done)
            
        threading.Thread(target=task, daemon=True).start()

    def _build_ui(self):
        bottom_frm = ttk.Frame(self)
        bottom_frm.pack(fill="x", side="bottom", padx=8, pady=4)
        
        self.progress = ttk.Progressbar(bottom_frm, mode="indeterminate", length=200)
        self.progress.pack(side="right", padx=5)
        
        self.btn_stop_design = ttk.Button(
            bottom_frm, 
            text=self.main_app.t("run_stop_btn"), 
            command=self._on_stop_primer_design,
            state="disabled"
        )
        self.btn_stop_design.pack(side="right", padx=5)
        
        self.status_var = tk.StringVar(value="")
        lbl_bottom_status = ttk.Label(bottom_frm, textvariable=self.status_var, relief="sunken", anchor="w")
        lbl_bottom_status.pack(side="left", fill="x", expand=True)

        paned = ttk.PanedWindow(self, orient="horizontal")
        paned.pack(fill="both", expand=True, padx=5, pady=5)
        
        self.left_frm = ttk.LabelFrame(paned, text=self.main_app.t("primer_param_title"), padding=10)
        paned.add(self.left_frm, weight=1)
        
        # Persist primer settings so repeated design runs start from the last used values. / 持久化引物参数，便于重复设计时沿用上次设置。
        saved_params = {}
        try:
            config_data = load_all_config_data()
            saved_params = config_data.get("primer_params", {})
            if not isinstance(saved_params, dict):
                saved_params = {}
        except Exception as e:
            logger.error(f"Failed to load saved primer design parameters: {e}")
            
        self.min_tm_var = tk.StringVar(value=saved_params.get("min_tm", "55.0"))
        self.opt_tm_var = tk.StringVar(value=saved_params.get("opt_tm", "60.0"))
        self.max_tm_var = tk.StringVar(value=saved_params.get("max_tm", "65.0"))
        self.min_gc_var = tk.StringVar(value=saved_params.get("min_gc", "30.0"))
        self.max_gc_var = tk.StringVar(value=saved_params.get("max_gc", "70.0"))
        self.min_len_var = tk.StringVar(value=saved_params.get("min_len", "18"))
        self.max_len_var = tk.StringVar(value=saved_params.get("max_len", "25"))
        
        saved_mode = saved_params.get("product_mode", "absolute")
        if saved_mode == "relative":
            default_min_p = "0"
        else:
            default_min_p = "150"
            
        self.min_product_var = tk.StringVar(value=saved_params.get("min_product_offset", default_min_p))
        self.max_product_var = tk.StringVar(value=saved_params.get("max_product_offset", "300"))
        self.flank_len_var = tk.StringVar(value=saved_params.get("flank_len", "150"))
        self.max_dimer_var = tk.StringVar(value=saved_params.get("max_dimer", "5"))
        self.max_tm_diff_var = tk.StringVar(value=saved_params.get("max_tm_diff", "2.0"))
        self.enable_specificity_var = tk.BooleanVar(value=saved_params.get("enable_specificity", "1") != "0")
        self.high_risk_threshold_var = tk.StringVar(value=saved_params.get("high_risk_threshold", "8"))
        self.max_3end_gc_var = tk.StringVar(value=saved_params.get("max_3end_gc", "3"))
        
        row = 0
        
        frm_mode = ttk.Frame(self.left_frm)
        frm_mode.grid(row=row, column=0, columnspan=2, sticky="w", padx=5, pady=5)
        
        lbl_mode = ttk.Label(frm_mode, text=self.main_app.t("primer_design_mode_label"))
        lbl_mode.pack(side="left")
        
        self.design_mode_combo = ttk.Combobox(
            frm_mode,
            state="readonly",
            values=[
                self.main_app.t("primer_design_mode_standard"),
                self.main_app.t("primer_design_mode_sgrna")
            ],
            width=18
        )
        self.design_mode_combo.current(0)
        self.design_mode_combo.pack(side="left", padx=5)
        row += 1
        
        self.tm_range_frm = self._create_range_param_row(self.left_frm, "primer_param_tm_range", self.min_tm_var, self.max_tm_var, row)
        row += 1
        self.opt_tm_entry = self._create_param_row(self.left_frm, "primer_param_opt_tm", self.opt_tm_var, row)
        row += 1
        self.gc_range_frm = self._create_range_param_row(self.left_frm, "primer_param_gc_range", self.min_gc_var, self.max_gc_var, row)
        row += 1
        self.len_range_frm = self._create_range_param_row(self.left_frm, "primer_param_len_range", self.min_len_var, self.max_len_var, row)
        row += 1
        self.product_range_frm = self._create_product_range_row(self.left_frm, "primer_product_range", self.min_product_var, self.max_product_var, row, saved_mode=saved_mode)
        row += 1
        self.flank_entry = self._create_param_row(self.left_frm, "primer_param_up_down_len", self.flank_len_var, row)
        self.flank_entry.bind("<FocusOut>", lambda e: self._update_range_sliders_bounds_and_defaults())
        self.flank_entry.bind("<Return>", lambda e: self._update_range_sliders_bounds_and_defaults())
        row += 1
        self.max_dimer_entry = self._create_param_row(self.left_frm, "primer_param_max_dimer", self.max_dimer_var, row)
        row += 1
        self.tm_diff_entry = self._create_param_row(self.left_frm, "primer_param_max_tm_diff", self.max_tm_diff_var, row)
        row += 1
        self.high_risk_threshold_entry = self._create_param_row(self.left_frm, "primer_param_high_risk_threshold", self.high_risk_threshold_var, row)
        row += 1
        self.max_3end_gc_entry = self._create_param_row(self.left_frm, "primer_param_max_3end_gc", self.max_3end_gc_var, row)
        row += 1
        
        def on_design_mode_changed(event):
            mode = self.design_mode_combo.get()
            is_sgrna = (mode == self.main_app.t("primer_design_mode_sgrna") or mode == "sgRNA 设计" or mode == "sgRNA Design")
            
            widgets_to_toggle = [
                self.opt_tm_entry,
                self.tm_diff_entry,
                self.max_dimer_entry,
                self.product_range_frm,
                self.max_3end_gc_entry,
                self.f_slider,
                self.r_slider
            ]
            
            if is_sgrna:
                for w in widgets_to_toggle:
                    if w:
                        w.grid_remove()
                        if hasattr(w, "lbl"):
                            w.lbl.grid_remove()
                self.tm_range_frm.grid_remove()
                if hasattr(self.tm_range_frm, "lbl"):
                    self.tm_range_frm.lbl.grid_remove()
                
                self.min_len_var.set("20")
                self.max_len_var.set("20")
                self.min_gc_var.set("40.0")
                self.max_gc_var.set("60.0")
            else:
                for w in widgets_to_toggle:
                    if w:
                        w.grid()
                        if hasattr(w, "lbl"):
                            w.lbl.grid()
                self.tm_range_frm.grid()
                if hasattr(self.tm_range_frm, "lbl"):
                    self.tm_range_frm.lbl.grid()
                    
                self.min_len_var.set("18")
                self.max_len_var.set("25")
                self.min_gc_var.set("30.0")
                self.max_gc_var.set("70.0")
                
        self.design_mode_combo.bind("<<ComboboxSelected>>", on_design_mode_changed)
        
        # Design ranges are relative to the selected HSP length or the input sequence length. / 设计范围相对于所选 HSP 长度或输入序列长度。
        self.f_left_var = tk.StringVar()
        self.f_right_var = tk.StringVar()
        self.f_slider = self._create_slider_range_row(
            self.main_app.t("primer_f_range_label"),
            self.f_left_var,
            self.f_right_var,
            is_reverse=False,
            row=row
        )
        row += 1
        
        self.r_left_var = tk.StringVar()
        self.r_right_var = tk.StringVar()
        self.r_slider = self._create_slider_range_row(
            self.main_app.t("primer_r_range_label"),
            self.r_left_var,
            self.r_right_var,
            is_reverse=True,
            row=row
        )
        row += 1
        
        self.chk_specificity = ttk.Checkbutton(
            self.left_frm,
            text=self.main_app.t("primer_enable_specificity"),
            variable=self.enable_specificity_var,
            command=self._update_specificity_controls_state,
        )
        self.chk_specificity.grid(row=row, column=0, columnspan=2, sticky="w", padx=5, pady=(15, 2))
        row += 1

        lbl_db = ttk.Label(self.left_frm, text=self.main_app.t("primer_spec_db_title"))
        lbl_db.grid(row=row, column=0, sticky="w", padx=5, pady=(15, 5))
        self.lbl_spec_db = lbl_db
        
        default_db_display = ""
        if hasattr(self.main_app, "db_history_combo"):
            curr_val = self.main_app.db_history_combo.get()
            if curr_val and curr_val not in (self.main_app.t("db_history_prompt"), self.main_app.t("db_history_none")):
                default_db_display = curr_val
                
        if not default_db_display:
            curr_pref = getattr(self.main_app, "_current_db_prefix", "")
            if curr_pref:
                base = os.path.basename(curr_pref)
                historical_records = load_db_records()
                for prefix, is_created in historical_records:
                    if prefix == curr_pref:
                        default_db_display = f"{base} {self.main_app.t('db_created_tag')}" if is_created else base
                        break
                if not default_db_display:
                    default_db_display = base

        self.spec_db_var = tk.StringVar(value=default_db_display)
        self.db_combo = ttk.Combobox(self.left_frm, textvariable=self.spec_db_var, width=15)
        hist_values = []
        if hasattr(self.main_app, "db_history_combo"):
            hist_values = self.main_app.db_history_combo["values"]
        self.db_combo["values"] = hist_values
        self.db_combo.grid(row=row, column=1, sticky="ew", padx=5, pady=(15, 5))
        row += 1
        
        self.btn_browse_spec_db = ttk.Button(self.left_frm, text=self.main_app.t("primer_browse_db"), command=self._browse_db)
        self.btn_browse_spec_db.grid(row=row, column=0, columnspan=2, sticky="e", padx=5, pady=5)
        row += 1
        

        
        self.btn_start = ttk.Button(
            self.left_frm, 
            text=self.main_app.t("primer_start_btn"), 
            command=self._on_start_primer_design
        )
        self.btn_start.grid(row=row, column=0, columnspan=2, sticky="ew", padx=5, pady=10)
        
        self.right_frm = ttk.Frame(paned)
        paned.add(self.right_frm, weight=3)
        
        # Optional locus-mapping BLAST panel. / 可选的位点定位 BLAST 面板。
        self.blast_param_frm = ttk.LabelFrame(self.right_frm, text=self.main_app.t("primer_mapping_title"), padding=20)
        
        self.mapping_db_var = tk.StringVar(value=default_db_display)
        self.mapping_evalue_var = tk.StringVar(value="10")
        self.mapping_max_seqs_var = tk.StringVar(value="100")
        
        default_prog = "blastn"
        if hasattr(self.main_app, "prog_var"):
            default_prog = self.main_app.prog_var.get()
        self.mapping_program_var = tk.StringVar(value=default_prog)
        
        bp_row = 0
        ttk.Label(self.blast_param_frm, text=self.main_app.t("primer_mapping_program")).grid(row=bp_row, column=0, sticky="w", padx=5, pady=5)
        prog_combo = ttk.Combobox(self.blast_param_frm, textvariable=self.mapping_program_var, values=BLAST_PROGRAMS, state="readonly", width=15)
        prog_combo.grid(row=bp_row, column=1, sticky="w", padx=5, pady=5)
        bp_row += 1
        
        ttk.Label(self.blast_param_frm, text=self.main_app.t("primer_mapping_db")).grid(row=bp_row, column=0, sticky="w", padx=5, pady=5)
        db_frm = ttk.Frame(self.blast_param_frm)
        db_frm.grid(row=bp_row, column=1, sticky="w", padx=5, pady=5)
        
        self.mapping_db_combo = ttk.Combobox(db_frm, textvariable=self.mapping_db_var, width=25)
        self.mapping_db_combo["values"] = hist_values
        self.mapping_db_combo.pack(side="left", fill="x", expand=True)
        
        def browse_mapping_db():
            path = filedialog.askopenfilename(
                title=self.main_app.t("run_browse_btn"),
                filetypes=[("BLAST Index", "*.nin *.nsq *.nhr *.pin *.psq *.phr"), (self.main_app.t("res_col_query"), "*.*")],
            )
            if path:
                prefix = format_path(os.path.splitext(path)[0])
                base = os.path.basename(prefix)
                self._db_display_map[base] = prefix
                self.mapping_db_var.set(base)
                
        btn_browse_m = ttk.Button(db_frm, text=self.main_app.t("primer_browse_db"), command=browse_mapping_db)
        btn_browse_m.pack(side="left", padx=5)
        bp_row += 1
        
        ttk.Label(self.blast_param_frm, text=self.main_app.t("primer_mapping_evalue")).grid(row=bp_row, column=0, sticky="w", padx=5, pady=5)
        evalue_combo = ttk.Combobox(self.blast_param_frm, textvariable=self.mapping_evalue_var, values=["10", "1e-3", "1e-5", "1e-10"], width=15)
        evalue_combo.grid(row=bp_row, column=1, sticky="w", padx=5, pady=5)
        bp_row += 1
        
        ttk.Label(self.blast_param_frm, text=self.main_app.t("primer_mapping_max_seqs")).grid(row=bp_row, column=0, sticky="w", padx=5, pady=5)
        max_seqs_entry = ttk.Entry(self.blast_param_frm, textvariable=self.mapping_max_seqs_var, width=17)
        max_seqs_entry.grid(row=bp_row, column=1, sticky="w", padx=5, pady=5)
        bp_row += 1
        
        self.btn_run_mapping_blast = ttk.Button(
            self.blast_param_frm, 
            text=self.main_app.t("primer_btn_start_blast"), 
            command=self._on_run_blast_for_design
        )
        self.btn_run_mapping_blast.grid(row=bp_row, column=0, columnspan=2, sticky="ew", padx=5, pady=15)
        bp_row += 1
        
        self.mapping_status_lbl = ttk.Label(self.blast_param_frm, text="", foreground="blue", font=("Arial", 10, "italic"))
        self.mapping_status_lbl.grid(row=bp_row, column=0, columnspan=2, sticky="w", padx=5, pady=5)
        
        # Mapping result panel shown after locus BLAST completes. / 位点 BLAST 完成后显示的结果面板。
        self.top_bar = ttk.Frame(self.right_frm)
        
        ttk.Label(self.top_bar, text=self.main_app.t("res_col_query").split(' / ')[0] + ": ").pack(side="left")
        q_ids = [q["query_id"] for q in self.parsed_queries]
        self.active_query_var = tk.StringVar()
        self.query_combo = ttk.Combobox(self.top_bar, textvariable=self.active_query_var, values=q_ids, state="readonly")
        self.query_combo.pack(side="left", padx=5)
        self.query_combo.bind("<<ComboboxSelected>>", self._on_query_changed)
        if q_ids:
            self.query_combo.current(0)
            
        self.btn_rerun_blast = ttk.Button(
            self.top_bar, 
            text=self.main_app.t("primer_btn_rerun_blast"), 
            command=self._on_click_rerun_blast
        )
        self.btn_rerun_blast.pack(side="right", padx=5)
        
        self.container_frm = ttk.Frame(self.right_frm)
        
        self.right_notebook = ttk.Notebook(self.container_frm)
        self.right_notebook.pack(fill="both", expand=True)
        
        self.hit_list_frm = ttk.Frame(self.right_notebook)
        self.graphic_frm = ttk.Frame(self.right_notebook)
        self.align_frm = ttk.Frame(self.right_notebook)
        
        self.right_notebook.add(self.hit_list_frm, text=self.main_app.t("primer_tab_hit_list"))
        self.right_notebook.add(self.graphic_frm, text=self.main_app.t("primer_tab_graphic"))
        self.right_notebook.add(self.align_frm, text=self.main_app.t("primer_tab_align"))
        
        self.right_notebook.bind("<<NotebookTabChanged>>", self._on_dialog_tab_changed)
        
        cols = ("identity", "evalue", "score", "length")
        self.tree = ttk.Treeview(self.hit_list_frm, columns=cols, show="tree headings")
        self.tree.heading("#0", text=self.main_app.t("res_col_query"))
        self.tree.heading("identity", text=self.main_app.t("res_col_ident"))
        self.tree.heading("evalue", text=self.main_app.t("res_col_evalue"))
        self.tree.heading("score", text=self.main_app.t("res_col_score"))
        self.tree.heading("length", text=self.main_app.t("res_col_len"))
        self.tree.column("#0", width=250, anchor="w")
        self.tree.column("identity", width=120, anchor="center")
        self.tree.column("evalue", width=100, anchor="center")
        self.tree.column("score", width=80, anchor="center")
        self.tree.column("length", width=80, anchor="center")
        self.tree.pack(fill="both", expand=True)
        self.tree.bind("<<TreeviewSelect>>", self._on_tree_select)
        
        self.tree.tag_configure("selected_hsp", foreground="green", font=("Arial", 9, "bold"))
        
        self.canvas = tk.Canvas(self.graphic_frm, bg="white", highlightthickness=0)
        self.canvas.pack(fill="both", expand=True)
        self.canvas.bind("<Button-1>", self._on_canvas_click)
        
        self.align_top = ttk.Frame(self.align_frm)
        self.align_top.pack(fill="x", pady=2)
        self.gene_lbl = ttk.Label(self.align_top, text="", font=("Arial", 10, "bold"))
        self.gene_lbl.pack(side="left", padx=5)
        self.btn_next_gene = ttk.Button(self.align_top, text=self.main_app.t("primer_btn_next_gene"), command=self._on_next_gene)
        self.btn_next_gene.pack(side="right", padx=5)
        
        self.text = scrolledtext.ScrolledText(self.align_frm, bg="white", font=get_monospace_font())
        self.text.pack(fill="both", expand=True)
        self.text.tag_configure("header", font=("Courier", 10, "bold"), foreground="navy")
        
        self.current_view = "hit_list"
        self.blast_run_done = False
        self._update_specificity_controls_state()
        self._show_blast_params_view()
        self._update_range_sliders_bounds_and_defaults()

    def _update_specificity_controls_state(self):
        state = "normal" if self.enable_specificity_var.get() else "disabled"
        if hasattr(self, "db_combo"):
            self.db_combo.config(state=state)
        if hasattr(self, "btn_browse_spec_db"):
            self.btn_browse_spec_db.config(state=state)

    def _browse_db(self):
        path = filedialog.askopenfilename(
            title=self.main_app.t("run_browse_btn"),
            filetypes=[("BLAST Index", "*.nin *.nsq *.nhr *.pin *.psq *.phr"), (self.main_app.t("res_col_query"), "*.*")],
        )
        if not path: return
        prefix, ext = os.path.splitext(path)
        prefix = format_path(prefix)
        base = os.path.basename(prefix)
        self._db_display_map[base] = prefix
        self.spec_db_var.set(base)

    def _on_query_changed(self, event):
        self._refresh_right_display()
        self._update_range_sliders_bounds_and_defaults()

    def _on_dialog_tab_changed(self, event):
        nb = event.widget
        sel_idx = nb.index(nb.select())
        if sel_idx == 0:
            self.current_view = "hit_list"
        elif sel_idx == 1:
            self.current_view = "graphic"
        elif sel_idx == 2:
            self.current_view = "align"
        self._refresh_right_display()

    def _refresh_right_display(self):
        if self.current_view == "hit_list":
            self._update_hit_list()
        elif self.current_view == "graphic":
            self._update_graphic()
        elif self.current_view == "align":
            self._update_alignment()

    def _on_tree_select(self, event):
        sel = self.tree.selection()
        if not sel: return
        node = sel[0]
        if hasattr(self, "tree_node_to_hsp") and node in self.tree_node_to_hsp:
            hsp = self.tree_node_to_hsp[node]
            q_id = self.active_query_var.get()
            self.selected_hsps[q_id] = hsp
            self._update_hit_list()
            self._update_range_sliders_bounds_and_defaults()

    def _on_canvas_click(self, event):
        clicked_items = self.canvas.find_withtag("current")
        if clicked_items:
            item_id = clicked_items[0]
            if hasattr(self, "canvas_item_to_hsp") and item_id in self.canvas_item_to_hsp:
                hsp = self.canvas_item_to_hsp[item_id]
                q_id = self.active_query_var.get()
                self.selected_hsps[q_id] = hsp
                self._update_graphic()
                self._update_range_sliders_bounds_and_defaults()

    def _set_target_hsp(self, hsp):
        q_id = self.active_query_var.get()
        self.selected_hsps[q_id] = hsp
        self._update_alignment()
        self._update_range_sliders_bounds_and_defaults()

    def _on_next_gene(self):
        q_id = self.active_query_var.get()
        if not q_id: return
        q = [q for q in self.parsed_queries if q["query_id"] == q_id][0]
        hits = q.get("hits", [])
        unique_genes = list(dict.fromkeys(h["subject_id"] for h in hits))
        if not unique_genes: return
        
        g_idx = self.gene_indices.get(q_id, 0)
        self.gene_indices[q_id] = (g_idx + 1) % len(unique_genes)
        self._update_alignment()

    def _update_hit_list(self):
        q_id = self.active_query_var.get()
        if not q_id: return
        
        selected_hsp = self.selected_hsps.get(q_id)
        if getattr(self, "_last_loaded_query_for_hit_list", None) == q_id and \
           getattr(self, "_last_loaded_hsp_for_hit_list", None) == selected_hsp:
            return
            
        self.tree.delete(*self.tree.get_children())
        self.tree_node_to_hsp = {}
        
        q = [q for q in self.parsed_queries if q["query_id"] == q_id][0]
        if q.get("no_hits") or not q.get("hits"):
            self.tree.insert("", "end", text=f"({self.main_app.t('msg_not_found')})")
            self._last_loaded_query_for_hit_list = q_id
            self._last_loaded_hsp_for_hit_list = selected_hsp
            return
            
        from collections import defaultdict
        grouped = defaultdict(list)
        for hit in q["hits"]:
            grouped[hit["subject_id"]].append(hit)
            
        for sub_id, hits_list in grouped.items():
            gene_node = self.tree.insert("", "end", text=sub_id, open=True)
            for hsp in hits_list:
                hsp_idx = hsp.get("hsp_index", 1)
                text = f"HSP {hsp_idx}"
                tags = []
                
                if selected_hsp == hsp:
                    text += f" {self.main_app.t('primer_btn_selected_target')}"
                    tags.append("selected_hsp")
                    
                hsp_node = self.tree.insert(
                    gene_node, "end",
                    text=text,
                    values=(hsp["identity"], hsp["evalue"], hsp["score_bits"], hsp["length"]),
                    tags=tags
                )
                self.tree_node_to_hsp[hsp_node] = hsp
                
        self._last_loaded_query_for_hit_list = q_id
        self._last_loaded_hsp_for_hit_list = selected_hsp

    def _update_graphic(self):
        q_id = self.active_query_var.get()
        if not q_id: return
        
        selected_hsp = self.selected_hsps.get(q_id)
        if getattr(self, "_last_loaded_query_for_graphic", None) == q_id and \
           getattr(self, "_last_loaded_hsp_for_graphic", None) == selected_hsp:
            return

        self.canvas.delete("all")
        self.canvas_item_to_hsp = {}
        
        q = [q for q in self.parsed_queries if q["query_id"] == q_id][0]
        if q.get("no_hits") or not q.get("hits"):
            self._last_loaded_query_for_graphic = q_id
            self._last_loaded_hsp_for_graphic = selected_hsp
            return
            
        q_len = q.get("query_length", 100)
        if q_len <= 0: q_len = 100
        
        self.update_idletasks()
        width = self.canvas.winfo_width() - 40
        if width < 100: width = 600
        
        margin_x, margin_y = 20, 30
        
        self.canvas.create_text(margin_x, 10, text=f"Query Sequence (Length: {q_len})", anchor="w", font=("Arial", 9, "bold"))
        self.canvas.create_rectangle(margin_x, margin_y, margin_x + width, margin_y + 8, fill="lightgray", outline="gray")
        
        steps = 5
        for i in range(steps + 1):
            x = margin_x + (i * width / steps)
            self.canvas.create_line(x, margin_y + 8, x, margin_y + 13)
            self.canvas.create_text(x, margin_y + 23, text=str(int(i * q_len / steps)), font=("Arial", 8))
            
        y_offset, bar_height, spacing = 60, 15, 25
        selected_hsp = self.selected_hsps.get(q_id)
        
        from collections import defaultdict
        grouped = defaultdict(list)
        for hit in q["hits"]:
            grouped[hit["subject_id"]].append(hit)
            
        current_y_idx = 0
        for sub_id, hits_list in grouped.items():
            sorted_hits = sorted(hits_list, key=lambda h: h.get("q_start", 0))
            tracks = []
            
            for hsp in sorted_hits:
                s, e = hsp.get("q_start", 0), hsp.get("q_end", 0)
                if s == 0 and e == 0: continue
                placed = False
                for track in tracks:
                    if track[-1].get("q_end", 0) < s:
                          track.append(hsp)
                          placed = True
                          break
                if not placed:
                    tracks.append([hsp])
                    
            if not tracks:
                continue
                
            num_tracks = len(tracks)
            label_y = y_offset + (current_y_idx + (num_tracks - 1) / 2) * spacing
            self.canvas.create_text(margin_x, label_y + bar_height/2, text=sub_id, anchor="e", font=("Arial", 8))
            
            for t_idx, track in enumerate(tracks):
                y = y_offset + (current_y_idx + t_idx) * spacing
                for hsp in track:
                    s, e = hsp["q_start"], hsp["q_end"]
                    x_start = margin_x + (s / q_len * width)
                    x_end = margin_x + (e / q_len * width)
                    
                    is_selected = (selected_hsp == hsp)
                    color = "#457b9d"
                    outline_color = "#e63946" if is_selected else "gray"
                    thickness = 2 if is_selected else 1
                    
                    rect_id = self.canvas.create_rectangle(x_start, y, x_end, y + bar_height, fill=color, outline=outline_color, width=thickness)
                    self.canvas_item_to_hsp[rect_id] = hsp
                    
                    if is_selected:
                        self.canvas.create_text((x_start + x_end)/2, y - 5, text="Target", fill="#e63946", font=("Arial", 8, "bold"))
                        
            current_y_idx += num_tracks
            
        total_h = y_offset + current_y_idx * spacing + 50
        self.canvas.config(scrollregion=(0, 0, width + 100, total_h))
        self._last_loaded_query_for_graphic = q_id
        self._last_loaded_hsp_for_graphic = selected_hsp

    def _update_alignment(self):
        q_id = self.active_query_var.get()
        if not q_id: return
        
        selected_hsp = self.selected_hsps.get(q_id)
        g_idx = self.gene_indices.get(q_id, 0)
        if getattr(self, "_last_loaded_query_for_align", None) == q_id and \
           getattr(self, "_last_loaded_hsp_for_align", None) == selected_hsp and \
           getattr(self, "_last_loaded_gene_idx_for_align", None) == g_idx:
            return

        self.text.config(state="normal")
        self.text.delete("1.0", "end")
        
        q = [q for q in self.parsed_queries if q["query_id"] == q_id][0]
        if q.get("no_hits") or not q.get("hits"):
            self.gene_lbl.config(text="No Matches")
            self.text.insert("end", f"({self.main_app.t('msg_not_found')})")
            self.text.config(state="disabled")
            self._last_loaded_query_for_align = q_id
            self._last_loaded_hsp_for_align = selected_hsp
            self._last_loaded_gene_idx_for_align = g_idx
            return
            
        hits = q["hits"]
        unique_genes = list(dict.fromkeys(h["subject_id"] for h in hits))
        
        g_idx = self.gene_indices.get(q_id, 0)
        if g_idx >= len(unique_genes):
            g_idx = 0
            self.gene_indices[q_id] = 0
            
        active_gene = unique_genes[g_idx]
        self.gene_lbl.config(text=f"Gene {g_idx+1}/{len(unique_genes)}: {active_gene}")
        
        gene_hsps = [h for h in hits if h["subject_id"] == active_gene]
        selected_hsp = self.selected_hsps.get(q_id)
        
        for idx, hsp in enumerate(gene_hsps):
            hsp_idx = hsp.get("hsp_index", 1)
            is_selected = (selected_hsp == hsp)
            
            self.text.insert("end", f"=== HSP {hsp_idx} Alignment (Score: {hsp['score_bits']} bits, Ident: {hsp['identity']}) ===   ", "header")
            
            btn_text = self.main_app.t("primer_btn_selected_target") if is_selected else self.main_app.t("primer_btn_set_target")
            btn = ttk.Button(self.text, text=btn_text, width=12, command=lambda h=hsp: self._set_target_hsp(h))
            if is_selected:
                btn.config(state="disabled")
            self.text.window_create("end", window=btn)
            
            self.text.insert("end", "\n\n")
            self.text.insert("end", hsp["alignment_text"] + "\n\n")
            
        self.text.config(state="disabled")
        self._last_loaded_query_for_align = q_id
        self._last_loaded_hsp_for_align = selected_hsp
        self._last_loaded_gene_idx_for_align = g_idx

    def _on_start_primer_design(self):
        design_mode = self.design_mode_combo.get()
        is_sgrna_mode = (design_mode == self.main_app.t("primer_design_mode_sgrna") or design_mode == "sgRNA 设计" or design_mode == "sgRNA Design")
        
        product_mode = self.product_mode_combo.get()
        unlimited_product = (product_mode == self.main_app.t("primer_product_mode_unlimited"))
        is_relative = (product_mode == self.main_app.t("primer_product_mode_rel"))
        
        try:
            min_tm = float(self.min_tm_var.get()) if not is_sgrna_mode else 0.0
            opt_tm = float(self.opt_tm_var.get()) if not is_sgrna_mode else 0.0
            max_tm = float(self.max_tm_var.get()) if not is_sgrna_mode else 0.0
            min_gc = float(self.min_gc_var.get())
            max_gc = float(self.max_gc_var.get())
            min_len = int(self.min_len_var.get())
            max_len = int(self.max_len_var.get())
            
            if is_sgrna_mode:
                min_product_offset = 0
                max_product_offset = 0
                flank_len = int(self.flank_len_var.get())
                max_dimer = 99
                max_tm_diff = 99.0
            elif unlimited_product:
                min_product_offset = 0
                max_product_offset = 0
                flank_len = int(self.flank_len_var.get())
                max_dimer = int(self.max_dimer_var.get())
                max_tm_diff = 99.0
            else:
                min_product_offset = int(self.min_product_var.get())
                max_product_offset = int(self.max_product_var.get())
                flank_len = int(self.flank_len_var.get())
                max_dimer = int(self.max_dimer_var.get())
                max_tm_diff = float(self.max_tm_diff_var.get())
        except ValueError:
            messagebox.showerror(self.main_app.t("run_status_fail"), "Please enter valid numeric parameters.")
            return
            
        run_specificity = self.enable_specificity_var.get()
        spec_db_val = self.spec_db_var.get().strip()
        spec_db = self._db_display_map.get(spec_db_val, spec_db_val)
        if run_specificity and not spec_db:
            messagebox.showerror(self.main_app.t("run_status_fail"), self.main_app.t("msg_run_no_db"))
            return
            
        self._is_cancelled = False
        self._proc_store = []
        self.btn_start.config(state="disabled")
        self.btn_stop_design.config(state="normal")
        self.progress.start(10)
        self.status_var.set(self.main_app.t("primer_design_running" if run_specificity else "primer_design_only_running"))
        
        db_val = self.mapping_db_var.get().strip() if hasattr(self, "mapping_db_var") else ""
        db_prefix = self._db_display_map.get(db_val, db_val)
        if not db_prefix:
            db_prefix = getattr(self.main_app, "_current_db_prefix", "")
            
        try:
            config_data = load_all_config_data()
            if "primer_params" not in config_data or not isinstance(config_data["primer_params"], dict):
                config_data["primer_params"] = {}
                
            p_mode_str = "unlimited" if unlimited_product else ("relative" if is_relative else "absolute")
            config_data["primer_params"].update({
                "min_tm": str(min_tm),
                "opt_tm": str(opt_tm),
                "max_tm": str(max_tm),
                "min_gc": str(min_gc),
                "max_gc": str(max_gc),
                "min_len": str(min_len),
                "max_len": str(max_len),
                "min_product_offset": str(min_product_offset),
                "max_product_offset": str(max_product_offset),
                "flank_len": str(flank_len),
                "max_dimer": str(max_dimer),
                "max_tm_diff": str(max_tm_diff),
                "enable_specificity": "1" if run_specificity else "0",
                "product_mode": p_mode_str,
                "high_risk_threshold": self.high_risk_threshold_var.get(),
                "max_3end_gc": self.max_3end_gc_var.get(),
            })
            save_all_config_data(config_data)
        except Exception as e:
            logger.error(f"Failed to save primer design parameters: {e}")
            
        self.main_app.last_primer_params = {
            "min_tm": min_tm,
            "opt_tm": opt_tm,
            "max_tm": max_tm,
            "min_gc": min_gc,
            "max_gc": max_gc,
            "min_len": min_len,
            "max_len": max_len,
            "min_product_offset": min_product_offset,
            "max_product_offset": max_product_offset,
            "flank_len": flank_len,
            "max_dimer": max_dimer,
            "max_tm_diff": max_tm_diff,
            "run_specificity": run_specificity,
            "max_3end_gc": int(self.max_3end_gc_var.get()) if self.max_3end_gc_var.get().strip().isdigit() else 3,
            "spec_db": spec_db,
            "db_prefix": db_prefix,
            "product_mode": product_mode,
            "unlimited_product": unlimited_product,
            "is_sgrna_mode": is_sgrna_mode,
            "is_relative": is_relative,
            "query_f_ranges": dict(self.query_f_ranges),
            "query_r_ranges": dict(self.query_r_ranges),
            "selected_hsps": dict(self.selected_hsps),
            "parsed_queries": list(self.parsed_queries),
        }

        def run_design_thread():
            try:
                designed_data = []
                all_rust_logs = []  # Accumulate all Rust stderr for raw output display
                
                import json
                import subprocess
                import shutil
                import threading
                
                rust_bin = detect_rust_binary()
                if not rust_bin:
                    raise FileNotFoundError("primer-designer binary not found!")
                
                def run_rust_cli(args):
                    proc = subprocess.Popen(
                        [rust_bin] + args,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        bufsize=1,
                        universal_newlines=True
                    )
                    if self._proc_store is not None:
                        self._proc_store.append(proc)
                        
                    stderr_lines = []
                    def read_stderr():
                        for line in proc.stderr:
                            line_str = line.strip()
                            if line_str:
                                logger.info(f"[Rust] {line_str}")
                                stderr_lines.append(line)
                                all_rust_logs.append(line)
                                self.after(0, lambda msg=line_str: self.status_var.set(msg))
                    
                    t = threading.Thread(target=read_stderr)
                    t.start()
                    
                    stdout = proc.stdout.read()
                    t.join()
                    proc.wait()
                    
                    if self._proc_store is not None and proc in self._proc_store:
                        self._proc_store.remove(proc)
                    if proc.returncode != 0:
                        err_msg = "".join(stderr_lines)
                        raise RuntimeError(f"Rust CLI failed with exit code {proc.returncode}: {err_msg}")
                    return stdout

                for q_idx, q in enumerate(self.parsed_queries):
                    if self._is_cancelled:
                        return
                    q_id = q["query_id"]
                    hsp = self.selected_hsps.get(q_id)
                    query_seq = self.main_app.current_query_seqs.get(q_id, "")
                    if hsp:
                        subject_id = hsp["subject_id"]
                        coords = extract_sbjct_range(hsp["alignment_text"])
                        if not coords:
                            continue
                        sbjct_start, sbjct_end = coords
                        sbjct_min = min(sbjct_start, sbjct_end)
                        sbjct_max = max(sbjct_start, sbjct_end)
                        hsp_len = sbjct_max - sbjct_min + 1
                        q_start_pos = hsp.get("q_start", 1)
                        q_end_pos = hsp.get("q_end", q.get("query_length", len(query_seq)))
                        try:
                            context = prepare_primer_template_context(
                                db_prefix, subject_id, sbjct_start, sbjct_end,
                                query_seq, q_start_pos, q_end_pos, flank_len,
                            )
                        except Exception as err:
                            logger.error(f"Error preparing primer template sequences: {err}", exc_info=True)
                            continue
                    else:
                        subject_id = q_id
                        context = prepare_sequence_primer_context(q_id, query_seq)
                        if not context:
                            continue
                        hsp_len = context["query_length"]
                        sbjct_min, sbjct_max = 1, hsp_len
                        sbjct_start, sbjct_end = 1, hsp_len

                    if is_relative:
                        min_product = max(10, hsp_len + min_product_offset)
                        max_product = max(min_product, hsp_len + max_product_offset)
                    else:
                        min_product = min_product_offset
                        max_product = max(min_product, max_product_offset)
                    if not context:
                        continue

                    template_seq = context["template_seq"]
                    target_start = context["target_start"]
                    target_end = context["target_end"]
                    all_segments = context["all_segments"]
                    start_extract = context["start_extract"]
                    end_extract = context["end_extract"]
                    q_start_pos = context["q_start_pos"]
                    q_end_pos = context["q_end_pos"]
                    query_length = context["query_length"]
     
                    if not template_seq:
                        continue
                        
                    f_range_low, f_range_high = self.query_f_ranges.get(q_id, (-flank_len, q_start_pos - 1))
                    r_range_low, r_range_high = self.query_r_ranges.get(q_id, (q_end_pos, query_length + flank_len))
                    
                    f_start_template = map_query_rel_to_template(f_range_low, q_start_pos, query_length, target_start, len(template_seq))
                    f_end_template = map_query_rel_to_template(f_range_high, q_start_pos, query_length, target_start, len(template_seq))
                    r_start_template = map_query_rel_to_template(r_range_low, q_start_pos, query_length, target_start, len(template_seq))
                    r_end_template = map_query_rel_to_template(r_range_high, q_start_pos, query_length, target_start, len(template_seq))
                    
                    design_stats = {}
                    
                    # 1. Write configuration JSON
                    mode_str = "sgrna" if is_sgrna_mode else ("unlimited" if unlimited_product else "pairs")
                    config_data = {
                        "sequence": template_seq,
                        "mode": mode_str,
                        "min_len": min_len,
                        "max_len": max_len,
                        "min_tm": min_tm,
                        "opt_tm": opt_tm,
                        "max_tm": max_tm,
                        "min_gc": min_gc,
                        "max_gc": max_gc,
                        "max_dimer": max_dimer,
                        "min_product": min_product,
                        "max_product": max_product,
                        "max_tm_diff": max_tm_diff,
                        "target_start": target_start,
                        "target_end": target_end,
                        "f_range": [f_start_template, f_end_template],
                        "r_range": [r_start_template, r_end_template],
                        "target_in_seg": self.target_in_seg_var.get() if is_sgrna_mode else None,
                        "run_specificity": run_specificity,
                        "target_subject_id": subject_id,
                        "start_extract": start_extract,
                        "end_extract": end_extract,
                        "sbjct_min": sbjct_min,
                        "sbjct_max": sbjct_max,
                        "db_path": spec_db,
                        "high_risk_threshold": int(self.high_risk_threshold_var.get()),
                        "max_3end_gc": int(self.max_3end_gc_var.get()) if self.max_3end_gc_var.get().strip().isdigit() else 3
                    }

                    tmp_dir = tempfile.gettempdir()
                    config_path = os.path.join(tmp_dir, f"pd_input_{q_id}.json")
                    results_path = os.path.join(tmp_dir, f"pd_results_{q_id}.json")

                    valid_sgrnas = []
                    valid_forward = []
                    valid_reverse = []
                    valid_pairs = []

                    try:
                        with open(config_path, "w", encoding="utf-8") as f:
                            json.dump(config_data, f, indent=4)

                        blastn_bin = shutil.which("blastn") or "blastn"
                        run_rust_cli([
                            "design",
                            "--input", config_path,
                            "--output", results_path,
                            "--blastn-path", blastn_bin
                        ])

                        # Load final results from Rust JSON
                        with open(results_path, "r", encoding="utf-8") as f:
                            raw_results = json.load(f)
                        raw_results = normalize_rust_design_results(raw_results, mode_str)

                        # Post-process coordinates in Python
                        if is_sgrna_mode:
                            valid_sgrnas = raw_results
                            for sg in valid_sgrnas:
                                sub_start, start_abs = map_template_index_to_absolute(sg["start"], all_segments)
                                sub_end, end_abs = map_template_index_to_absolute(sg["end"] - 1, all_segments)
                                sg["start_abs"] = format_absolute_coord(sub_start, start_abs, subject_id)
                                sg["end_abs"] = format_absolute_coord(sub_end, end_abs, subject_id)
                        elif unlimited_product:
                            valid_forward = raw_results.get("forward", [])
                            valid_reverse = raw_results.get("reverse", [])
                            for p in valid_forward:
                                sub_start, start_abs = map_template_index_to_absolute(p["start"], all_segments)
                                sub_end, end_abs = map_template_index_to_absolute(p["end"] - 1, all_segments)
                                p["start_abs"] = format_absolute_coord(sub_start, start_abs, subject_id)
                                p["end_abs"] = format_absolute_coord(sub_end, end_abs, subject_id)
                            for p in valid_reverse:
                                sub_start, start_abs = map_template_index_to_absolute(p["start"], all_segments)
                                sub_end, end_abs = map_template_index_to_absolute(p["end"] - 1, all_segments)
                                p["start_abs"] = format_absolute_coord(sub_start, start_abs, subject_id)
                                p["end_abs"] = format_absolute_coord(sub_end, end_abs, subject_id)
                        else:
                            valid_pairs = raw_results
                            for idx, pair in enumerate(valid_pairs):
                                sub_F_start, f_start_abs = map_template_index_to_absolute(pair["F_start"], all_segments)
                                sub_F_end, f_end_abs = map_template_index_to_absolute(pair["F_end"] - 1, all_segments)
                                sub_R_start, r_start_abs = map_template_index_to_absolute(pair["R_start"], all_segments)
                                sub_R_end, r_end_abs = map_template_index_to_absolute(pair["R_end"] - 1, all_segments)
                                pair["F_start_abs"] = format_absolute_coord(sub_F_start, f_start_abs, subject_id)
                                pair["F_end_abs"] = format_absolute_coord(sub_F_end, f_end_abs, subject_id)
                                pair["R_start_abs"] = format_absolute_coord(sub_R_start, r_start_abs, subject_id)
                                pair["R_end_abs"] = format_absolute_coord(sub_R_end, r_end_abs, subject_id)
                                
                                # Setup off-targets
                                pair["off_target_sites"] = pair.get("off_target_sites", 0)
                                pair["off_targets"] = pair.get("off_targets", [])

                        # Read and clean up the temp blast.txt file
                        blast_raw_output_data = ""
                        blast_txt_path = results_path + ".blast.txt"
                        if os.path.exists(blast_txt_path):
                            try:
                                with open(blast_txt_path, "r", encoding="utf-8") as f_b:
                                    blast_raw_output_data = f_b.read()
                                os.remove(blast_txt_path)
                            except Exception as eb:
                                logger.error(f"Error reading/removing blast raw output file: {eb}")
                    finally:
                        # Clean up temp files
                        for path in [config_path, results_path]:
                            if os.path.exists(path):
                                try: os.remove(path)
                                except Exception: pass
                        
                    designed_data.append({
                        "query_idx": q_idx,
                        "query_id": q_id,
                        "query_seq": self.main_app.current_query_seqs.get(q_id, ""),
                        "target_subject_id": subject_id,
                        "start_extract": start_extract,
                        "end_extract": end_extract,
                        "target_start_abs": sbjct_min,
                        "target_end_abs": sbjct_max,
                        "strand": "+" if sbjct_start <= sbjct_end else "-",
                        "template_len": len(template_seq),
                        "target_start_rel": target_start,
                        "target_end_rel": target_end,
                        "design_stats": design_stats,
                        "blast_raw_output": blast_raw_output_data,
                        "all_segments": [
                            {
                                "subject_id": seg["subject_id"],
                                "start_coord": seg["start_coord"],
                                "end_coord": seg["end_coord"],
                                "strand": seg["strand"],
                                "length": seg["length"]
                            } for seg in all_segments
                        ],
                        "is_sgrna": is_sgrna_mode,
                        "is_unlimited": unlimited_product,
                        "high_risk_threshold": int(self.high_risk_threshold_var.get()),
                        "sgrnas": valid_sgrnas,
                        "forward_primers": valid_forward,
                        "reverse_primers": valid_reverse,
                        "pairs": valid_pairs
                    })

                if self._is_cancelled:
                    return

                # Generate detailed alignment text report for raw output tab
                report_lines = []
                report_lines.append("\n" + "="*80 + "\n")
                report_lines.append("          PRIMER DESIGN & SPECIFICITY BLAST ALIGNMENT REPORT\n")
                report_lines.append("="*80 + "\n\n")
                
                for item in designed_data:
                    q_id = item.get("query_id", "unknown")
                    report_lines.append(f"Query: {q_id}\n")
                    if item.get("is_sgrna"):
                        for sg_idx, sg in enumerate(item.get("sgrnas", [])):
                            report_lines.append(f"  sgRNA {sg_idx+1}: 5'-{sg['seq']}-3'  PAM: {sg['pam']}  Tm: {sg['tm']:.1f} C\n")
                            for h_idx, h in enumerate(sg.get("hits", [])):
                                report_lines.append(f"    Hit {h_idx+1}: {h.get('subject_id','?')} {h.get('sstart','?')}-{h.get('send','?')} Ident: {h.get('pident','?')}% Score: {h.get('bitscore','?')}\n")
                    elif item.get("is_unlimited"):
                        report_lines.append("  Upstream Primers:\n")
                        for idx, p in enumerate(item.get("forward_primers", [])):
                            report_lines.append(f"    UP {idx+1}: 5'-{p['seq']}-3'  Tm: {p['tm']:.1f} C\n")
                            for h_idx, h in enumerate(p.get("hits", [])):
                                report_lines.append(f"      Hit {h_idx+1}: {h.get('subject_id','?')} {h.get('sstart','?')}-{h.get('send','?')} Ident: {h.get('pident','?')}% Score: {h.get('bitscore','?')}\n")
                        report_lines.append("  Downstream Primers:\n")
                        for idx, p in enumerate(item.get("reverse_primers", [])):
                            report_lines.append(f"    DN {idx+1}: 5'-{p['seq']}-3'  Tm: {p['tm']:.1f} C\n")
                            for h_idx, h in enumerate(p.get("hits", [])):
                                report_lines.append(f"      Hit {h_idx+1}: {h.get('subject_id','?')} {h.get('sstart','?')}-{h.get('send','?')} Ident: {h.get('pident','?')}% Score: {h.get('bitscore','?')}\n")
                    else:
                        for idx, pair in enumerate(item.get("pairs", [])):
                            report_lines.append(f"  Pair {idx+1} (Product Size: {pair['product_len']} bp):\n")
                            report_lines.append(f"    Forward: 5'-{pair['F_seq']}-3'  Tm: {pair['F_tm']:.1f} C  GC: {pair['F_gc']:.1f}%\n")
                            report_lines.append(f"    Reverse: 5'-{pair['R_seq']}-3'  Tm: {pair['R_tm']:.1f} C  GC: {pair['R_gc']:.1f}%\n")
                            
                            f_hits = pair.get("F_hits", [])
                            if f_hits:
                                report_lines.append("    Forward Hits Alignments:\n")
                                for h_idx, h in enumerate(f_hits):
                                    formatted_h = format_alignment_hit(h, "Forward", pair["F_len"])
                                    report_lines.append(f"      Hit {h_idx+1}:\n" + "\n".join("      " + l for l in formatted_h.splitlines()) + "\n")
                            r_hits = pair.get("R_hits", [])
                            if r_hits:
                                report_lines.append("    Reverse Hits Alignments:\n")
                                for h_idx, h in enumerate(r_hits):
                                    formatted_h = format_alignment_hit(h, "Reverse", pair["R_len"])
                                    report_lines.append(f"      Hit {h_idx+1}:\n" + "\n".join("      " + l for l in formatted_h.splitlines()) + "\n")
                
                # 拼接所有的真实 BLAST Tabular 原始输出
                blast_raw_combined = []
                blast_raw_combined.append("qseqid\tsseqid\tpident\tlength\tmismatch\tgaps\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tqlen\tnident\tqseq\tsseq\n")
                
                for item in designed_data:
                    raw_text = item.get("blast_raw_output", "")
                    if raw_text.strip():
                        blast_raw_combined.append(raw_text)
                
                real_blast_raw = "".join(blast_raw_combined)
                
                rust_stderr = "".join(all_rust_logs) if all_rust_logs else self.main_app.t("primer_design_rust_done")
                combined_output = real_blast_raw + "\n\n" + "="*80 + "\n          RUST LOGS & ALIGNMENT SUMMARY\n" + "="*80 + "\n\n" + rust_stderr + "\n" + "".join(report_lines)
                self.after(0, lambda: self._on_design_complete(designed_data, combined_output))
            except Exception as e:
                if self._is_cancelled:
                    return
                err_str = str(e)
                def handle_err():
                    self.btn_start.config(state="normal")
                    self.btn_stop_design.config(state="disabled")
                    self.progress.stop()
                    self.status_var.set(f"Error: {err_str}")
                    self.lift()
                    self.attributes("-topmost", True)
                    messagebox.showerror(self.main_app.t("run_status_fail"), f"Primer design failed:\n{err_str}", parent=self)
                    self.attributes("-topmost", False)
                self.after(0, handle_err)
                
        threading.Thread(target=run_design_thread, daemon=True).start()

    def _on_design_complete(self, designed_data, blast_output):
        if self._is_cancelled:
            return
            
        self.progress.stop()
        self.btn_stop_design.config(state="disabled")
        self.btn_start.config(state="normal")
        
        has_primers = False
        for item in designed_data:
            if item.get("is_sgrna"):
                if len(item.get("sgrnas", [])) > 0:
                    has_primers = True
            elif item.get("is_unlimited"):
                if len(item.get("forward_primers", [])) > 0 or len(item.get("reverse_primers", [])) > 0:
                    has_primers = True
            else:
                if len(item.get("pairs", [])) > 0:
                    has_primers = True
                    
        if not has_primers:
            timed_out = any(item.get("design_stats", {}).get("timed_out") for item in designed_data)
            def handle_no_primers():
                self.btn_start.config(state="normal")
                self.btn_stop_design.config(state="disabled")
                self.progress.stop()
                self.status_var.set("Primer design timed out." if timed_out else "No primers designed.")
                self.lift()
                self.attributes("-topmost", True)
                messagebox.showwarning(
                    self.main_app.t("primer_design_timeout_title" if timed_out else "primer_design_failed_title"),
                    self.main_app.t("primer_design_timeout_msg" if timed_out else "primer_design_failed_msg"),
                    parent=self
                )
                self.attributes("-topmost", False)
            self.after(0, handle_no_primers)
            return
            

                
        self.main_app.is_primer_design_project = True
        self.main_app.primer_design_results = designed_data
        self.main_app.last_raw_output = blast_output or "No primer specificity BLAST performed."
        self.main_app._populate_results()
        self.main_app.notebook.select(self.main_app.tab_result)
        self.main_app.right_notebook.select(self.main_app.summary_tab)
        self.main_app._set_raw_text_content(blast_output or "No specificity check BLAST results.")
        
        self.destroy()

    def _on_stop_primer_design(self):
        self._is_cancelled = True
        if self._proc_store:
            for proc in self._proc_store:
                try:
                    proc.kill()
                except Exception:
                    pass
        self.btn_start.config(state="normal")
        self.btn_stop_design.config(state="disabled")
        self.status_var.set("Primer design cancelled.")
        self.progress.stop()

    def _on_dialog_close(self):
        self._on_stop_primer_design()
        self.destroy()



def get_install_help_text(lang):
    if lang == "zh":
        return """如何安装 NCBI BLAST+\n=======================\nWindows：\n  1. 打开 https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/\n  2. 下载并安装 ncbi-blast-2.xx.x+-x64-win64.exe\n  3. 将安装目录下的 bin 文件夹加入系统环境变量 PATH\nmacOS：\n  brew install blast\nLinux (Ubuntu/Debian)：\n  sudo apt-get update && sudo apt-get install ncbi-blast+\n"""
    else:
        return """How to Install NCBI BLAST+\n===========================\nWindows:\n  1. Go to https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/\n  2. Download and install ncbi-blast-2.xx.x+-x64-win64.exe\n  3. Add the 'bin' folder in the installation directory to your system PATH environment variable.\nmacOS:\n  brew install blast\nLinux (Ubuntu/Debian):\n  sudo apt-get update && sudo apt-get install ncbi-blast+\n"""

# =========================================================
# Application Entry: Integrate script parameter execution support / 启动执行区：集成脚本参数支持
# =========================================================

def main():
    # Keep CLI options small because most workflow settings live in the GUI. / CLI 选项保持精简，大多数流程设置由 GUI 管理。
    parser = argparse.ArgumentParser(description="Local BLAST GUI High-throughput Reborn Utility")
    parser.add_argument('--loglevel', default=None, choices=['DEBUG', 'INFO', 'WARNING', 'ERROR'],
                        help="Initial filtering threshold for the standard English logging engine.")
    parser.add_argument('--logfile', default=None,
                        help="Path to the file where logs will be written.")
    parser.add_argument('--config', default=None,
                        help="Path to the config file (default: local_blast_dbs/config.json next to the script).")
    args = parser.parse_args()
    
    global CONFIG_FILE_PATH
    if args.config:
        CONFIG_FILE_PATH = os.path.abspath(args.config)
    else:
        config_dir = os.path.dirname(CONFIG_FILE_PATH)
        ensure_local_db_dir(config_dir)

    config = load_config()
    
    # CLI overrides config, and config falls back to INFO. / CLI 优先于配置文件，配置缺省时使用 INFO。
    config_level = config.get("loglevel", "INFO")
    level_name = args.loglevel if args.loglevel is not None else config_level
    numeric_level = getattr(logging, level_name.upper(), logging.INFO)
    
    # CLI logfile path overrides persisted logfile configuration. / CLI 日志文件路径优先于持久化配置。
    logfile_path = args.logfile if args.logfile is not None else config.get("logfile", "")
    setup_file_logger(logfile_path)
    
    try:
        app = BlastGUI(default_level=numeric_level)
        app.mainloop()
    except Exception:
        traceback.print_exc()
        input("An error occurred. Press Enter to exit...")

if __name__ == "__main__":
    main()
