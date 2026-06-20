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
        "run_start_btn": "Start BLAST",
        "run_stop_btn": "Stop BLAST",
        "run_log_label": "Run Log:",
        "run_status_ready": "Ready",
        "run_status_running": "Running {prog}...",
        "run_status_cancel": "BLAST cancelled",
        "run_status_fail": "BLAST failed",
        "run_status_done": "Done, results loaded in 'View Results' tab",
        "remote_warn_title": "Remote BLAST Warning",
        "remote_warn_msg": "You selected NCBI Remote BLAST.\n\nNote: This will send your sequence to NCBI servers and queue it.\nIt may take MINS or HOURS. Continue?",
        "msg_remote_db_err": "Remote DB name (e.g. nr, nt) is required for remote BLAST.",
        "msg_enter_query": "Please enter query sequence.",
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
        # New keys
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
    },
    "zh": {
        "title": "本地 BLAST 图形界面工具",
        "menu_file": "文件",
        "menu_save_project": "保存当前比对项目",
        "menu_load_project": "加载比对项目",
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
        "run_start_btn": "开始比对 (BLAST)",
        "run_stop_btn": "停止比对",
        "run_log_label": "运行日志：",
        "run_status_ready": "就绪",
        "run_status_running": "正在运行 {prog}...",
        "run_status_cancel": "比对已手动取消",
        "run_status_fail": "比对失败",
        "run_status_done": "完成，结果已加载至“查看结果”标签",
        "remote_warn_title": "远程比对警告",
        "remote_warn_msg": "您勾选了【使用 NCBI 远程比对】。\n\n注意：这可能需要花费【数十分钟甚至数小时】，是否确定继续？",
        "msg_remote_db_err": "使用远程比对时必须填写远程库名（如 nr, nt）",
        "msg_enter_query": "请输入查询序列",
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
        "msg_save_project_title": "保存比对项目",
        "msg_load_project_title": "加载比对项目",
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
        # New keys
        "del_db_title": "删除数据库",
        "del_db_msg": "数据库 \"{name}\" 是由本程序构建的。\n您是要【删除全部物理索引文件】并移除记录，还是【仅从历史中删除记录】（保留物理文件）？",
        "del_db_yes": "是 (连同物理文件一起删除)",
        "del_db_record": "仅删除记录",
        "del_db_cancel": "取消",
        "msg_invalid_blast_fmt": "无效的 BLAST 输出格式。需要标准的成对比对文本输出格式 (-outfmt 0)。",
        "msg_load_raw_fail": "载入原始比对输出失败: {err}",
        "msg_save_project_fail": "保存比对项目失败: {err}",
        "msg_load_project_fail": "加载比对项目失败: {err}",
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
        # Reserved hook: For any hardcoded Chinese logs in the future, perform translation or cleaning here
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

# Initialize the root logger
logger = logging.getLogger("BlastGUI")
logger.setLevel(logging.INFO)

# Set up console handler (forcing English identifiers)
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

# =========================================================
# Selectable UI Components / 可选择的界面组件
# =========================================================

class SelectableMessageDialog(tk.Toplevel):
    def __init__(self, parent, title, message, is_error=False):
        super().__init__(parent)
        self.title(title)
        self.geometry("500x250")
        self.minsize(380, 160)
        self.transient(parent)
        self.grab_set()
        
        # Center relative to parent
        self.update_idletasks()
        pw = parent.winfo_width()
        ph = parent.winfo_height()
        px = parent.winfo_rootx()
        py = parent.winfo_rooty()
        w = self.winfo_width()
        h = self.winfo_height()
        x = px + (pw - w) // 2
        y = py + (ph - h) // 2
        self.geometry(f"+{x}+{y}")
        
        content_frm = ttk.Frame(self, padding=15)
        content_frm.pack(fill="both", expand=True)
        
        symbol_lbl = ttk.Label(content_frm, text="❌" if is_error else "ℹ️", font=("Arial", 28))
        symbol_lbl.pack(side="left", anchor="n", padx=(0, 15))
        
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
        
        # Trace variable changes to dynamically update width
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
    if table_id == 2:  # Vertebrate Mitochondrial
        code.update({'AGA': '_', 'AGG': '_', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 3:  # Yeast Mitochondrial
        code.update({'ATA': 'M', 'TGA': 'W', 'CTA': 'T', 'CTC': 'T', 'CTG': 'T', 'CTT': 'T'})
    elif table_id == 4:  # Mold, Protozoan, Coelenterate Mitochondrial and Mycoplasma/Spiroplasma
        code.update({'TGA': 'W'})
    elif table_id == 5:  # Invertebrate Mitochondrial
        code.update({'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 6:  # Ciliate, Dasycladacean and Hexamita Nuclear
        code.update({'TAA': 'Q', 'TAG': 'Q'})
    elif table_id == 9:  # Echinoderm and Flatworm Mitochondrial
        code.update({'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 10:  # Euplotid Nuclear
        code.update({'TGA': 'C'})
    elif table_id == 11:  # Bacterial, Archaeal and Plant Plastid
        pass  # Same as Standard
    elif table_id == 12:  # Alternative Yeast Nuclear
        code.update({'CTG': 'S'})
    elif table_id == 13:  # Ascidian Mitochondrial
        code.update({'AGA': 'G', 'AGG': 'G', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 14:  # Alternative Flatworm Mitochondrial
        code.update({'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W', 'TAA': 'Y'})
    elif table_id == 16:  # Chlorophycean Mitochondrial
        code.update({'TAG': 'L'})
    elif table_id == 21:  # Trematode Mitochondrial
        code.update({'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W', 'TAA': 'Y'})
    elif table_id == 22:  # Scenedesmus obliquus Mitochondrial
        code.update({'TCA': '_', 'TAG': 'L'})
    elif table_id == 23:  # Thraustochytrium Mitochondrial
        code.update({'TTA': '_'})
    elif table_id == 24:  # Rhabdopleuridae Mitochondrial
        code.update({'AGA': 'S', 'AGG': 'K', 'ATA': 'M', 'TGA': 'W'})
    elif table_id == 25:  # Candidate Division SR1 and Gracilibacteria
        code.update({'TGA': 'G'})
    elif table_id == 26:  # Pachysolen tannophilus Nuclear
        code.update({'CTG': 'A'})
    elif table_id == 27:  # Karyorelict Nuclear
        code.update({'TAA': 'Q', 'TAG': 'Q', 'TGA': 'W'})
    elif table_id == 28:  # Condylostoma Nuclear
        code.update({'TAA': 'Q', 'TAG': 'Q', 'TGA': 'W'})
    elif table_id == 29:  # Mesodinium Nuclear
        code.update({'TAA': 'Y', 'TAG': 'Y'})
    elif table_id == 30:  # Peritrich Nuclear
        code.update({'TAA': 'E', 'TAG': 'E'})
    elif table_id == 31:  # Microsporidian Mitochondrial
        code.update({'TGA': 'W'})
    elif table_id == 33:  # Green Algal Mitochondrial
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
        return {"lang": "en", "loglevel": "INFO", "logfile": "", "db_records": []}
    try:
        with open(CONFIG_FILE_PATH, "r", encoding="utf-8") as f:
            data = json.load(f)
            if not isinstance(data, dict):
                data = {}
            if "lang" not in data: data["lang"] = "en"
            if "loglevel" not in data: data["loglevel"] = "INFO"
            if "logfile" not in data: data["logfile"] = ""
            if "db_records" not in data: data["db_records"] = []
            return data
    except Exception as e:
        logger.error(f"Failed to load config from {CONFIG_FILE_PATH}: {e}")
        return {"lang": "en", "loglevel": "INFO", "logfile": "", "db_records": []}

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
            item["prefix"] = prefix # Keep formatted in config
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
    return {"lang": data["lang"], "loglevel": data["loglevel"], "logfile": data["logfile"]}

def save_config(key, value):
    data = load_all_config_data()
    if key == "lang":
        data["lang"] = value
    elif key == "loglevel":
        data["loglevel"] = value
    elif key == "logfile":
        data["logfile"] = format_path(value)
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

def run_command(cmd_list, timeout=None, proc_store=None):
    """Asynchronously stream process output to logs at appropriate log levels / 通过系统标准流，将进程流以不同的日志级别异步输出"""
    cmd_str = " ".join(str(x) for x in cmd_list)
    logger.info(f"Executing external command: {cmd_str}")
    
    out_lines, err_lines = [], []
    
    def read_stdout(stream):
        try:
            for line in stream:
                out_lines.append(line)
                # Asynchronously dispatch stdout to DEBUG log level
                logger.debug(f"[BLAST STDOUT] {line.rstrip()}")
        except Exception:
            pass

    def read_stderr(stream):
        try:
            for line in stream:
                err_lines.append(line)
                # Dispatch external tool stderr to WARNING level for visibility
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
    seq = seq.upper().strip()
    seq = re.sub(r"[^ACGTUN]", "", seq)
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
    
    mapping = str.maketrans("ATGCN", "TACGN")
    rev_seq = seq.translate(mapping)[::-1]
    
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
        
        # Center dialog
        self.update_idletasks()
        width = self.winfo_width()
        height = self.winfo_height()
        x = parent.winfo_rootx() + (parent.winfo_width() // 2) - (width // 2)
        y = parent.winfo_rooty() + (parent.winfo_height() // 2) - (height // 2)
        self.geometry(f"+{x}+{y}")
        
        self.result = "cancel"
        
        lbl = ttk.Label(self, text=message, justify="left", wraplength=460)
        lbl.pack(fill="both", expand=True, padx=20, pady=20)
        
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
        self.wait_window(self)


# =========================================================
# Graphical User Interface Class / 图形界面类
# =========================================================

class BlastGUI(tk.Tk):
    def __init__(self, default_level=logging.INFO):
        super().__init__()
        
        # Apply initial configurations and multilingual support
        self.app_config = load_config()
        self.lang = self.app_config.get("lang", "en")
        
        self.title(self.t("title"))
        self.geometry("1020x750")
        self.minsize(920, 650)

        # Tkinter reactive state binding variables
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

        # Persistent path, param and status variables to survive refresh/language switch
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

        # Temporary Data Cache Buffer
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

        # Initialize Control Flow UI Components
        self._build_menu()
        self._build_layout()

        # [Core Assembly]: Register custom Handler to stream log updates into the scrolled log widget / 【核心组装】：挂载特定 Handler 将实时日志完美推送到刚才初始化的滚动日志框内
        self.tk_handler = TkinterLogHandler(self)
        self.tk_handler.setFormatter(logging.Formatter('[%(levelname)s] %(message)s'))
        logger.addHandler(self.tk_handler)

        # Apply default log level supplied by command line args
        self._update_log_level_state(default_level)

        logger.info("Application framework completely booted inside MainThread.")
        self._check_env_on_start()

        # Setup class-level Entry undo/redo mechanism
        def on_entry_focus(event):
            widget = event.widget
            if not hasattr(widget, "_undo_stack"):
                widget._undo_stack = [widget.get()]
                widget._redo_stack = []

        def on_entry_key(event):
            widget = event.widget
            if event.keysym in ("Control_L", "Control_R", "Shift_L", "Shift_R", "Alt_L", "Alt_R", "Meta_L", "Meta_R"):
                return
            if event.state & 0x4: # Control key is held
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

            # Setup class-level right-click context menu bindings
            self.bind_class(entry_cls, "<Button-3>", self._show_context_menu)
            self.bind_class(entry_cls, "<Button-2>", self._show_context_menu)

        self.bind_class("Text", "<Button-3>", self._show_context_menu)
        self.bind_class("Text", "<Button-2>", self._show_context_menu)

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
        # Focus on the widget first to show active selection color (blue)
        try: widget.focus_set()
        except Exception: pass

        menu = tk.Menu(widget, tearoff=0)

        # Check if the widget is editable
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

        # Check clipboard
        has_clipboard = False
        try:
            has_clipboard = bool(self.clipboard_get())
        except Exception:
            pass

        # Check undo/redo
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
        
        # Save to config if it's different from the loaded config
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

        # Re-translate current run status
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
        
        # File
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
        
        # Help
        help_btn = ttk.Menubutton(left_menu_frm, text=self.t("menu_help"))
        help_btn.pack(side="left", padx=5)
        help_menu = tk.Menu(help_btn, tearoff=0)
        help_menu.add_command(label=self.t("menu_install_help"), command=self._show_install_help)
        help_menu.add_command(label=self.t("menu_check_env"), command=self._check_env_manual)
        help_btn["menu"] = help_menu
        
        # Language
        lang_btn = ttk.Menubutton(self.menubar_frame, text=f"{self.t('menu_lang')}: {self.t('lang_name')}")
        lang_btn.pack(side="right", padx=10)
        lang_menu = tk.Menu(lang_btn, tearoff=0)
        lang_menu.add_command(label="English", command=lambda: self._change_lang("en"))
        lang_menu.add_command(label="简体中文", command=lambda: self._change_lang("zh"))
        lang_btn["menu"] = lang_menu

        # Log Level Filter Menu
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

    def show_error(self, title, message):
        logger.error(f"[{title}] {message}")
        SelectableMessageDialog(self, title, message, is_error=True)

    def show_info(self, title, message):
        logger.info(f"[{title}] {message}")
        SelectableMessageDialog(self, title, message, is_error=False)

    def _on_save_project(self):
        if not self.last_raw_output:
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
            if self.short_seq_mode_var.get() and has_primer:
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

    # ---------------- Tab1: Core Log Stream Mount Area / 核心日志流挂载区 ----------------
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

        # Core Improvement: (I18N dictionary has been moved to the top of the file for easier maintenance)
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
        code, out, err = run_command(cmd)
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
                # Try to ensure local_blast_dbs directory exists and has .gitignore containing '*'
                if not os.path.exists(local_db_dir):
                    os.makedirs(local_db_dir, exist_ok=True)
                gitignore_path = os.path.join(local_db_dir, ".gitignore")
                if not os.path.exists(gitignore_path):
                    with open(gitignore_path, "w", encoding="utf-8") as f:
                        f.write("*\n")
                # Try to create a unique subfolder inside local_blast_dbs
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

    def _on_db_history_selected(self, event):
        display_name = self.db_history_combo.get()
        if not display_name or display_name in (self.t("db_history_prompt"), self.t("db_history_none")): return
        info = getattr(self, "_db_info_map", {}).get(display_name)
        if not info: return
        prefix, is_created = info
        db_type = "nucl" if os.path.exists(prefix + ".nin") else "prot"
        self._current_db_prefix, self._current_db_type = prefix, db_type
        fmt_prefix = format_path(prefix)
        self.run_db_label_var.set(f"{fmt_prefix} ({self.t('db_type_label')} {db_type})")
        self.db_prefix_var.set(f"{fmt_prefix}  ({self.t('db_type_label')} {db_type})")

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

    # ---------------- Tab2: Run BLAST / 运行 BLAST ----------------
    def _build_tab_run(self, parent):
        pad = {"padx": 8, "pady": 6}
        db_frm = ttk.LabelFrame(parent, text=self.t("run_db_frm"))
        db_frm.pack(fill="x", **pad)
        # Line 1: Database Path
        path_frm = ttk.Frame(db_frm)
        path_frm.pack(fill="x", side="top", padx=8, pady=4)
        
        self.run_db_lbl = SelectableLabel(path_frm, textvariable=self.run_db_label_var, foreground="blue")
        self.run_db_lbl.pack(side="left", fill="x", expand=True)

        # Line 2: History Database Selection and Browse Button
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
        self.placeholder_text = ">my_query\nATCGATCGATCGATCGATCG"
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
        ttk.Button(tools_frm, text=self.t("run_clear_btn"), command=self._on_clear_query).pack(side="left", padx=2)

        self.run_btn = ttk.Button(parent, text=self.t("run_start_btn"), command=self._on_run_blast)
        self.run_btn.pack(pady=6)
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
        
        # Insert into query_text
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
        db_type = "nucl" if ext.lower() in (".nin", ".nsq", ".nhr") else "prot"
        self._current_db_prefix, self._current_db_type = prefix, db_type
        fmt_prefix = format_path(prefix)
        self.run_db_label_var.set(f"{fmt_prefix} ({self.t('db_type_label')} {db_type})")
        self.db_prefix_var.set(f"{fmt_prefix}  ({self.t('db_type_label')} {db_type})")
        save_db_record(prefix, is_created=False)
        self._refresh_db_history(prefix)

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
            if not content.startswith(">"): content = ">query\n" + content
            if not self._validate_fasta_content(content):
                self.show_error(self.t("msg_invalid_seq"), self.t("msg_invalid_seq"))
                return
            tmp_query_file = tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False, encoding="utf-8")
            tmp_query_file.write(content)
            tmp_query_file.close()
            query_path = tmp_query_file.name

            # Store the current queries for primer analysis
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

    # ---------------- Tab3: View Results / 查看结果 ----------------
    def _build_tab_result(self, parent):
        paned = ttk.PanedWindow(parent, orient="horizontal")
        paned.pack(fill="both", expand=True, padx=8, pady=8)

        left_frm = ttk.Frame(paned)
        paned.add(left_frm, weight=2)
        SelectableLabel(left_frm, text=self.t("res_hit_list")).pack(anchor="w")

        # Container frame for treeview and scrollbars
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
        align_tab = ttk.Frame(right_nb)
        raw_tab = ttk.Frame(right_nb)
        self.primer_tab = ttk.Frame(right_nb)
        right_nb.add(self.summary_tab, text=self.t("res_tab_graph"))
        right_nb.add(align_tab, text=self.t("res_tab_align"))
        right_nb.add(raw_tab, text=self.t("res_tab_raw"))
        right_nb.add(self.primer_tab, text=self.t("res_tab_primer"))
        right_nb.bind("<<NotebookTabChanged>>", self._on_right_tab_changed)

        self.canvas_frm = ttk.Frame(self.summary_tab)
        self.canvas_frm.pack(fill="both", expand=True)
        self.canvas_frm.rowconfigure(0, weight=0) # static header
        self.canvas_frm.rowconfigure(1, weight=1) # scrollable content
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

        hl_bar = ttk.Frame(align_tab)
        hl_bar.pack(fill="x", side="top", padx=4, pady=2)
        SelectableLabel(hl_bar, text=self.t("res_hl_label")).pack(side="left")
        ttk.Radiobutton(hl_bar, text=self.t("res_hl_mismatch"), variable=self.highlight_mode_var, value="mismatch", command=self._refresh_alignment_display).pack(side="left", padx=5)
        ttk.Radiobutton(hl_bar, text=self.t("res_hl_match"), variable=self.highlight_mode_var, value="match", command=self._refresh_alignment_display).pack(side="left", padx=5)
        self.copy_top_btn = ttk.Button(hl_bar, text=self.t("res_copy_sbjct"), command=self._copy_sbjct_sequence)
        self.copy_top_btn.pack(side="right", padx=4)

        self.align_text = scrolledtext.ScrolledText(align_tab, font=get_monospace_font(), wrap="none")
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
        ttk.Button(btn_frm, text=self.t("res_export_raw"), command=self._export_raw).pack(side="left", padx=4)
        ttk.Button(btn_frm, text=self.t("res_export_align"), command=self._export_alignment).pack(side="left", padx=4)
        ttk.Button(btn_frm, text=self.t("res_export_csv"), command=self._export_csv).pack(side="left", padx=4)
        ttk.Button(btn_frm, text=self.t("res_export_fasta"), command=self._export_all_subjects).pack(side="left", padx=4)
        SelectableLabel(btn_frm, textvariable=self.action_tips_var, foreground="#228B22").pack(side="right", padx=10)

    def _export_all_subjects(self):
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
        
        # reverse = True (descending -> down arrow ▼), reverse = False (ascending -> up arrow ▲)
        arrow = " ▲" if not reverse else " ▼"
        active_text = cols_map.get(col, "") + arrow
        self.result_tree.heading(col, text=active_text, command=lambda: self._sort_column(col, not reverse))

        top_items = self.result_tree.get_children("")
        def natural_sort_key(s):
            return [int(text) if text.isdigit() else text.lower() for text in re.split(r'(\d+)', s)]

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
        self.result_tree.delete(*self.result_tree.get_children())
        self.hit_map = {}
        self.gene_info_map = {}
        self.hit_to_gene_map = {}
        self.query_info_map = {}
        self._update_primer_tab_visibility()
        self._clear_alignment_ui()
        self.canvas.delete("all")
        self.canvas_rect_map = {}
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
            
            # Group valid_hits by subject_id (gene name)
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

        # Select first query node automatically if any exists to populate displays
        children = self.result_tree.get_children()
        if children:
            self.result_tree.selection_set(children[0])
            self._on_select_hit(None)

    def _on_select_hit(self, event):
        sel = self.result_tree.selection()
        if not sel: return
        iid = sel[0]
        
        # Check if the user is currently on the primer analysis tab
        is_primer_active = False
        if hasattr(self, "right_notebook") and hasattr(self, "primer_tab"):
            try:
                is_primer_active = (self.right_notebook.select() == str(self.primer_tab))
            except Exception:
                pass
                
        # Resolve query info and update primer tab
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
                    
        if hasattr(self, "primer_text"):
            self._update_primer_tab(query_id, hits)
        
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
            self._draw_graphical_summary(q_iid, highlight_hit_iid=iid)
            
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
        if not q_data or q_data["no_hits"]:
            self.canvas.delete("all")
            self.header_canvas.delete("all")
            return
        self.canvas.delete("all")
        self.header_canvas.delete("all")
        self.canvas_rect_map = {}
        selected_iid = self.result_tree.selection()[0] if self.result_tree.selection() else None

        # Reset zoom factor if drawing a different query
        if not hasattr(self, "current_drawn_query_iid") or self.current_drawn_query_iid != query_iid:
            self.canvas_zoom_factor = 1.0
        self.current_drawn_query_iid = query_iid

        hits = q_data["hits"]
        q_len = q_data["query_length"]
        if q_len <= 0: return

        self.update_idletasks()
        base_width = self.canvas.winfo_width() - 40
        if base_width < 100: base_width = 600
        
        zoom_factor = getattr(self, "canvas_zoom_factor", 1.0)
        width = base_width * zoom_factor
        margin_x, margin_y = 20, 30
        
        # Draw on static header canvas
        self.header_canvas.create_text(margin_x, 10, text=f"{self.t('res_col_query').split(' / ')[0]}: {q_data['query_id']} ({self.t('res_col_length')}: {q_len}) (Zoom: {int(zoom_factor*100)}%)", anchor="w", font=("Arial", 9, "bold"))
        self.header_canvas.create_rectangle(margin_x, margin_y, margin_x + width, margin_y + 8, fill="lightgray", outline="gray")
        
        steps = 5
        for i in range(steps + 1):
            x = margin_x + (i * width / steps)
            self.header_canvas.create_line(x, margin_y + 8, x, margin_y + 13)
            self.header_canvas.create_text(x, margin_y + 18, text=str(int(i * q_len / steps)), font=("Arial", 8))

        # Draw HSP lines on scrollable main canvas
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
                is_highlighted = True
            
            if is_highlighted:
                color, outline_color, rect_width = "magenta", "black", 2
            else:
                color = outline_color = self._get_score_color(hit["score_bits"])
                rect_width = 1
                
            rect_id = self.canvas.create_rectangle(x_start, y_offset, x_end, y_offset + bar_height, fill=color, outline=outline_color, width=rect_width, activeoutline="cyan", activewidth=2)
            self.canvas_rect_map[rect_id] = hit_iid
            info_text = f"Sbjct: {hit['subject_id']}\nScore: {hit['score_bits']}\nE-value: {hit['evalue']}\nRange: {s}-{e}"
            self.canvas.tag_bind(rect_id, "<Enter>", lambda e, txt=info_text: self._show_canvas_tooltip(e, txt))
            self.canvas.tag_bind(rect_id, "<Leave>", lambda e: self._hide_canvas_tooltip())
            y_offset += bar_height + spacing
            
        self.canvas.config(scrollregion=(0, 0, width + 40, y_offset + 20))
        self.header_canvas.config(scrollregion=(0, 0, width + 40, 55))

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
        
        # Decide if primer tab should be shown
        show_primer = True
        
        # 1. If "短序列/引物模式" is not checked, do not show
        if not self.short_seq_mode_var.get():
            show_primer = False
            
        # 2. If results are loaded and any query length > 100, do not show
        if show_primer and self.last_parsed:
            for q in self.last_parsed:
                if q.get("query_length", 0) > 100:
                    show_primer = False
                    break
                    
        # Apply visibility
        is_visible = str(self.primer_tab) in self.right_notebook.tabs()
        if show_primer:
            if not is_visible:
                # Add it back.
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
        # Open file dialog to load raw BLAST output file / 打开文件对话框以载入原始 BLAST 输出文件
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
            
            self.last_raw_output = output
            self.last_parsed = parse_blast_text(output)
            self._populate_results()
            
            self._set_raw_text_content(output)
            self.notebook.select(self.tab_result)
            
            # Select the correct tab based on primer visibility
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
        path = filedialog.asksaveasfilename(
            title=self.t("msg_export_align_title"), defaultextension=".txt",
            initialfile="alignment_detail.txt",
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
                    self.current_query_seqs[rec[0]] = rec[2]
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
                # Off-target hit (HSP level): significant risk if matching length >= 12bp, identity >= 75%, and 3' end hybridizes
                if align_len >= 12 and ident_pct >= 75.0 and e_val <= 10.0 and three_end_aligned:
                    detail = self.t("primer_spec_high_detail", subject_id=location_str, align_len=align_len, ident_pct=ident_pct)
                    high_risk_details.append(detail)
                    sig_subjects.add(location_str)
                    sig_hsps_count += 1
                # Moderate risk if matching length >= 12bp, identity >= 70%, but 3' end does not hybridize well
                elif align_len >= 12 and ident_pct >= 70.0 and e_val <= 10.0:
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

def get_install_help_text(lang):
    if lang == "zh":
        return """如何安装 NCBI BLAST+\n=======================\nWindows：\n  1. 打开 https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/\n  2. 下载并安装 ncbi-blast-2.xx.x+-x64-win64.exe\n  3. 将安装目录下的 bin 文件夹加入系统环境变量 PATH\nmacOS：\n  brew install blast\nLinux (Ubuntu/Debian)：\n  sudo apt-get update && sudo apt-get install ncbi-blast+\n"""
    else:
        return """How to Install NCBI BLAST+\n===========================\nWindows:\n  1. Go to https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/\n  2. Download and install ncbi-blast-2.xx.x+-x64-win64.exe\n  3. Add the 'bin' folder in the installation directory to your system PATH environment variable.\nmacOS:\n  brew install blast\nLinux (Ubuntu/Debian):\n  sudo apt-get update && sudo apt-get install ncbi-blast+\n"""

# =========================================================
# Application Entry: Integrate script parameter execution support / 启动执行区：集成脚本参数支持
# =========================================================

def main():
    # Configure lightweight argument parser for log level and other overrides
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
    
    # Prioritize CLI parameter; fallback to config.json; default to 'INFO'
    config_level = config.get("loglevel", "INFO")
    level_name = args.loglevel if args.loglevel is not None else config_level
    numeric_level = getattr(logging, level_name.upper(), logging.INFO)
    
    # Prioritize --logfile command-line parameter; fallback to config.json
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