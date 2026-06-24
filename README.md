# LocalBLAST-GUI

[English](README.md) | [简体中文](README_zh.md)

LocalBLAST-GUI is a desktop application for local sequence alignment, visual BLAST result review, and primer design. It wraps NCBI BLAST+ tools in a Tkinter interface so private genomes, transcriptomes, scaffolds, and custom FASTA collections can be searched locally without uploading data to public services.

---

## Main Features

### 1. Build and Manage Local Databases

- **Custom BLAST databases**: Build nucleotide or protein databases directly from one or more FASTA files.
- **Project-local storage**: Databases created by the app are stored under the project `local_blast_dbs` directory by default and are kept out of git.
- **History management**: Recently used databases can be selected again from the GUI, and app-created database records can be removed from the history.

### 2. Run Local BLAST and Review Results

- **Automatic program selection**: The GUI can choose an appropriate BLAST program from the query type and database type, while still allowing manual overrides.
- **Name-only query lookup**: A FASTA header can reference a database entry directly, with optional `range=start-end` and `database=basename` parameters.
- **Interactive result tree**: Queries, subjects, and HSPs are grouped in a sortable tree view.
- **Graphical summary**: HSPs are shown as coordinate-aware bars with zooming, panning, and linked selection.
- **Raw output import**: Standard pairwise BLAST reports (`-outfmt 0`) can be loaded and visualized without rerunning BLAST.

### 3. Primer Analysis and Design

- **Primer metric report**: Short sequence / primer mode calculates GC content, Tm, 3' GC clamp, self-dimer risk, and BLAST-based specificity signals.
- **Primer design from selected HSPs**: After optional locus-mapping BLAST, the design template is limited to the selected HSP plus the requested in-subject flank length. It does not stitch across chromosomes, scaffolds, or adjacent database entries.
- **Primer design without locus mapping**: If no mapping BLAST is run, primers can be designed directly inside the input query sequence.
- **Optional specificity validation**: Specificity BLAST is enabled by default and can be disabled in the primer design dialog when only physical primer candidates are needed.
- **Diverse candidate selection**: The design algorithm balances primer quality with coordinate and product-length diversity, reducing near-duplicate primer pairs.

---

## NCBI BLAST+ Installation

The application requires NCBI BLAST+ to be available in your system `PATH`.

### Windows

1. Download the Windows installer from the [NCBI BLAST+ latest executables](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) directory.
2. Install BLAST+. The default path is typically similar to `C:\Program Files\NCBI\blast-2.xx.x+\bin`.
3. Add the `bin` directory to the system `PATH`.
4. Open a new Command Prompt and verify:

```bash
blastn -version
```

### macOS

Install with Homebrew:

```bash
brew install blast
```

Then verify:

```bash
blastn -version
```

### Linux

Debian / Ubuntu:

```bash
sudo apt-get update && sudo apt-get install ncbi-blast+
```

Fedora:

```bash
sudo dnf install ncbi-blast+
```

Then verify:

```bash
blastn -version
```

---

## Run the Application

Use Python 3.7+:

```bash
python3 localblast-gui.py
```

Optional arguments:

- `--loglevel <LEVEL>`: Set the initial log level, such as `DEBUG`, `INFO`, `WARNING`, or `ERROR`.
- `--logfile <path>`: Write logs to a file.
- `--config <path>`: Use a custom configuration file instead of `local_blast_dbs/config.json`.

---

## Primer Design Notes

- The flanking length is interpreted as bases upstream and downstream of the selected HSP on the same subject sequence.
- If the selected HSP is near a subject boundary, the actual extracted flank may be shorter than requested.
- Relative product length mode uses the selected HSP length after locus mapping, or the input sequence length when no mapping BLAST is run.
- Specificity validation can be time-consuming on large databases; disable it when you only need a candidate list.
