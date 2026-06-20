# LocalBLAST-GUI

[English](README.md) | [简体中文](README_zh.md)

LocalBLAST-GUI is a desktop graphical user interface application designed to simplify local sequence alignment and primer evaluation. By wrapping the NCBI BLAST+ command-line tools into an intuitive interface, it allows researchers to easily build custom local sequence databases, run alignments, and analyze results visually.

---

## Practical Applications & Key Goals

### 1. Build & Manage Local Databases
*   **Custom BLAST Databases**: Easily build local nucleotide or protein databases from your own FASTA sequence files. Perfect for analyzing proprietary genomes, specific genomic regions, or custom transcriptomes locally without uploading data to public servers.
*   **Persistent & Organized Storage**: Automatically manages your local databases in a project-specific directory, making it easy to rerun queries against your databases at any time.

### 2. Primer Specification & Usability Evaluation (Short Sequence Mode)
*   **Physical Property Estimation**: When analyzing short sequences/primers, the tool automatically calculates key design metrics: GC content, Tm melting temperature, 3' end GC clamp, and self-dimerization risk.
*   **Genome-Wide Specificity Validation**: Integrates BLAST alignment results with physical properties to assess off-target binding risks. It flags potential off-targets at the HSP (alignment match) level, pinpointing exact chromosomal/scaffold locations to ensure primer specificity.

### 3. Visual Exploration of Alignment Results
*   **Interactive Visual Map**: High-scoring Segment Pairs (HSPs) are rendered as color-coded interactive bars. Easily zoom in on dense regions using Ctrl + mouse scroll wheel, or pan to examine specific binding coordinates.
*   **Aggregated Alignment View**: Review alignments at multiple scales. Click a query sequence to see all matches across the genome, click a target gene to view all alignments under that gene, or inspect a single HSP.
*   **Raw Output Visualization**: Import standard pairwise BLAST output files (`-outfmt 0` format) from external runs to visualize their alignments, segment matches, and specificity report directly in the GUI.

---

## NCBI BLAST+ Installation Guide

To run this GUI application, you must install the NCBI BLAST+ suite on your local machine and ensure it is available in your system path.

### 1. Windows Installation
1.  **Download Installer**:
    *   Visit the NCBI BLAST+ FTP server: [NCBI LATEST Executables](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/)
    *   Download the Windows installer executable (e.g., `ncbi-blast-2.16.0+-x64-win64.exe`).
2.  **Run Installer**:
    *   Complete the setup. The default installation folder is usually `C:\Program Files\NCBI\blast-2.16.0+`.
3.  **Add to System PATH**:
    *   Open the Start Menu, search for **Edit the system environment variables**, and open it.
    *   Click **Environment Variables...** at the bottom of the System Properties window.
    *   Under **System variables**, select the **Path** variable and click **Edit...**.
    *   Click **New** and append the path to the `bin` directory of your BLAST installation (e.g., `C:\Program Files\NCBI\blast-2.16.0+\bin`).
    *   Click **OK** to save and exit.
4.  **Verification**:
    *   Open a new Command Prompt and run `blastn -version`.

### 2. macOS Installation
*   **Via Homebrew (Recommended)**:
    ```bash
    brew install blast
    ```
*   **Via DMG Package**:
    *   Download the macOS DMG installer package from the NCBI BLAST+ FTP server and follow the pkg setup.
*   **Verification**:
    *   Run `blastn -version` in Terminal.

### 3. Linux Installation
*   **Debian / Ubuntu**:
    ```bash
    sudo apt-get update && sudo apt-get install ncbi-blast+
    ```
*   **Fedora / CentOS**:
    ```bash
    sudo dnf install ncbi-blast+
    ```
*   **Verification**:
    *   Run `blastn -version` in a terminal.

---

## How to Run

Launch the application using Python 3.7+:

```bash
python3 localblast-gui.py
```

Optional launch arguments:
*   `--loglevel <LEVEL>`: Set console log level (e.g. `DEBUG`, `INFO`).
*   `--config <path>`: Specify a custom configuration file path.
