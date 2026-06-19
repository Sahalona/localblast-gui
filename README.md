# LocalBLAST-GUI

[English](README.md) | [简体中文](README_zh.md)

LocalBLAST-GUI is a desktop graphical user interface (GUI) application written in Python using the standard `tkinter` library. It provides a complete, user-friendly wrapper for the NCBI BLAST+ command-line tools, enabling researchers to manage local database creation, sequence alignment, output parsing, and visualization within a single interface.

This application runs locally and invokes installed NCBI BLAST+ tools. You must install NCBI BLAST+ on your machine before running this program.

---

## Key Features

### 1. Database Builder & Sequence Import
*   **Database Creation**: Build local BLAST databases directly from FASTA sequence files (nucleotide or protein) with custom database names.
*   **Project-Local Storage**: Automatically manages databases and user preferences under a project directory `local_blast_dbs` folder, pre-configured with a `.gitignore` to prevent repository bloat.
*   **Permission-Safe Fallback**: If the project directory is read-only, it automatically falls back to creating databases in the system's temporary directory.
*   **Flexible Sequence Input**: Easily paste query sequences or append them via FASTA file import with validation.

### 2. Parameter Control & Smart Guard
*   **Parameter Adjustments**: Configure E-value, max targets, word size, and scoring matrices.
*   **Smart Coupling**: Automatically disables the score matrix option when running nucleotide searches (`blastn`), preventing NCBI BLAST+ execution errors.

### 3. Graphical HSP Visualization
*   **HSP Summary Canvas**: Renders High-scoring Segment Pairs (HSPs) as interactive color-coded bars based on alignment scores.
*   **Zoom & Scroll**: Zoom in/out (from 20% to 1000% via `Ctrl + MouseWheel`) and pan horizontally or vertically to examine dense matches.

### 4. Interactive Polish & Persistence
*   **Selectable UI Text**: All label and popup messages can be selected and copied.
*   **Full Context Menu**: Native right-click menu (Cut, Copy, Paste, Delete, Select All, Undo, Redo) and shortcuts (`Ctrl+Z`, `Ctrl+Y`) for all text entry fields.
*   **Natural Alphanumeric Sorting**: High-throughput hit lists are sorted naturally (e.g. 1, 2, 3... 10, 11) instead of lexicographically.
*   **Raw Output Import**: Directly load external raw pairwise BLAST report files (`-outfmt 0`) into the Results viewer to visualize alignments, graphical segments, and filter hits.
*   **Settings Persistence**: Automatically saves preferred language, active log levels, and database logs into `local_blast_dbs/config.json`.

---

## NCBI BLAST+ Installation Guide

To run this GUI application, you must install the NCBI BLAST+ suite on your local machine and ensure it is available in your system path.

### 1. Windows Installation
1.  **Download Installer**:
    *   Visit the NCBI BLAST+ FTP server: [NCBI LATEST Executables](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/)
    *   Download the Windows installer executable (e.g., `ncbi-blast-2.16.0+-x64-win64.exe`).
2.  **Run Installer**:
    *   Double-click the downloaded installer and complete the setup. The default installation folder is usually `C:\Program Files\NCBI\blast-2.16.0+`.
3.  **Add to System PATH**:
    *   Open the Start Menu, search for **Edit the system environment variables**, and open it.
    *   Click **Environment Variables...** at the bottom of the System Properties window.
    *   Under **System variables**, select the **Path** variable and click **Edit...**.
    *   Click **New** and append the path to the `bin` directory of your BLAST installation (e.g., `C:\Program Files\NCBI\blast-2.16.0+\bin`).
    *   Click **OK** to save and exit all dialogs.
4.  **Verification**:
    *   Open a new Command Prompt and run:
        ```cmd
        blastn -version
        ```
    *   A successful setup will output the installed BLAST version.

### 2. macOS Installation
*   **Option A: Homebrew (Recommended)**:
    *   Open Terminal and execute:
        ```bash
        brew install blast
        ```
*   **Option B: DMG Package**:
    *   Download the macOS installer package (`.dmg`) from the NCBI BLAST+ FTP server.
    *   Mount the image, run the `.pkg` installer inside, and follow the installer instructions.
*   **Verification**:
    *   Open Terminal and run:
        ```bash
        blastn -version
        ```

### 3. Linux Installation
*   **Debian / Ubuntu / Linux Mint**:
    ```bash
    sudo apt-get update
    sudo apt-get install ncbi-blast+
    ```
*   **Fedora / CentOS / RHEL**:
    ```bash
    sudo dnf install ncbi-blast+
    ```
*   **Verification**:
    *   Open a terminal window and run:
        ```bash
        blastn -version
        ```

---

## How to Run

Launch the application using Python 3.7+:

```bash
python3 localblast-gui.py
```

To specify an initial log level filter for the console output:
```bash
python3 localblast-gui.py --loglevel DEBUG
```

To specify a custom path to the configuration file:
```bash
python3 localblast-gui.py --config /path/to/my_config.json
```

If these arguments are omitted, the application falls back to the default preferences saved in `local_blast_dbs/config.json`.
