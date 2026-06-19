# LocalBLAST-GUI

[English](README.md) | [简体中文](README_zh.md)

LocalBLAST-GUI 是一个使用 Python 标准库 `tkinter` 开发的桌面端图形用户界面（GUI）程序。它为 NCBI BLAST+ 命令行工具提供了完整且易用的界面封装，使用户能够在单个程序中完成本地数据库构建、序列比对、结果解析及可视化展现的完整工作流程。

本程序在本地运行并调用已安装的 NCBI BLAST+ 工具。在使用本程序之前，请确保您的计算机中已成功安装了 NCBI BLAST+。

---

## 主要功能

### 1. 数据库构建与序列导入
*   **数据库构建**：支持直接从 FASTA 序列文件（核酸或蛋白）构建本地 BLAST 数据库，并可自定义数据库名称。
*   **项目内默认存储**：默认在当前项目目录下创建 `local_blast_dbs` 文件夹，偏好配置文件 `config.json` 默认保存在该文件夹内（即 `local_blast_dbs/config.json`），并包含自动生成的 `.gitignore` 避免仓库被数据库文件污染。
*   **写权限安全回退**：若项目根目录无写入权限（`PermissionError`），程序会自动回退到系统临时 `temp` 目录继续执行，并向日志输出 INFO 通知。
*   **灵活的序列输入**：支持在文本框粘贴序列，或点击导入按钮从外部 FASTA 文件追加载入，导入时会自动校验换行防止重合。

### 2. 参数控制与防错智能锁定
*   **参数配置**：可自由配置 E-value 阈值、最大目标序列数、字长（Word Size）以及得分矩阵。
*   **防错机制**：运行 `blastn`（核酸比对）时，自动锁定并禁用得分矩阵下拉框，防止输入不支持的参数导致运行报错。

### 3. 直观图形可视化
*   **比对摘要画布 (Canvas)**：以彩色条带形式直观呈现 HSP（高分匹配片段）的位置和范围，并根据比对得分进行颜色编码。
*   **缩放与滚动**：支持通过 `Ctrl + 鼠标滚轮` 在 20% 到 1000% 之间动态缩放画布，支持标准纵向滚动与按住 `Shift` 进行横向滚动平移。

### 4. 细节优化与偏好保存
*   **所有 Label/对话框均可被选中复制**：界面所有的提示文本和弹出的对话框均支持鼠标选中，方便快捷拷贝。
*   **全功能右键菜单**：文本输入框支持完整的右键上下文菜单（剪切、复制、粘贴、全选、删除、撤销、重做）和键盘撤销/重做快捷键（`Ctrl+Z`, `Ctrl+Y`）。
*   **Hit 表格自然排序**：结果列表表头支持名称自然字母数字排序（如 1, 2, 3... 10, 11），而非字典顺序。
*   **原始输出载入**：支持直接从外部导入原始的双对比对 BLAST 报告文件（`-outfmt 0` 格式），在结果页中即时呈现图形摘要分布、对齐细节并支持过滤和导出。
*   **配置持久化**：自动将语言偏好、日志级别等设置持久化保存至 `local_blast_dbs/config.json`。

---

## NCBI BLAST+ 安装指南

运行本程序之前，请确保您的计算机上已安装了 NCBI BLAST+ 命令行工具套件，并已将其添加至系统环境变量中。

### 1. Windows 系统安装
1.  **下载安装包**：
    *   访问 NCBI BLAST+ 官方 FTP 服务器：[NCBI LATEST Executables](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/)
    *   下载对应的 Windows 安装程序（例如 `ncbi-blast-2.16.0+-x64-win64.exe`）。
2.  **运行安装程序**：
    *   双击下载的安装程序，按照向导完成安装。默认安装路径通常为 `C:\Program Files\NCBI\blast-2.16.0+`。
3.  **配置系统环境变量 (PATH)**：
    *   在开始菜单中搜索并打开 **编辑系统环境变量**。
    *   在弹出的系统属性窗口中，点击底部的 **环境变量...** 按钮。
    *   在系统变量列表中，找到并选中 **Path** 变量，点击 **编辑...**。
    *   点击 **新建**，并输入您的 BLAST 安装目录下的 `bin` 目录路径（例如 `C:\Program Files\NCBI\blast-2.16.0+\bin`）。
    *   点击 **确定** 保存修改并关闭所有对话框。
4.  **验证安装**：
    *   打开一个新的命令提示符（cmd）窗口，输入：
        ```cmd
        blastn -version
        ```
    *   若正常输出版本号，则说明安装与配置成功。

### 2. macOS 系统安装
*   **方法 A：使用 Homebrew（推荐）**：
    *   打开终端（Terminal）并运行：
        ```bash
        brew install blast
        ```
*   **方法 B：安装 DMG 包**：
    *   从 NCBI BLAST+ FTP 服务器下载 macOS 专用的 `.dmg` 安装包。
    *   双击打开 dmg 文件，运行其中的 `.pkg` 安装程序并按照提示完成安装。
*   **验证安装**：
    *   在终端中运行：
        ```bash
        blastn -version
        ```

### 3. Linux 系统安装
*   **Debian / Ubuntu / Linux Mint**：
    ```bash
    sudo apt-get update
    sudo apt-get install ncbi-blast+
    ```
*   **Fedora / CentOS / RHEL**：
    ```bash
    sudo dnf install ncbi-blast+
    ```
*   **验证安装**：
    *   在终端中运行：
        ```bash
        blastn -version
        ```

---

## 运行方式

使用 Python 3.7+ 运行此图形界面程序：

```bash
python3 localblast-gui.py
```

如需在启动时指定控制台的日志过滤等级：
```bash
python3 localblast-gui.py --loglevel DEBUG
```

如需在启动时指定自定义的配置文件路径：
```bash
python3 localblast-gui.py --config /path/to/my_config.json
```

若未指定这些参数，程序将默认读取 `local_blast_dbs/config.json` 中保存的偏好配置。
