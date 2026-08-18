# LocalBLAST-GUI

[English](README.md) | [简体中文](README_zh.md)

> **注意**：本项目已弃用，请使用 [BlastPrime](https://github.com/Sahalona/blastprime) (https://github.com/Sahalona/blastprime)。

LocalBLAST-GUI 是一个用于本地序列比对、BLAST 结果可视化查看和引物设计的桌面应用。它将 NCBI BLAST+ 工具封装到 Tkinter 图形界面中，适合在本地检索私有基因组、转录组、scaffold 或自定义 FASTA 集合，无需将数据上传到公共服务器。

---

## 主要功能

### 1. 构建和管理本地数据库

- **自定义 BLAST 数据库**：支持从一个或多个 FASTA 文件直接构建核酸或蛋白数据库。
- **项目内存储**：程序创建的数据库默认保存到项目的 `local_blast_dbs` 目录，并避免纳入 git。
- **历史记录管理**：可在界面中重新选择最近使用的数据库，也可以删除程序创建的数据库历史记录。

### 2. 运行本地 BLAST 并查看结果

- **自动选择程序**：可根据 query 类型和数据库类型自动选择合适的 BLAST 程序，也支持手动指定。
- **名称型 query 检索**：FASTA 标题可直接引用数据库条目，并支持可选的 `range=start-end` 和 `database=basename` 参数。
- **交互式结果树**：按 query、subject 和 HSP 分层展示结果，并支持排序。
- **图形化摘要**：以带坐标的条带展示 HSP，支持缩放、滚动和联动选择。
- **导入原始结果**：可载入标准 pairwise BLAST 报告（`-outfmt 0`）并直接可视化，无需重新运行 BLAST。

### 3. 引物分析和设计

- **引物指标报告**：短序列 / 引物模式会计算 GC 含量、Tm、3' 端 GC 夹子、自互补二聚体风险和基于 BLAST 的特异性信号。
- **基于所选 HSP 设计引物**：可先运行可选的位点定位 BLAST；定位后，设计模板严格限制为所选 HSP 加同一 subject 内指定长度的侧翼，不会跨染色体、scaffold 或相邻数据库条目拼接。
- **无需定位也可设计**：如果不运行位点定位 BLAST，也可以直接在输入 query 序列内部设计引物。
- **可选特异性验证**：特异性 BLAST 默认开启；如果只需要物理候选引物，可在引物设计窗口中取消勾选。
- **多样化候选选择**：引物设计算法同时考虑质量、坐标分布和产物长度分布，减少近似重复的引物对。

---

## NCBI BLAST+ 安装

本程序要求 NCBI BLAST+ 已安装，并且可从系统 `PATH` 中调用。

### Windows

1. 从 [NCBI BLAST+ latest executables](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) 下载 Windows 安装包。
2. 安装 BLAST+。默认路径通常类似 `C:\Program Files\NCBI\blast-2.xx.x+\bin`。
3. 将 `bin` 目录加入系统 `PATH`。
4. 打开新的命令提示符并验证：

```bash
blastn -version
```

### macOS

使用 Homebrew 安装：

```bash
brew install blast
```

然后验证：

```bash
blastn -version
```

### Linux

Debian / Ubuntu：

```bash
sudo apt-get update && sudo apt-get install ncbi-blast+
```

Fedora：

```bash
sudo dnf install ncbi-blast+
```

然后验证：

```bash
blastn -version
```

---

## 运行程序

使用 Python 3.7+：

```bash
python3 localblast-gui.py
```

可选参数：

- `--loglevel <LEVEL>`：设置初始日志等级，例如 `DEBUG`、`INFO`、`WARNING` 或 `ERROR`。
- `--logfile <path>`：将日志写入指定文件。
- `--config <path>`：使用自定义配置文件，而不是默认的 `local_blast_dbs/config.json`。

---

## 引物设计与 Rust CLI 组件

核心的引物和 sgRNA 设计算法（候选生成、物理参数过滤、坐标聚类、特异性检查）已经独立为 `primer_designer` 目录下的 Rust 命令行程序。

在运行 GUI 前，必须编译该 Rust 程序：

```bash
cd primer_designer
cargo build --release
```

### Rust CLI 使用说明

`primer_designer` 程序可作为命令行工具独立运行，支持以下子命令：
- `design`：运行完整的端到端设计流程，包括物理参数检查、3轮右移重试、BLAST特异性检查以及最少匹配落点回退设计逻辑。
- `design-candidates`：设计候选引物，并为每个 30 bp 窗口筛选出最多 3 个物理代表引物进行第一批次 BLAST。
- `evaluate-batch1`：评估第一批 BLAST 的特异性，过滤高危脱靶，并找出包含 $\le 7$ 个高危脱靶的“黄色窗口”以便进行平移重试。
- `finalize`：结合第二批 BLAST 的结果完成最终引物/sgRNA 的设计与排序。

运行 `./target/release/primer_designer --help` 可查看完整的命令行参数与选项。

### 特异性与滑动重试逻辑

- **高危脱靶判定**：若比对的有效匹配长度 $L_{eff}$（比对长度扣除每个错配/Gap各 3 bp）大于等于 $10 + 2k$ bp（其中 $k$ 为比对偏离 3' 端的碱基数），则判定为高危脱靶。
- **三轮滑动重试**：在统一的 `design` 命令执行中，若无法设计出符合特异性要求的引物，设计窗口向右平移 10 bp 并重新尝试设计。此过程最多重复两次（共 3 轮尝试）。
- **回退区域设计**：若三轮结束后仍无匹配引物，程序会对所有匹配结果进行深度分析，计算并寻找全序列上在三次匹配中命中最少（脱靶密度最低）的部分，并尝试在该局部区域设计引物。

