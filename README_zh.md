# LocalBLAST-GUI

[English](README.md) | [简体中文](README_zh.md)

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

## 引物设计说明

- 侧翼长度表示所选 HSP 在同一 subject 序列上的上游和下游碱基数。
- 如果所选 HSP 靠近 subject 边界，实际提取到的侧翼可能短于设置值。
- 相对产物长度模式在完成位点定位后使用所选 HSP 长度；未运行位点定位时使用输入序列长度。
- 大型数据库上的特异性验证可能耗时较长；如果只需要候选引物列表，可以关闭该选项。
