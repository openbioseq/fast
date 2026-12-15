# fast

用 Rust 实现的极速 FASTA/FASTQ 工具箱，提供 `stats`、`hist`、`fa2fq`、`fq2fa`、
`merge`、`head`、`sample`、`split` 八个子命令。所有子命令共享同一套
**分块流式读取 + 记录边界对齐的并行处理**：默认每块 16 MiB，内存占用与文件大小
基本无关，同时充分利用多核 CPU。`fast` 后面必须跟子命令。

核心依赖：

- [`noodles`](https://github.com/zaeleus/noodles) (`noodles-fasta`)：FASTA 记录解析
- [`rayon`](https://github.com/rayon-rs/rayon)：数据并行
- [`clap`](https://github.com/clap-rs/clap)：命令行界面
- [`flate2`](https://github.com/rust-lang/flate2-rs)：gzip 输出压缩
- [`rapidgzip-core`](https://github.com/COMBINE-lab/rapidgzip-rust)：多线程 gzip/BGZF 流式解压
- `memchr`：SIMD 字节扫描

## 特性

- 子命令：`stats`（统计，兼容 `seqkit stats`）、`hist`（长度分布直方图）、`fa2fq`、`fq2fa`、`merge`、`head`、`sample`、`split`
- 统计：序列数、总长度、最小/平均/最大长度、N50、N50_num、Q1/Q2/Q3、N10/N30/...、GC%、gap 数、N 数
- `stats -o stats.json[.gz]` 可输出详细 JSON 报告：包含各类长度统计、逐条 read 长度的有序游程编码（`sorted_rle`），并支持 gzip 压缩
- `hist -b N` 读取 `stats` 输出的明文或压缩 JSON，按指定 bin 宽度绘制 SVG 长度分布图；支持 `-m` 限制最大长度、多文件多面板和 stdin
- FASTQ 额外统计：Q20(%)、Q30(%)、AvgQual（与 seqkit 相同的误差率平均算法）
- 转换与截取按原始字节处理：`memchr` 定位行边界、整行批量拷贝、按记录边界分块并行，不经过通用记录对象
- `head` 找到第 N 条记录的结束位置后直接拷贝原始字节，可提前停止读取
- `sample` 按记录名 hash 确定性下采样，同 seed 结果与线程数无关，并保持输入顺序
- `split` 支持按每条文件的记录数（`-n/--num`）或输出份数（`-p/--parts`）切分；
  记录边界和分片写入并行执行，单条 FASTA/FASTQ 记录不会跨输出文件
- 支持 `.fa/.fasta/.fq/.fastq`、gzip/BGZF 压缩文件、stdin
- 项目源码无 `unsafe`，也不直接依赖 `libc`；依赖树中的底层 crate 可能间接使用 `libc`
- 支持多行（wrapped）FASTQ：序列和/或质量行按任意宽度折行时仍能正确识别记录边界，
  四行记录走快速路径，多行记录走精确解析
- 两阶段流水线：解压/分块阶段使用多线程 gzip 解码，处理阶段同时在多个记录对齐块上
  并行；两个阶段重叠执行，结果按输入顺序消费
- `merge` 在小文件很多时按输入顺序分组并行合并，再按组顺序拼接；组数根据线程数和
  文件数动态确定，小文件组内每个文件只领取 `总线程数 / 并发组数` 的线程预算，避免
  每个小文件都争抢整池线程；大文件仍走单文件流式路径，gzip 解压使用完整线程预算
- `merge` 在 stderr 为终端时显示合并进度条，并标注当前模式：`gzip parallel`
  （单文件/直连路径的并行 gzip 解码）或 `file parallel`（多文件分组并行）
- `merge -o out.fa.gz` 会根据 `.gz`/`.gzip` 后缀自动输出 gzip；分组模式下各组写成
  独立 gzip member，拼接后仍是合法 gzip 流
- 分块流式读取：在途块数有上限，内存占用与文件大小基本无关（gzip 解压器和单条超长
  记录自身另有缓冲）
- 普通文件的块使用多线程 `pread` 填充，避免 mmap 缺页抖动
- gzip/BGZF 使用 `rapidgzip-core` 并行解压（BGZF 块级并行；普通 gzip 使用 marker/window 算法自适应选择）；
  gzip 块默认上限 4 MiB，让解压出的数据更早进入处理阶段并降低内存峰值
- 自动识别 FASTA/FASTQ；`stats` 还会识别 DNA/RNA/Protein/Unlimit 类型
- `stats` 多文件并行处理，输出顺序与输入一致；其他子命令按文件顺序流式写出
- `stats` 默认表格对齐输出（带千位分隔符）；`-T` 输出对齐的制表符表格

## 编译

```bash
cd fast
cargo build --release
# 或安装到 ~/.cargo/bin
cargo install --path .
```

## 预编译二进制

推送 `v*` tag 会触发 [Release workflow](.github/workflows/release.yml)，自动构建并上传：

- Linux x86_64：使用 `cargo-zigbuild` 链接 glibc 2.17，兼容较老的发行版
- Windows x86_64（MSVC）
- macOS aarch64 / x86_64

创建 tag 并推送即可发布：

```bash
git tag v0.1.0
git push origin v0.1.0
```

## 用法

```bash
# 统计：序列数、长度信息 + N50
fast stats reads.fq.gz assembly.fa

# 全部统计（四分位、gap、N50_num、Q20/Q30/AvgQual、GC、N 数）
fast stats -a reads.fq.gz

# 对齐的制表符输出
fast stats -a -T reads.fq.gz

# 输出详细 JSON 报告；.gz 后缀自动 gzip 压缩，内容包含逐条 read 长度
fast stats -a -o stats.json.gz reads.fq.gz

# 从 stats JSON 绘制长度分布 SVG（每 10 bp 一个 bin）
fast hist -b 10 -o length_hist.svg stats.json.gz

# 只统计长度不超过 300 bp 的 reads
fast hist -b 10 -m 300 -o length_hist.svg stats.json.gz

# 额外输出 N10/N75/N90 列
fast stats -a -N 10,75,90 -T reads.fq.gz

# 指定线程数（默认使用全部逻辑核心）
fast stats -t 8 -T reads.fq

# 调整流式块大小（默认 16M；越小内存越省，越大吞吐略高）
fast stats -B 8M -T reads.fq

# 多文件并发处理：文件之间并行，文件内部再按记录分块并行；
# 输出顺序与命令行参数顺序一致，单个文件失败不影响其他文件
fast stats -a -T sample1.fq.gz sample2.fq.gz sample3.fa

# basename、stdin
fast stats -b -T /data/*.fq.gz
cat reads.fq | fast stats -a -T

# FASTA -> FASTQ（默认质量字符 'I'，即 Phred 40）
fast fa2fq assembly.fa > assembly.fq
fast fa2fq -q '#' -o assembly.fq assembly.fa

# FASTQ -> FASTA
fast fq2fa reads.fq.gz -o reads.fa

# 按命令行顺序合并（拼接）多个文件；所有输入必须是同一种格式
fast merge part1.fa.gz part2.fa.gz -o all.fa
fast merge lane1.fq.gz lane2.fq.gz > all.fq
fast merge run1.fq.gz run2.fq.gz -o all.fq.gz

# 跨所有输入取前 N 条 record（FASTA/FASTQ 自动识别）
fast head -n 1000 reads.fq.gz > first1k.fq
fast head -n 20 -o first20.fa assembly.fa

# 随机下采样 10%（两遍扫描，输出条数精确为 round(N * 0.1)）
fast sample -s 0.1 --seed 42 reads.fq.gz > subsample.fq
fast sample -s 0.25 -o sub.fa assembly.fa

# 每 200K 条记录一个文件（也支持 20000、200,000）
fast split -n 200K reads.fq.gz

# 尽量均分为 3 份；100 条记录会分成 33、33、34 条
fast split -p 3 assembly.fa

# 指定输出目录和文件名前缀
fast split -n 200,000 -O parts -P chunk reads.fq.gz
```

### 全局选项

`-t/-B/--read-threads/-v` 可以放在子命令前或后。

```
Usage: fast [OPTIONS] <COMMAND>

Commands:
  stats   Print summary statistics
  hist    Plot read length distribution from `stats` JSON as SVG
  fa2fq   Convert FASTA to FASTQ
  fq2fa   Convert FASTQ to FASTA
  merge   Merge (concatenate) FASTA/FASTQ files in input order
  head    Print the first N records in total
  sample  Randomly sample a proportion of records
  split   Split inputs by record count or number of output parts

Options:
  -t, --threads <N>          Number of threads (default: all logical CPUs)
  -B, --block-size <SIZE>    Streaming read block size, e.g. 8M, 16M, 32M [default: 16M]
      --read-threads <N>     Plain-file read concurrency per block (0 = sequential, default: auto)
  -v, --verbose              Print read throughput progress to stderr every 5 seconds
  -h, --help                 Print help
  -V, --version              Print version
```

### `fast stats` 选项

```
Usage: fast stats [OPTIONS] [FILE]...

Arguments:
  [FILE]...  Input FASTA/FASTQ files (plain or gzip; "-" for stdin)

Options:
  -a, --all                  All statistics: quartiles, gaps, N50_num, quality, GC and N count
  -T, --tabular              Aligned tabular output (tab-separated, padded columns)
  -b, --basename             Only print the basename of each file
  -N, --N <LIST>             Additional Nx statistics, e.g. -N 10,75,90
      --phred-offset <OFFSET>  FASTQ quality offset (33 or 64) [default: 33]
  -G, --gap-letters <CHARS>  Gap letters used by -a [default: "- ."]
  -o, --json <FILE>          Write detailed JSON statistics to FILE (".gz"/".gzip" compresses; "-" for stdout)
      --gzip                 Gzip-compress JSON statistics output (automatic for .gz/.gzip suffixes)
```

`-o/--json` 写 JSON 文件时，默认统计表仍会输出到 stdout；`-o -` 则把 JSON 直接写到
stdout 并跳过统计表。输出路径以 `.gz` 或 `.gzip` 结尾时自动 gzip 压缩，也可以用
`--gzip` 强制压缩（包括输出到 stdout）。

### `fast hist` 选项

```text
Usage: fast hist [OPTIONS] [FILE]...

Arguments:
  [FILE]...  Detailed JSON files from `fast stats -o` (plain or gzip; "-" for stdin)

Options:
  -b, --bin-length <LEN>  Length bin width in bases [default: 10] [alias: --bin]
  -m, --max-length <LEN>  Maximum read length to include (default: unlimited) [aliases: --max-len, --max]
  -o, --out-file <FILE>   Output SVG file (default: stdout; "-" for stdout)
```

`hist` 会自动识别 gzip magic，因此既可以直接读取 `stats.json.gz`，也可以读取明文
`stats.json` 或从 stdin 输入。每个 bin 覆盖 `[floor(length / b) * b, ... + b)`；
例如 `-b 10` 时长度 100–109 都落入以 100 开头的 bin。默认把 SVG 写到 stdout，
用 `-o` 可写入文件。一个 JSON 中包含多个输入文件（或多个 JSON 文件）时，会在同一张
SVG 中为每个文件绘制独立面板。指定 `-m/--max-length` 时只统计长度 `<= LEN` 的 reads，
并在每个面板的副标题中标出该上限以及纳入/总 reads 数；默认不限制最大长度。

### `fast fa2fq` 选项

```text
Usage: fast fa2fq [OPTIONS] [FILE]...

  -q, --qual <CHAR>       Quality character for generated FASTQ [default: I]
  -o, --out-file <FILE>   Output file (default: stdout; "-" for stdout)
```

多行 FASTA 序列会先拼接成一行，再生成等长的质量行。默认 `I` 对应 Phred 40。

### `fast fq2fa` 选项

```text
Usage: fast fq2fa [OPTIONS] [FILE]...

  -o, --out-file <FILE>   Output file (default: stdout; "-" for stdout)
```

输出的 FASTA 序列为单行（不按 60/80 列折行），以保持最高吞吐。

### `fast merge` 选项

```text
Usage: fast merge [OPTIONS] [FILE]...

  -o, --out-file <FILE>   Output file (default: stdout; ".gz"/".gzip" enables gzip)
```

按输入顺序拼接记录。所有输入必须同为 FASTA 或同为 FASTQ；空文件会被跳过。
输入支持 gzip/BGZF 和 stdin。输出文件名以 `.gz` 或 `.gzip` 结尾时自动 gzip，
否则输出未压缩文本。

当输入达到 16 个、不是 stdin、每个文件不超过 64 MiB 且线程数大于 1 时，`merge`
会按输入顺序切组。单组最多 100 个文件，最多同时处理 10 组；组数由线程数和总文件数
共同决定。小文件组内每个文件只使用 `总线程数 / 并发组数` 个解压/读取线程，把线程
均摊到多个文件；如果存在大文件，则退回逐文件流式路径，让单个大文件的 gzip 解码使用
完整线程池。每组先并行合并到临时文件，再按组顺序拼接，因此输出顺序与命令行参数完全
一致。gzip 输出时每个临时组文件本身就是一个 gzip member，最终直接拼接，不需要二次
压缩。临时文件优先放在输出文件所在目录，失败时回退到系统临时目录。

当 stderr 连接到终端时，`merge` 会显示类似下面的单行进度条：

```text
fast merge [file parallel]  320/1000 files [#######-----------------]  32%  1.4s
```

`file parallel` 表示正在按文件分组并行合并；未分组的 gzip 输入显示
`gzip parallel`，表示正在使用并行 gzip 解码。进度按已写入输出的文件数统计；stderr
不是终端时（例如重定向日志或在脚本中运行）不显示进度条。

### `fast head` 选项

```text
Usage: fast head [OPTIONS] [FILE]...

  -n, --num <N>           Number of records to print in total [default: 10]
  -o, --out-file <FILE>   Output file (default: stdout; "-" for stdout)
```

`-n` 跨所有输入文件生效（与 `seqkit head` 一致），记录内容保持原始 FASTA/FASTQ 字节。

### `fast split` 选项

```text
Usage: fast split [OPTIONS] [FILE]...

  -n, --num <N>         Records per output file (e.g. 20000, 200K, 200,000)
  -p, --parts <N>       Split each input into this many files, as evenly as possible
  -O, --out-dir <DIR>   Output directory [default: .]
  -P, --prefix <PREFIX> Output filename prefix (default: input file stem)
```

`-n/--num` 与 `-p/--parts` 必须二选一。记录数支持纯数字、大小写不敏感的
`K/M/G/T` 单位以及逗号分隔，例如 `20000`、`200K`、`200,000` 都表示 200,000 条。

默认输出名为 `{前缀}.part_001.fq`、`{前缀}.part_002.fq`（FASTA 使用 `.fa` 等原
扩展名）。gzip 输入保留 gzip 输出，例如 `a.fq.gz` 生成 `a.part_001.fq.gz`。
输出目录不存在时会自动创建。

按份数切分时会先并行计数，再尽量均分；余数分配给最后几个文件。例如 100 条记录切
3 份为 33、33、34。若请求份数超过记录条数，则实际份数等于记录条数，不创建空文件；
只有 1 条记录时只生成 1 个文件。每条 FASTA/FASTQ 记录始终完整写入某个输出文件，
不会跨文件拆分。按份数切分需要可回退读取的文件；stdin 请使用 `-n/--num`。

### `fast sample` 选项

```text
Usage: fast sample [OPTIONS] [FILE]...

  -s, --proportion <FLOAT>  Sampling proportion in [0, 1]
      --seed <N>            Random seed for reproducible sampling [default: 11]
  -o, --out-file <FILE>     Output file (default: stdout; "-" for stdout)
```

对普通文件和 gzip 文件采用两遍扫描：第一遍统计记录总数 `N`，第二遍按
`round(N * proportion)` 精确输出目标条数。记录头第一个空白分隔字段（name/id）与
`--seed` 一起计算稳定 hash，因此相同输入、seed 和比例的结果完全一致，也与 `-t`
线程数无关。输出保持输入顺序和原始 FASTA/FASTQ 字节，支持多行 FASTQ。

stdin（`-`）无法回退读取，此场景自动退化为单遍 hash 阈值抽样，输出比例接近
`-s` 指定值但不保证精确条数。多文件采样时目标条数按所有输入的总记录数计算。

## 输出列

默认（`fast stats`）：

| 列 | 说明 |
| --- | --- |
| `file` | 文件名（`-b` 时只显示 basename） |
| `format` | `FASTA` / `FASTQ`（空文件为空） |
| `type` | `DNA` / `RNA` / `Protein` / `Unlimit` |
| `num_seqs` | 序列条数 |
| `sum_len` | 总长度 |
| `min_len` | 最短序列长度 |
| `avg_len` | 平均长度（保留 1 位小数） |
| `max_len` | 最长序列长度 |
| `N50` | N50 |

`-a` 在默认列基础上增加（列顺序与 `seqkit stats -a` 一致）：

`Q1, Q2, Q3, sum_gap, N50, N50_num, Q20(%), Q30(%), AvgQual, GC(%), sum_n`

- `N50_num`（即 L50）：达到 N50 阈值所需的序列条数
- `sum_gap`：gap 字符数（默认 `-`、空格、`.`）
- `sum_n`：核苷酸序列统计 `N/n`，蛋白序列统计 `X/x`（与 seqkit 一致）
- `Q20/Q30/AvgQual`：FASTA 恒为 0

## JSON 统计报告

`fast stats -o stats.json.gz`（或 `--json`）会为每个输入文件写一条记录，主要字段：

```json
{
  "schema_version": 1,
  "generator": "fast",
  "version": "0.1.0",
  "files": [
    {
      "file": "reads.fq.gz",
      "format": "FASTQ",
      "type": "DNA",
      "num_seqs": 5,
      "sum_len": 46,
      "min_len": 2,
      "avg_len": 9.2,
      "max_len": 20,
      "q1": 4.0,
      "q2": 10.0,
      "q3": 10.0,
      "n50": 10,
      "l50": 2,
      "nx": {"N10": 20, "N50": 10},
      "sum_gap": 0,
      "q20": 0.0,
      "q30": 0.0,
      "avg_qual": 0.0,
      "gc": 50.0,
      "sum_n": 0,
      "read_lengths": {
        "encoding": "sorted_rle",
        "values": [[2, 1], [4, 1], [10, 2], [20, 1]]
      }
    }
  ]
}
```

- 长度统计字段（`num_seqs`、`sum_len`、`min_len`、`avg_len`、`max_len`、`q1/q2/q3`、
  `n50`、`l50`）始终输出；`nx` 对应用户通过 `-N` 指定的 Nx 列表。
- `read_lengths.encoding` 为 `sorted_rle`：`values` 是按长度排序的 `[length, count]`
  列表，无损记录每一条 read 的长度（展开后即所有 read 的长度多重集），同时避免逐条
  存储带来的体积膨胀，可直接用于长度分布分析。
- 使用 `-a` 时额外包含 `sum_gap`、`q20`、`q30`、`avg_qual`、`gc`、`sum_n`；未使用
  `-a` 时不输出这些字段。
- 文件以 `.gz`/`.gzip` 结尾或指定 `--gzip` 时使用 gzip 压缩；`hist` 可直接读取。

## 与 seqkit 的统计口径

已经逐项核对：

- 长度包含 gap 字符；N50 以 `sum_len / 2` 为阈值
- 四分位采用 seqkit 的取法：奇数条数时中位数同时属于上下半区；
  偶数条数时正好对半切分
- `avg_len` 四舍五入（half away from zero）到 1 位小数
- 表格模式中 `Q1/Q2/Q3` 在 `-T` 下按 `%.0f`（round half to even）显示，
  非表格模式显示精确值（如 `1.5`）
- `GC(%) = (G + C) / sum_len`，仅对核苷酸类型计算
- `AvgQual = -10 * log10(mean(10^(-Q/10)))`
- 类型识别取第一条序列的前 10,000 bp，使用与 shenwei356/bio 相同的字母表判断

在测试数据（DNA/RNA/Protein/Unlimit、大小写、N、gap、CRLF、gzip、空文件、
单条超长序列等）上，`fast stats -a -T` 与 `seqkit stats -a -T` 的数值列完全一致
（仅全零长度记录的极端情况除外：seqkit 会输出 NaN/整数溢出，fast 输出 0）。

## 性能

测试环境：20 vCPU（Intel i9-10900X），Linux，page cache 热数据，输出重定向到
`/dev/null`，取 2–3 次运行中的最好成绩。默认块大小 16 MiB、20 线程。

### FASTQ（951 MB，240 万条 reads，100–300 bp）

| 工具 | 默认统计 | 全统计 `-a` |
| --- | ---: | ---: |
| `seqkit stats -T` | 0.77 s | 3.60 s |
| `fast stats -T` | **0.24 s**（RSS ≈ 46 MB） | **0.36 s**（RSS ≈ 46 MB） |
| 加速比 | **≈ 3.2×** | **≈ 10×** |

线程扩展（默认统计）：`-t 1` 0.51 s、`-t 4` 0.20 s、`-t 8` 0.20 s、
`-t 20` 0.24 s。8 线程附近吞吐最佳（内存带宽/超线程限制）。

### FASTA（546 MB，22 万条序列，50–5000 bp）

| 工具 | 默认统计 | 全统计 `-a` |
| --- | ---: | ---: |
| `seqkit stats -T` | 0.22 s | 1.38 s |
| `fast stats -T` | **0.13 s**（RSS ≈ 37 MB） | **0.18 s**（RSS ≈ 37 MB） |
| 加速比 | **≈ 1.7×** | **≈ 7.7×** |

### gzip（534 MB 压缩 → 951 MB 解压，951 MB FASTQ）

| 工具 / 输入 | 时间 | 峰值 RSS |
| --- | ---: | ---: |
| `seqkit stats -T`（普通 gzip） | 5.3 s | — |
| `fast stats -T`（普通单 member gzip） | **2.16 s** | ≈ 62 MB |
| `fast stats -T`（BGZF，块级并行） | **0.38 s** | ≈ 62 MB |

gzip 使用 `rapidgzip-core` 流式解码：BGZF 按块直接并行；普通 gzip 会根据
DEFLATE 块结构自适应选择 marker/window 并行或顺序解码。解压出的数据按记录边界
切块，由独立线程继续解压下一块，同时 rayon 在多个已解压块上并行处理；块缓冲数量
受内存预算限制，结果按输入顺序消费，不会把整个解压结果放进内存。

### 新子命令（page cache 热数据，输出到 `/dev/null`）

测试数据：537 MB FASTQ（150 万条 reads）、190 MB FASTA（100 万条序列）、
296 MB gzip FASTQ。

| 命令 | 时间 | 对照 |
| --- | ---: | --- |
| `fast head -n 1000000`（FASTQ） | **0.06 s** | `seqkit head` ≈ 0.35 s |
| `fast fq2fa`（FASTQ） | **0.16 s** | `seqkit fq2fa -w 0` ≈ 0.48 s |
| `fast fa2fq`（FASTA） | **0.08 s** | — |
| `fast merge`（537 MB + 537 MB） | **0.16 s** | `cat` ≈ 0.13 s（纯 I/O） |
| `fast head -n 1`（gzip FASTQ） | **0.02 s** | `seqkit head` ≈ 0.02 s |
| `fast head -n 1000000`（gzip FASTQ） | **0.94 s** | `seqkit head` ≈ 1.84 s |
| `fast fq2fa`（gzip FASTQ） | **1.28 s** | `seqkit fq2fa -w 0` ≈ 2.74 s |

`head` 对较小的 `-n` 会自动缩小块大小，避免为了前几条记录读取整个 16 MiB 块；
如果单条记录大于当前块，读取块会自适应增大（上限为 `-B`），避免成千上万次小读。
`head` 的 FASTQ 记录边界按实际行结构精确扫描，支持多行序列/质量。`fa2fq`/`fq2fa`
按记录边界切块并行转换，最后顺序写出以保持输入顺序；`fq2fa` 也会把多行 FASTQ
序列拼接成单行 FASTA。

### 大量小 gzip 文件合并

1000 个约 2.5 MiB 的 gzip FASTA 文件（解压后约 3.3 GiB），20 线程，page cache 热数据：

| 命令 | 时间 | 峰值 RSS |
| --- | ---: | ---: |
| 旧版 `fast merge ... -o /dev/null` | 15.68 s | ≈ 29 MB |
| 新版 `fast merge ... -o /dev/null` | **3.80 s** | ≈ 280 MB |
| 旧版 `fast merge ... \| gzip -6`（压缩输出） | 145.12 s | — |
| 新版 `fast merge ... -o merged.fa.gz` | **12.69 s** | ≈ 268 MB |

新版把 1000 个文件切成 10 组并发合并。组内按输入顺序处理，组间也按输入顺序拼接；
每个小文件只领取约 2 个解压线程，10 个组共同使用 20 线程；大文件则独占完整线程池。
每组输出先写临时文件，写线程在后续组仍在处理时按序号消费已完成的组文件并立即删除，
因此解压/压缩和最终拼接彼此重叠。峰值 RSS 会随并发组数增加，临时磁盘空间只保留尚未
轮到写出的组。gzip 输出时各组分别生成一个 member 并行压缩，最终只做字节拼接。

### 超大文件（冷缓存）

20 GB 的文件可以装进内存形成页缓存，重复运行几乎是纯 CPU 工作，多线程效果明显；
58 GB 这类超出内存的文件每次都要从磁盘读，瓶颈是磁盘带宽而不是 CPU。

对 951 MB 文件用 `posix_fadvise(DONTNEED)` 清空缓存后的实测（本地盘约 216 MB/s）：

| 工具 | 时间 | CPU 利用率 |
| --- | ---: | ---: |
| `seqkit stats -T` | 4.37 s | 27% |
| `fast stats -T` | 4.37 s | 41% |

两者都到达磁盘上限；fast 的读线程与解析线程重叠，CPU 利用率更高，但墙钟时间
不可能低于磁盘读取时间。可以先确认磁盘吞吐：

```bash
dd if=big.fq of=/dev/null bs=1M
```

如果磁盘上限远低于预期，建议把文件放到更快的存储。默认使用 32 路 `pread`
（相邻切片），对 SSD、RAID 阵列和并行文件系统都能提供足够队列深度；实测某
HDD RAID 冷区单流只有 3 MB/s，4 路并发可达 13 MB/s。只有在并发读导致明显
寻道抖动时才需要 `--read-threads 0`（顺序读）或调小数值。
