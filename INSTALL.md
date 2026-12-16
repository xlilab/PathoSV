# PathoSV 0.10.0 安装与验收

Linux x86-64 · GRCh38 · 单样本胚系短读长全基因组测序 · 科研用途

若没有组织或疾病信息，可省略 --tissue 和 --clinical-context。见 [探索排序及复核规则](docs/REVERSE.md)。随附完整离线包时，直接使用本地文件。

| 你的目标 | 准备材料 | 操作 |
|---|---|---|
| 首次安装 | 完整运行包和安装脚本 | [一条命令安装](#install) |
| 仅传一个文件 | 完整运行包 | [包内自检](#single) |
| 已安装 0.10.0 | 现有安装目录 | [检查环境和参考](#reference) |
| 复现和开发 | 冻结源码和已验收的运行包 | [验证源码](#source) |

<a id="install"></a>

## 首次安装

从 [GitHub Release v0.10.0](https://github.com/xlilab/PathoSV/releases/tag/v0.10.0) 下载以下两个文件。分析主机无法联网时，可在其他电脑下载后一起拷入。

- [完整 Linux 运行包 PathoSV-0.10.0-linux-x86_64.tar.gz](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-linux-x86_64.tar.gz)（348.7 MiB，365,586,706 字节）
- [安装脚本 install-0.10.0.sh](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/install-0.10.0.sh)

GitHub 的 Source code、Download ZIP 或 git clone 提供源码，不包含完整运行环境及配套注释。日常分析请选择完整运行包。

将运行包和安装脚本放在同一目录。使用普通用户，选择可写、允许执行的本地磁盘。建议安装路径只使用英文字母、数字、点、下划线和连字符。除压缩包外，建议预留至少 2 GB 空间用于安装及合成测试。正式分析另计。

```bash
bash install-0.10.0.sh
```

安装脚本不联网，无需 sudo、Conda 或预装 Python。需要 Bash、GNU 基础工具、tar、gzip 和 flock。脚本校验固定摘要，创建新目录并执行包内自检。若压缩包在其他目录或需指定安装位置，可以改用以下命令，先把路径换成本机实际路径。

```bash
bash install-0.10.0.sh /data/PathoSV-0.10.0-linux-x86_64.tar.gz /data/PathoSV-0.10.0
```

**验收成功**时，命令退出码为 0，末尾显示 `PASS PathoSV 0.10.0 installed`。默认目录为 `PathoSV-0.10.0-linux-x86_64`。其中 `install.log` 保存检查记录，`PathoSV-offline-test/from_fastq/` 和 `from_bam/` 各有一份 `run.json` 和 `PathoSV_clinical_review.html`。合成样例无需完整参考，验收比较两条输入路径的 26 张结果表。

<details>
<summary>可选 · 在联网 Linux 主机上下载两个文件并核对脚本 SHA-256</summary>

在联网主机的新目录运行以下命令。网络通畅时可直接安装；如分析主机无法联网或下载较慢，可在其他电脑下载并传入。完整运行包支持断点续传；请勿将远端脚本直接通过管道交给 Bash 执行。

```bash
mkdir PathoSV-download && cd PathoSV-download
base=https://github.com/xlilab/PathoSV/releases/download/v0.10.0
curl -fL --retry 3 -C - -O "$base/PathoSV-0.10.0-linux-x86_64.tar.gz" &&
curl -fL --retry 3 -O "$base/install-0.10.0.sh" &&
  echo '450b71d841a5f4021ecd2b52fcc8856b424780bc01fe24fd62c8904446f96d5f  install-0.10.0.sh' | sha256sum -c -
```

若当前即为分析主机，且上面校验通过，执行 `bash install-0.10.0.sh`。网络获取失败不代表软件安装失败；可改用同一摘要的离线包。

如已下载两个脚本，也可将 [installers.sha256](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/installers.sha256) 放在同一目录，运行 `sha256sum -c installers.sha256` 同时核对两者。

</details>

完整运行包 SHA-256

```text
9828f3c61dab7eac8cc71c0782bd350277fb35950601a051922968e42c3065ba
```

<a id="single"></a>

## 仅下载完整运行包

只传一个文件时，选择 [PathoSV-0.10.0-linux-x86_64.tar.gz](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-linux-x86_64.tar.gz)。运行环境、注释、表达矩阵和合成测试均在包内。请在全新目录执行，校验失败或目标已存在时停止。真实样本另备匹配的 GRCh38 参考。

```bash
(
  set -eu
  echo '9828f3c61dab7eac8cc71c0782bd350277fb35950601a051922968e42c3065ba  PathoSV-0.10.0-linux-x86_64.tar.gz' | sha256sum -c -
  test ! -e PathoSV-0.10.0-linux-x86_64
  test ! -L PathoSV-0.10.0-linux-x86_64
  tar --no-same-owner -xzf PathoSV-0.10.0-linux-x86_64.tar.gz
  cd PathoSV-0.10.0-linux-x86_64
  env -i PATH=/usr/bin:/bin LANG=C ./bin/self-test
)
```

自检退出码应为 0。查看 `PathoSV-offline-test/auto_fastq/PathoSV_clinical_review.html` 可核对无组织输入的科研探索结果。此路径直接运行包内自检，无需再次运行外部安装脚本。

<a id="reference"></a>

## 检查已有安装和实际参考

进入已安装目录。以下以默认位置为例。

```bash
cd PathoSV-0.10.0-linux-x86_64
./bin/pathosv doctor
./bin/pathosv tissues
```

已验证的安装可直接使用。重新运行自检时，使用新目录，如 `./bin/self-test "$PWD/test-02"`。初始化后不要移动安装目录。

准备与数据匹配、染色体带 chr 前缀的完整 GRCh38 FASTA，使用可写的参考目录。FASTA、索引和 JSON 清单放在同一目录。下面假设已有匹配的 .fai 和 BWA 索引。请改为实际的绝对路径。

```bash
ref=/data/reference/GRCh38
./bin/pathosv prepare-reference --reuse-indices --fasta "$ref/GRCh38.fa" --output "$ref/reference.json"
./bin/pathosv doctor --reference "$ref/reference.json"
```

- 仅分析 BAM 时，给两条命令都加上 `--bam-only`，只需准备 FASTA 和 .fai。
- 没有索引时，在独立可写目录中放置 FASTA，去掉第一条命令的 `--reuse-indices`。请勿重建或覆盖共享索引。
- 已有匹配的 reference.json 时，直接运行第二条命令。切勿仅凭文件名推断参考一致。

确认参考后，按[0.10.0 示例](docs/linux-usage.md#run-from-fastq-or-bam)选择 FASTQ 或 BAM。每次运行指定新的结果目录。先检查 run.json 的 status 是否为 complete。

<a id="source"></a>

## 源码复核（可选）

日常分析只需上面的运行包。复现源码时，请使用 Release 单独提供的 [PathoSV-0.10.0-source.tar.gz](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-source.tar.gz) 和 [verify-source-0.10.0.sh](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/verify-source-0.10.0.sh)。将两者放在已安装目录的上一级，执行以下命令。

```bash
(
  set -eu
  echo 'c5f01ea8ce75dfd7092b2b0188c40f050355a566a9b68daa1132acd9d8d7b773  PathoSV-0.10.0-source.tar.gz' | sha256sum -c -
  echo 'b8493360dcd2860f95786a7f1f7074fc83e333c3555badbaa0db611a29446d1d  verify-source-0.10.0.sh' | sha256sum -c -
  test ! -e PathoSV-source
  test ! -L PathoSV-source
  tar --no-same-owner -xzf PathoSV-0.10.0-source.tar.gz
  bash verify-source-0.10.0.sh PathoSV-source PathoSV-0.10.0-linux-x86_64
)
```

**版本提示**　GitHub 自动生成的 v0.10.0 Source code ZIP、tar.gz 及该标签的克隆缺少 `src/background_signal.py`。旧脚本在导入资源前先检查该文件，因此直接使用这三种来源会报错。完整运行包和上述专用源码包均包含此文件。历史标签保持原样。

脚本检查版本并在新工作目录内导入 18 项资源，执行源码测试和合成 FASTQ/BAM 验收。完成时显示 `PASS PathoSV 0.10.0 source verification`。默认输出为 PathoSV-source-test，可用第三个参数指定新目录。无需修改源码树或另装两套 Python。自行配置环境的开发者可参考 [SOURCE_SETUP.md](docs/SOURCE_SETUP.md)。

## 常见问题

| 现象 | 处理 |
|---|---|
| Missing 或 SHA-256 mismatch | 确认拿到完整的 Linux 运行包。不要把源码 ZIP 改名使用。 |
| Target exists | 脚本保留已有目录。已完成安装可直接执行 doctor，中断后选择新的安装目录。 |
| Permission denied | 使用可写且允许执行的 Linux 本地目录，检查磁盘挂载和路径权限。 |
| 缺少注释文件或 Python 模块 | 普通使用请运行包内 bin/pathosv。开发者先完成上面的源码复核。 |
| GRCh38 reference mismatch | 核对原始比对参考、染色体名称、长度与索引。勿使用合成测试的参考分析实际样本。 |

**证据范围**　历史 AF 明细可能以 0 占位。0.10.0 复核请同时检查 candidate_svs.tsv 的 background_match_status 与 background_match_count。无匹配表示频率未知。原多队列频率表保留，额外原始调用复现默认只评估 196 份 1KG 样本，GTEx 复现字段空白表示未评估。自检通过仅证明该环境完成技术流程。未完成独立临床验证，主表为空不能排除疾病。

如需帮助，请联系 [李昕课题组](mailto:lixin@sinh.ac.cn)。反馈请附版本、REVISION、操作系统及脱敏报错。请勿在公开问题区上传患者数据或真实样本报告。
