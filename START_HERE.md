# PathoSV 0.10.0 多中心科研分发版

2026-12-16 · Linux x86-64 · GRCh38 · 单样本胚系短读长全基因组测序

无组织或疾病时的使用方法见 [REVERSE.md](REVERSE.md)。本软件仅供科研使用，未经独立临床效能验证。

李昕发起软件开发，刘栩冰、沈浩煜开发算法。中国科学院上海营养与健康研究所李昕课题组维护。PathoSV 综合断点、读深、群体频率、组织表达和疾病表型等多模态证据，提供结构变异与组织特异基因剂量干扰的科研复核线索。仅供科研，未经独立临床效能验证。主表为空不能排除遗传病。

## 1　离线验收

在可写、可执行的 Linux 本地磁盘上，将压缩包与同名 .sha256 文件放入同一目录。建议路径使用英文且不含空格。以普通用户执行以下命令。需要 bash、GNU 基础工具、tar、gzip 和 flock。首次运行会将运行时绑定到当前目录。换位置时请重新解压。

```sh
sha256sum -c PathoSV-0.10.0-linux-x86_64.tar.gz.sha256
tar -xzf PathoSV-0.10.0-linux-x86_64.tar.gz
cd PathoSV-0.10.0-linux-x86_64
env -i PATH=/usr/bin:/bin LANG=C ./bin/self-test
```

要求校验通过，命令退出码为 0，终端显示两种输入的 26 张表一致、汇总库校验通过和缺失队列未评估。重复自检时指定新目录，例如 `./bin/self-test /data/pathosv_test_02`。样例为合成读段，只用于技术验收。

## 2　实际运行

使用与测序数据匹配、染色体带 chr 前缀的完整 GRCh38 FASTA。参考序列与索引由接收单位准备，命令和双端 FASTQ、BAM 示例见 README.md。使用去标识样本编号，每次运行指定新的输出目录。记录版本、REVISION、参考版本和 run.json。若使用临床上下文，请核实疾病、HPO、样本质控和家系信息。未提供时无法完成个体相关性判断。

## 3　结果复核

1. 先查 run.json 中 status 是否为 complete，确认覆盖范围、运行版本与组织。查看 PathoSV_clinical_review.html 及 clinical_sv_review.tsv，并核查补证表 clinical_recheck.tsv 和综合征表 syndrome_review.tsv。
2. PathoSV_report.html 与 integrated_candidates.tsv 用于扩展研究筛查。候选与高 TDR 均不能直接判定致病。结合原始比对、家系分离和独立方法复核重要发现。
3. 原集成人群频率表保留。无频率匹配代表未知。单独的原始调用复现筛查默认使用 196 份 1KG 样本，未评估 GTEx 原始复现。复现提示复核，不等价于人群频率或假阳性。深度未评估表示缺可用证据，不能解释为正常拷贝数。
4. 运行错误请记录阶段、版本、操作系统与脱敏报错。请勿在公开问题区上传真实样本、读段、变异或患者报告。

论文与引用见 CITATION.cff。源码与反馈 https://github.com/xlilab/PathoSV

## 4　新版报告使用说明

在浏览器中打开 PathoSV_clinical_review.html。顶部按原始顺序列出主表候选。“完整明细与附录”保留原有全部分流证据与技术报告链接。“打印复核摘要”仅打印摘要，完整复核请同时保留整个输出目录。图表离线可用。

单疾病基因缺失仅在参考文件校验通过、转录本匹配且目标组织 TDR 与原表一致时绘图。按 GENCODE v26 外显子重叠筛选转录本，使用 55 组织参考表达矩阵计算受影响 TPM 与基因总 TPM 之比。总 TPM 为零时不计算，低于 1 的提示仅用于阅读。其余结构变异参阅断点与原始证据。事件最高值不能替代疾病基因分值。run.json 中 report_visuals 分别记录主表事件数 primary、复算通过数 verified 和尝试复算但未通过数 unverified。

原指定组织分级沿用 0.9.1。请在新目录安装，勿覆盖已有环境。若使用随包脚本，可用 bash install-0.10.0.sh 一次完成归档校验、初始化与自检。
