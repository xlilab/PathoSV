# PathoSV 0.10.0　结构变异与组织表达联合解读

科研用途　·　单样本胚系短读长全基因组测序　·　Linux x86-64　·　GRCh38

## 安装与检查

将同版本安装脚本和运行包放入同一目录。在可执行且可写的本地磁盘上，以普通用户操作。安装目标使用新的英文路径。无需联网、sudo 或已有 Python 环境。

~~~bash
sha256sum -c PathoSV-0.10.0-linux-x86_64.tar.gz.sha256
bash install-0.10.0.sh
~~~

确认命令退出码为 0，末行附近应出现 PASS PathoSV 0.10.0 installed。先在安装目录内查看 PathoSV-offline-test/auto_fastq/PathoSV_clinical_review.html。自检使用局部合成参考和合成读段。安装后请勿移动已初始化的环境。重新安装时保留旧版环境供历史结果复核。

## 分析自己的样本

使用本单位准备的完整 GRCh38 参考序列，染色体带 chr 前缀。已有 BAM 应使用比对时的参考。按包内 README.md 准备并检查 reference.json。使用去标识样本代号，每次指定全新的输出目录。

~~~bash
cd PathoSV-0.10.0-linux-x86_64
./bin/pathosv run --bam S01.bam --sample S01 --reference /refs/reference.json --output result01
~~~

不指定组织和疾病时，程序按 55 个参考来源的表达谱、转录本破坏比例、频率和结构证据给出至多三条缺失复核线索。已知组织时可加 --tissue Retina 等参数。表型和疾病输入见包内文档。缺失之外的结构事件另列，不能沿用缺失分数推断其作用方向。

## 结果核对

先在 run.json 确认 status 为 complete，再打开 PathoSV_clinical_review.html。本版的科研探索与临床证据表分开。AUTO 模式下旧版单组织表仅含表头。探索时按需核查以下输出。

| 文件 | 用途 |
|---|---|
| research_top3.tsv | 候选及复核顺序，允许空表 |
| research_screen.tsv | 补充频率来源、匹配区间、断点及疑似逆转录拷贝证据 |
| reverse_diseases.tsv | 疾病关联、遗传模式及未入选原因 |
| reverse_tissues.tsv | 各参考来源的表达量、TDR 和排序 |
| sv_burden_audit.tsv | 原始判读、群体频率、技术和读深证据 |

补充索引为历史数据的筛查子集，未命中无法证明罕见。无读深证据与读深明确相反须分开处理。疑似加工假基因不能单凭接头证据确定插入位置。参考表达谱不能代替患者实测表达。检测结果不作独立诊断或排除依据。

方法说明见 REVERSE.md。日常安装仅需运行包和脚本。源码独立验收可在同一父目录解压 PathoSV-0.10.0-source.tar.gz，运行以下命令。

~~~bash
bash verify-source-0.10.0.sh PathoSV-source PathoSV-0.10.0-linux-x86_64
~~~

项目维护单位为中国科学院上海营养与健康研究所李昕课题组。联系邮箱 lixin@sinh.ac.cn。论文 https://doi.org/10.1186/s13073-026-01653-7 ，代码仓库 https://github.com/xlilab/PathoSV 。
