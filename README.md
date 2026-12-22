# 两组独立样本的定量蛋白组分析

这个仓库只负责通用计算。给定蛋白组强度矩阵、前体矩阵、样本表、参考蛋白序列和基因集合库，程序从所有输入行开始，输出每行的去向、全表差异结果、序列支持、敏感性分析和全库富集。程序不接收候选清单，不从以往报告读入结果，也不要求产生特定数量的阳性结果。

这是从既有工程拆出并改写的通用版本。它与最初使用的研究程序有区别，不能用来证明历史选题经过盲选或事前登记。实际的样本、结果、专题取舍与研究者的后续解释均不随仓库发布。

## 先用模拟数据试跑

在仓库根目录运行下列命令。需 R、CRAN 包 `data.table`、`statmod`、`fastmatch`、`digest`，以及 Bioconductor 包 `limma`、`fgsea`、`BiocParallel`。脚本不会联网或安装依赖。若使用自定义包库，请在启动 R 之前设置好库路径。

```sh
Rscript --vanilla tests/example.R demo_input
Rscript --vanilla run.R demo_input demo_output
Rscript --vanilla tests/verify.R demo_input demo_output
Rscript --vanilla draw.R demo_output overview.pdf
```

对照测试可以用 `Rscript --vanilla tests/example.R null_input null` 生成不加入组间效应的随机样本，再运行 `Rscript --vanilla run.R null_input null_output`。随机数据可能产生偶然差异。两个示例都没有固定期望名单。测试生成器和核对程序不参与正式分析。

- 运行 `run.R` 时第二个参数必须是输入目录之外尚不存在的新目录。每次独立运行。请检查进程退出状态、`run.log` 和 `output_manifest.tsv`，失败运行的部分输出不能用于推断。
- 本版测试环境包含 R 4.6.1，data.table 1.18.6.1，limma 3.68.5，statmod 1.5.2，fastmatch 1.1-8，digest 0.6.39，fgsea 1.38.0，BiocParallel 1.46.0。每次运行记录实际版本。
- 日志和清单含本机路径，原始表和输出表可能含样本信息。请放在受控的本地位置。

## 输入约定

将下列文件放在一个独立目录，作为 `run.R` 的第一个参数。所有矩阵用制表符分隔，首行为列名。使用未取对数的线性强度。按名称匹配定量列，不依赖列的位置。

| 文件 | 必需内容 |
|---|---|
| `samples.tsv` | `instrument` 是矩阵中的定量列名，`sample` 是样本名，两列须各自唯一。`group` 只能取 `reference` 或 `comparison`，每组至少三个独立样本。`minute` 为连续采集时间，单位为分钟，各值须有限且不重复。 |
| `report.pg_matrix.tsv` | `Protein.Group` 及全部仪器定量列。多登录号用分号分隔。首个登录号在全表中必须唯一。 |
| `report.pr_matrix.tsv` | `Protein.Group`、`Proteotypic`、`Stripped.Sequence`、`Modified.Sequence`、`Precursor.Charge` 及相同的仪器定量列。 |
| `reference.fasta` | 与定量时匹配的完整 Swiss-Prot 格式参考库。头部 `>sp\|登录号\|条目`，基因符号来自 ` GN=`。缺符号者可以保留在蛋白组层。 |
| `gmt/*.gmt` | 每行依次为集合名、说明、各成员符号。文件名排序后整体读取，集合名须跨文件唯一。提供与研究对象匹配的完整版本化集合库，成员符号须与参考库一致。 |

样本到组别的映射、独立培养、配对、批次和用药状态必须由研究记录支持。程序不推断这些信息。未配对设计不能直接用于配对、重复测量或把技术重复当作独立样本的比较。时间调整无法识别与分组完全重合的批次跳变。

## 从输入到输出

1. [读取及核对](R/inputs.R) 对非正数和非有限值按缺失处理，不填补。以全表各样本有效强度之和计算缩放因子，再取 log2。每条记录的去向在 `row_accounting.tsv`。
2. [拟合模型](R/models.R) 默认要求每组至少两个有效值。效应方向为 comparison 减 reference，`ratio` 为原尺度比值。零效应检验与超过幅度阈值的 TREAT 检验分别在受检全表做 BH 校正。主差异标记 `primary` 只用后者。零效应的逐项区间未校正筛选或多重比较。
3. [核对序列](R/peptides.R) 在标为 `Proteotypic = 1` 且所有样本都有定量的同修饰、同电荷前体中，核对 I/L 等价后的完整序列是否只归属一个参考蛋白。每个样本内按序列取中位数，沿用蛋白组矩阵的列缩放因子。序列支持不能代替独立样本。
4. [输出差异和敏感性标记](R/decisions.R) 保留两个方向。主差异中定量完整、单登录号、至少两个合格序列同向且同向过半的行标记为 `supported`。`stable` 另要求替代归一化及线性时间模型过线且同向，逐次留一的效应均保持同向且超过幅度门槛。留一固定原缩放因子。敏感性分析共用样本，不能视为独立复现。所有受检条目均进入 `decisions.tsv`，包括未通过者。
5. [全库分析](R/sets.R) 每个基因在受检的单登录号条目中按定量覆盖度、平均强度和登录号选择代表。在全体可排序代表中用带方向的零效应 moderated t 运行预排序 GSEA。CAMERA 用完整定量代表重建集合。ORA 在有集合注释的代表中对上升和下降分开检验。GSEA、CAMERA 分别跨库做 BH，ORA 跨库和方向合并做 BH。前缘只作描述性附注，不决定 `primary`、`supported` 或 `stable`。 `all_sig_edges` 统计与该蛋白变化方向一致的显著集合前缘次数。`any_edge` 表示该行已满足 `stable` 且上述次数大于零。
6. [可选绘图](draw.R) 从结果表绘制 PCA 及全体受检条目的火山图，颜色来自 TREAT 主判定，高度来自双侧零效应检验的原始 P。PCA 需要可用的前两个成分。两图均不挑选个别蛋白。

主参数集中在 [run.R](run.R)。默认效应门槛为 1.5 倍，BH 校正 P 小于 0.05，集合交集大小范围为 15 至 500。选择这些门槛与集合库会影响结果。请在解释前说明取舍。全部富集结果见 `gsea_all.tsv`、`camera_all.tsv`、`ora_all.tsv`。不要把多个重叠集合中的前缘出现次数解释成独立重复或功能的重要性排名。

## 审阅时如何核对

请记录 Git 提交号和文件行号。建议先检查每步的统计分母和比较单位，再检查数据行能否追溯、不同方向是否对称、空结果是否被允许以及实际运行调用了哪些文件。[核验程序](tests/verify.R) 从输入强度另算组间效应，检查行对齐、BH 调整和若干字段约束。它不能证明研究设计、样本来源或因果解释成立。
