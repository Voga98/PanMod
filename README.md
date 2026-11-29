# PanMod 0.6.2

PanMod 是一个 R 包，用于计算人类分子修饰调控基因的表达评分，并结合表达与临床变量开展生存建模。Bulk 表达矩阵用 ssGSEA 评分，Seurat 对象用 UCell 评分。内置 14 类基因集，也可传入自定义列表。评分反映调控基因的相对表达富集。修饰水平或酶活性需要直接测量。

## 安装

包声明支持 R 4.2.0 及以上。本页的完整示例在 R 4.5.2 上验证。Seurat 评分和部分生存算法的依赖可能要求更新的 R 版本。

在仓库根目录从源码构建和检查。构建生成 `panmod_0.6.2.tar.gz`。运行 `R CMD check` 前按下方说明备齐 `DESCRIPTION` 中的建议依赖。

```r
install.packages(c("ggplot2", "glmnet", "rlang", "withr", "survival"),
                 repos = "https://cloud.r-project.org")
```

```sh
R CMD build .
R CMD check --no-manual panmod_0.6.2.tar.gz
```

在 R 中安装上一步生成的文件，或将路径指向已下载的 0.6.2 源码包。

```r
install.packages("panmod_0.6.2.tar.gz", repos = NULL, type = "source")
stopifnot(packageVersion("panmod") == "0.6.2")
library(panmod)
```

也可从 GitHub 安装。标签 `v0.6.2` 固定安装版本。

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github("Voga98/PanMod", ref = "v0.6.2", dependencies = NA)
stopifnot(packageVersion("panmod") == "0.6.2")
```

| 用途 | 额外依赖 |
| --- | --- |
| Bulk 网络图和主示例 | `igraph`、`ggrepel`。主示例同时需要 `metafor (>= 4.0-0)` |
| KM 风险人数表 | `patchwork`。主示例会把风险人数表放在 KM 曲线下方 |
| Seurat 评分 | `SeuratObject (>= 5.0.0)`、Bioconductor 的 `UCell (>= 2.12.0)` |
| 全部 117 套生存策略 | `randomForestSRC`、`CoxBoost`、`gbm`、`plsRcox`、`superpc`、`survivalsvm` |
| 原生非加性模型的 SHAP | `kernelshap`。主示例中的加性 Cox 使用精确分解 |
| PDF 出图 | 支持 Cairo 的 R 和系统安装的 Arial |

用 `install.packages()` 安装表中的 CRAN 包。按当前 R 版本匹配 Bioconductor，再用 `BiocManager::install("UCell")` 安装 UCell。可查看支持的 R 版本。[Bioconductor 版本对照](https://www.bioconductor.org/about/release-announcements/)

## 运行模拟示例

主示例模拟 152 名患者。A 有 72 人，B 由两个各 40 人的评估队列组成。脚本用模拟表达、年龄、分期和随访时间跑通 Bulk 评分、A/B 建模、KM、SHAP 和 Meta。设置随机种子后，每次运行都从头生成输入，图表与模型写到当前工作目录的 `demo_results/`。

下方展示两个模拟示例生成的全部 11 张图。用仓库 `main` 的示例脚本即可搭配安装好的 0.6.2 复现本页。[Bulk 评分](#基因集与-bulk-评分) · [Seurat 评分](#seurat-评分) · [模型比较与 KM](#ab-生存建模和四列比较图) · [SHAP 和 Meta](#shap-和多队列-meta)

```r
install.packages(c("igraph", "ggrepel", "metafor", "patchwork"),
                 repos = "https://cloud.r-project.org")
source(url("https://api.github.com/repos/Voga98/PanMod/contents/inst/examples/panmod_demo.R?ref=main",
           method = "libcurl", headers = c(Accept = "application/vnd.github.raw+json")))
```

### 基因集与 Bulk 评分

用 `names(modification_sets())` 查看内置名称。TSV 模板每行填写一个基因集和一个 HGNC 符号，列名为 `program` 和 `gene`。同一个基因可属于多个集合，每个集合内部会去重。主示例选取两个内置集和模板里的两个自定义集。将 `template` 换成你的 TSV 路径即可读取自己的基因表。[基因集模板](inst/examples/gene_sets.tsv) · [内置基因集及数据来源](inst/GENE-SET-SOURCES.md)

```r
template <- system.file("examples", "gene_sets.tsv", package = "panmod", mustWork = TRUE)
custom <- read.delim(template, colClasses = "character")
sets <- modification_sets(builtin = c("RNA m6A", "Lactylation"), custom = custom)
only_custom <- modification_sets(builtin = character(), custom = custom)

scores <- score_bulk(A$expression, gene_sets = sets)
scores$coverage
plot_scores(scores, cluster = "both", scale = "percentile")
plot_score_distributions(scores)
```

Bulk 输入为标准化数值矩阵，行名是 HGNC 符号，列名是样本 ID。可用 `as.data.frame(scores)` 提取样本表，用 `plot_score_network(scores)` 画相关网络，用 `plot_score_distributions(scores)` 获取逐集分布图。

![72 个模拟开发样本的两套内置与两套自定义基因集评分热图](man/figures/score_heatmap.png)

相关网络使用另外 144 个模拟 Bulk 样本。16 个节点对应全部 14 类内置基因集和模板里的两套自定义集。图中展示 Spearman 相关系数绝对值至少为 0.35 的连线，线宽表示相关强度。

```r
plot_score_network(network_scores, min_abs_cor = 0.35, label_mode = "name")
```

![144 个模拟样本的 16 节点基因集评分相关网络](man/figures/score_network.png)

四张分布图展示两套内置基因集和两套自定义基因集在开发样本中的评分分布。

| 内置基因集 | 自定义基因集 |
| --- | --- |
| ![RNA m6A 评分分布](man/figures/distribution_rna_m6a.png) | ![Panel A 评分分布](man/figures/distribution_panel_a.png) |
| ![Lactylation 评分分布](man/figures/distribution_lactylation.png) | ![Panel B 评分分布](man/figures/distribution_panel_b.png) |

### Seurat 评分

第二个脚本模拟 8 名患者的 2,400 个细胞，分成 6 个表达谱不同的群。四个面板使用同一份模拟二维坐标，颜色分别显示各基因集的 UCell 分数。脚本用 `score_seurat()` 对 RNA `counts` 层逐细胞评分，再用 `aggregate_scores()` 按患者取均值。真实对象若有 log-normalized RNA 层，可改用 `layer = "data"`，也可将已有的降维坐标传给 `plot_embedding()`。

```r
install.packages(c("SeuratObject", "BiocManager"), repos = "https://cloud.r-project.org")
BiocManager::install("UCell")
source(url("https://api.github.com/repos/Voga98/PanMod/contents/inst/examples/seurat_demo.R?ref=main",
           method = "libcurl", headers = c(Accept = "application/vnd.github.raw+json")))

cell_scores$coverage
as.data.frame(patient_scores)
embedding
```

![2,400 个模拟细胞在四套基因集上的 Seurat UCell 评分](man/figures/seurat_embedding.png)

### A/B 生存建模和四列比较图

`A` 和 `B` 各有一份基因 × 患者表达矩阵 `expression`，以及一份每人一行的临床表 `data`。用 `sample_id` 连接两者，`event` 为 1 表示事件、0 表示删失。示例的时间单位是月，AUROC 在 36 个月计算。用 `gene_sets` 指定候选时，程序取各集基因的并集。

```r
fit <- fit_ab_survival(
  A, B, horizon = 36, clinical = c("age", "stage"), stage = "stage",
  cohort = "study", gene_sets = sets, representations = "as_is",
  methods = c("ridge_cox", "elastic_net_cox", "lasso_cox"),
  gene_counts = c(12L, 24L), lambda_positions = c(6L, 15L, 24L)
)
fit$methods
plot_ab_comparison(fit, metric = "both")
plot_km(fit, time_label = "Time (months)", times = c(0, 12, 24, 36), risk_table = TRUE)
```

A 用于选模、拟合和确定高低风险截点，B 评估冻结模型。比较图每行是一种策略或临床 Cox 基线。四列依次为 C-index 的 A 和 B，以及时点 AUROC 的 A 和 B。KM 分面展示 A 和 B 的高低风险组，用同一 A 截点分组。下方列出每个时间点高、低风险组的人数。

![模拟队列四列比较图，含临床 Cox 基线和三种正则化 Cox 策略](man/figures/model_comparison.png)

![模拟队列 A、B 的 KM 曲线及风险人数表](man/figures/km.png)

需要比较原生算法组合时，用 `survival_combinations()` 查看 117 套策略，再通过 `combinations` 传策略编号或 `"all"`。结果中的 `$search` 记录每项尝试的状态，可用 `plot_ab_comparison(fit, top = 16)` 浏览领先策略。

### SHAP 和多队列 Meta

主脚本把 A 的冻结模型保存为 `demo_results/model.rds`。从该文件加载模型后，可解释 B 的预测分数，也可以用 `study` 分开评估 B 内的两个队列。

```r
model <- readRDS("demo_results/model.rds")
shap <- explain_survival(model, B$expression, B$data, background = A)
plot_shap(shap, top = 8L)
```

SHAP 图显示 B 队列中各变量对风险分数的贡献。每个点对应一名患者在该变量上的贡献，颜色表示变量的相对取值。

![模拟评估队列风险分数的 SHAP 蜂群图](man/figures/shap.png)

```r
evaluation <- evaluate_survival(model, B$expression, B$data, cohort = "study")
meta <- meta_survival(evaluation, type = "continuous")
meta$cohorts
meta$pooled
plot_meta(meta)
```

示例用连续风险分数计算队列 HR，再汇总共同效应和随机效应。森林图分列显示队列、事件数以及 HR 和 95% 置信区间。菱形的左右端对应汇总区间。`type = "group"` 用 A 的冻结截点比较高低风险组。Meta 所用的队列应采用一致的终点、起算时间和随访单位。

![两个模拟评估队列的 HR 及其 Meta 汇总森林图](man/figures/meta.png)

脚本生成样本评分、基因集覆盖率、模型指标、SHAP 排名、队列及汇总 HR，以及 PDF 图。R 脚本和小型快速示例随包安装。[Bulk 与生存示例](inst/examples/panmod_demo.R) · [Seurat 示例](inst/examples/seurat_demo.R)

## 授权与数据署名

PanMod 代码采用 MIT 许可，版权归浙江中医药大学张光霁课题组。随包数据按各自的来源条款署名。[MIT 许可证](LICENSE.md) · [内置数据来源](inst/GENE-SET-SOURCES.md)
