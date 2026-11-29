# PanMod 0.6.2 内置数据来源

`regulator_sets.tsv` 收录泛癌分子修饰研究图 1 实际用于评分的成员。课题组以 2026-11-20 的修饰基因清单为起点，在人类 HGNC 基因标识下去重，并保留进入图 1 公共表达背景的条目。表中有 14 类、1,238 条基因集成员记录和 1,222 个不同的基因。一个基因可以属于多个集合。字段 `direct_source_ids` 记录课题组的来源编号，多个编号用顿号分隔。

## 来源编号与成员数

表中计数按来源计算。同一成员有多个来源时在对应行各计一次。

| 编号 | 基因集 | 条目数 | 原始来源或编目参考 |
| --- | --- | ---: | --- |
| S01 | Phosphorylation | 518 | MSigDB C5 GO:MF，GO:0004672。[Protein kinase activity](https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/GOMF_PROTEIN_KINASE_ACTIVITY.html) |
| S02 | Phosphorylation | 153 | MSigDB C5 GO:MF，GO:0004721。[Phosphoprotein phosphatase activity](https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/GOMF_PHOSPHOPROTEIN_PHOSPHATASE_ACTIVITY.html) |
| S04 | Ubiquitination | 364 | HGNC 泛素连接、结合和去泛素化基因家族。[HGNC 数据](https://www.genenames.org/download/statistics-and-files/) |
| S05 | Ubiquitination | 2 | Reactome 泛素活化酶条目。[R-HSA-8852135](https://reactome.org/content/detail/R-HSA-8852135) |
| S08 | SUMOylation | 16 | Reactome SUMO 通路中选取的添加和去除因子。[R-HSA-2990846](https://reactome.org/content/detail/R-HSA-2990846) |
| S09 | Neddylation | 10 | Reactome NEDD8 通路中选取的添加、加工和去除因子。[R-HSA-8951664](https://reactome.org/content/detail/R-HSA-8951664) |
| S13 | ADP-ribosylation | 22 | 课题组整理的因子名单，编目参考 ADPriboDB 2.0。[编目所列预印本](https://pmc.ncbi.nlm.nih.gov/articles/PMC7523110/) · [正式论文](https://doi.org/10.1093/nar/gkaa941) |
| S14 | DNA 5mC | 3 | Reactome DNA 甲基化条目中的 DNMT 家族。[R-HSA-5334118](https://reactome.org/content/detail/R-HSA-5334118) |
| S15 | DNA 5mC | 3 | Reactome 5mC 羟化条目中的 TET1、TET2、TET3。[R-HSA-5221014](https://reactome.org/content/detail/R-HSA-5221014) |
| S16 | Lactylation | 2 | Li 等报道的 AARS1、AARS2。[Nature 2024](https://doi.org/10.1038/s41586-024-07992-y) |
| S17 | Lactylation | 3 | Moreno-Yruela 等报道的 HDAC1–3。[Science Advances 2022](https://doi.org/10.1126/sciadv.abi6696) |
| S18 | Lactylation | 1 | Zhang 等研究中的 EP300。[Nature 2019](https://doi.org/10.1038/s41586-019-1678-1) |
| S42 | Lysine acetylation | 28 | HGNC 赖氨酸乙酰转移酶、HDAC 与 sirtuin 家族。[HGNC 数据](https://www.genenames.org/download/statistics-and-files/) |
| S43 | Histone lysine methylation | 36 | HGNC 组蛋白赖氨酸甲基转移酶及去甲基化酶家族。[HGNC 数据](https://www.genenames.org/download/statistics-and-files/) |
| S44 | Histone lysine methylation | 15 | Reactome 组蛋白赖氨酸去甲基化条目中选取的因子。[R-HSA-3214842](https://reactome.org/content/detail/R-HSA-3214842) |
| S45 | S-palmitoylation | 29 | HGNC DHHC 型锌指蛋白及去棕榈酰化酶家族。[HGNC 数据](https://www.genenames.org/download/statistics-and-files/) |
| S46 | Mucin-type O-GalNAc | 18 | HGNC 多肽 N-乙酰半乳糖胺转移酶家族。[HGNC 数据](https://www.genenames.org/download/statistics-and-files/) |
| S63 | RNA m6A | 17 | 课题组整理的核心名单，17 个成员均可在 Chen 等的补表 S1 找到。[Chen 等 2023](https://doi.org/10.3389/fimmu.2023.1019445) |
| S64 | RNA m5C | 9 | 课题组整理的核心名单，9 个成员均可在同一补表的 m5C 条目中找到。[Chen 等 2023](https://doi.org/10.3389/fimmu.2023.1019445) |
| S65 | RNA m1A | 8 | 课题组整理的核心名单，8 个成员均可在同一补表的 m1A 条目中找到。[Chen 等 2023](https://doi.org/10.3389/fimmu.2023.1019445) |

## 数据署名

- S01 与 S02 来自 MSigDB 2026.2.Hs，对应 Gene Ontology 2026-07-26。MSigDB 两个源页面均标明 CC BY 4.0，版权为 2004–2026 Broad Institute, Inc.、Massachusetts Institute of Technology 和 Regents of the University of California。PanMod 对成员做 HGNC 映射及去重，并按研究公共表达背景筛选。Gene Ontology 数据也按 CC BY 4.0 署名。[MSigDB 许可条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [GO 许可与引用](https://geneontology.org/page/use-and-license) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- HGNC 基因符号、编号与家族注释使用 HUGO Gene Nomenclature Committee 数据，HGNC 标明 CC0。Reactome 数据和数据衍生文件按其协议为 CC0。对应来源编号见上表。[HGNC 许可](https://hgnc.genenames.org/about/license/) · [Reactome 许可](https://reactome.org/license/)
- S63–S65 保留课题组的原编号。编目引用 MODOMICS 作为修饰类型参考。用 HGNC 统一基因符号后，34 个成员均匹配 Chen、Wang 和 Hua 的补表 S1 中相应的修饰类别。作者页面标注 CC BY。[MODOMICS 2025](https://doi.org/10.1093/nar/gkaf1284) · [Chen 等 2023 与补表](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1019445/full#supplementary-material)
- 文献编目条目保存基因符号、HGNC 编号和来源编号。论文及数据库中的图表、原始文件和许可适用各自条款。

## Bulk 排序背景

`bulk_background.txt` 是研究图 1 的 15,855 个 HGNC 基因符号，保留选定表达行的顺序。图 1 使用 UCSC Xena 的 TCGA Pan-Cancer Atlas EB++ 批校正 RSEM RNA-Seq v2（2016-12-29），以参与评分的样本中表达值均为有限数且可唯一匹配 HGNC 的基因为共同排序背景。该文件内容仅为基因符号。感谢 The Cancer Genome Atlas Research Network、UCSC Xena 与 HGNC 提供数据和注释。[Xena 数据集](https://xenabrowser.net/datapages/?dataset=EB%2B%2BAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena&host=https%3A%2F%2Fpancanatlas.xenahubs.net) · [NCI 的 TCGA 引用指引](https://www.cancer.gov/ccg/research/genome-sequencing/tcga/using-tcga-data/citing)

`survival_combinations.tsv` 是 PanMod 0.6.2 使用的策略配置表，记录策略编号、特征筛选器及拟合器。策略组织方式参考 Mime。[Liu 等 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11269309/)
