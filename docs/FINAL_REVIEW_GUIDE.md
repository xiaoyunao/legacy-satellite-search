# 最终人工审核

## 当前审核 · dr11-candidate-catalog-v1

已结束本版审核。冻结的 PDF 和原 CSV 留存，最后 48 条以用户对话确认导入，合计 243 条且待审为零。以下是本版归档说明。

打开私有目录 `results/v14/human_review/final_private/dr11-candidate-catalog-v1/remaining_review.pdf`。评分表是同目录的 `remaining_assessment.csv`。保留已有的工作副本；按页眉编号填写 assessment（1 保留、0 剔除），notes 可空。编号和行序已冻结，页码仅用于翻页。

全册 48 页。每页上方是 1.5° 宽场（σ = 1.62′），下方是 0.5° 核心场（σ = 0.5′）。两组都使用同一保存的入选模式、中心、半径、距模和成员概率。每组六幅依次展示 CMD 筛选的点源、扩展源、局部超额、径向剖面、核心 CMD 与对照 Hess 图，以及按面积缩放的 Hess 差。灰色标记实际覆盖不足。

原有 195 条判读已经封存。48 条最后判读已经导入，总判读数为 243，符合准入条件且评分为空的对象为 0。以前的主册、S/N 增补册和 HTML 目录存作历史记录。

<details><summary>历史版本与当时的审阅说明（已归档）</summary>

## 2026-12-09 增补册

主册与 S 系列共 162 条人工 assessment 已封存。本次只需查看项目私有目录 `post_review_20261209/additional_review.pdf` 中的 33 个 N 编号，在同目录 `additional_review.csv` 的 assessment 栏填 1（保留）或 0（剔除）。N 编号沿用 157 个机器核查单元的固定顺序，间断是正常的。原两份表和图册保留用于追溯。下文记录原发布方式。[本轮科学报告](../results/v14/post_review_20261209/science_report.md)。

正式版本为 **v14-final-4**。核对 [发布记录](../results/v14/human_review/final_review_release.json) 的版本和就绪状态。

打开 ZIP 中的 `review_main.pdf`。从第 1 页到第 120 页，每页只审核一个号码。上半页是 1.5° × 1.5°、Gaussian σ = 1.62′ 的宽场，下半页是 0.5° × 0.5°、Gaussian σ = 0.5′ 的核心场。两组图来自同一保存的代表性模式。页眉的 C TS 是已存拟合值，天空背景和机器分组在匿名阶段保留在私有档案。

六面板依次显示 CMD 筛选后的恒星、扩展源、局部 on–off 超额、径向剖面、核心 CMD 与对照 Hess，以及按面积比较的 Hess。密度和局部统计灰区对应覆盖或背景面积不足。拥挤图中的成员标记只显示可复现的子集，图像统计使用完整选择样本。

12 月科学收尾补充了 42 个本来未进入主册、且具有联合 A/C 证据的独立审核单元。请同一次打开 closure_addendum.pdf 判读 S01–S42，填 closure_review.csv，或在聊天按编号反馈。增补使用原双尺度版式，单独统计这部分评级。原主册仍是编号 1–120。 [本轮科学报告](../results/v14/science_closure_20261209/science_closure_report.md)

## 记录评级

在 `review.csv` 给 1–120 每个主编号填写一行。增补表只记录 S 编号。请另存完成的 CSV，包内空表保持原样。

| assessment | 含义 |
| --- | --- |
| `follow_up` | 空间和 CMD 证据值得进一步观测 |
| `uncertain` | 数据仍支持多种解释 |
| `artefact_or_background` | 图像、源碎片或背景结构可以解释 |
| `unassessable` | 现有图件或观测面积不足以判断 |

`confidence` 和 `notes` 可选。需要核对其它距离或尺度解时，用 `index.csv` 跳到 `review_supplement.pdf` 中相应编号，例如 `15-a`。附录只作参考。`machine_screened.pdf` 独立记录不在主样本中的 43 个单元，这些编号无需评分。

## 封存之后

交回填写后的 CSV，系统按当前版本的发布哈希与编号核对并封存原判断。之后可关联确切坐标、全部 C 模式、环境、审计概率和源图像。最终候选全天图使用实际通过审核的跟进样本。详见 [双尺度图件的科学说明](SURVEY63_REVIEW.md)。

</details>
