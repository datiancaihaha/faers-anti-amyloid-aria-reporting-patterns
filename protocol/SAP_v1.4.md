# 统计分析计划 SAP v1.4

版本日期：2026-08-13  
定位：v1.3主要estimand不变、冻结人工词典和病例裁定实施版。

## 1. 目标与解释边界

主要目标是在FAERS/AEMS严格ARIA报告中比较donanemab与lecanemab的四类报告/编码模式：E-only、H-only、E+H、unspecified。研究单位为安全性报告，不是接受治疗者；所有概率、概率差和OR均为报告样本量，禁止解释为发生风险、治疗效应或因果效应。

JADER只用于外部情境化。FAERS submission type与JADER report context均不等同于临床研究设计；JADER“試験”不写成随机对照试验。

## 2. 分析人群

FAERS严格ARIA队列共1,570份唯一报告：donanemab 782，lecanemab 788。四类计数为：

- donanemab：E-only 265、H-only 184、E+H 183、unspecified 150；
- lecanemab：E-only 248、H-only 217、E+H 233、unspecified 90。

JADER严格ARIA情境化队列共92份报告：donanemab 51，lecanemab 41。

## 3. 主要estimand与时间设计

四分类结局以E-only为参考。主要比较为产品项的3自由度似然比总体检验，类别特异RRR仅作支持。并列报告以下设计，不择优挑选：

1. Accelerated-approval alignment：lecanemab 2023Q1、donanemab 2024Q3，Q0–Q7；
2. Traditional/access alignment：lecanemab 2023Q3、donanemab 2024Q3，Q0–Q7；
3. Common calendar：2024Q3–2026Q2；
4. Full available：全部严格ARIA报告。

产品对齐设计调上市后季度；共同日历设计调连续日历季度。产品、产品特异上市后时间和连续日历时间不同时进入同一模型。

## 4. 两阶段模型

第一阶段：typed（E/H已分型）对unspecified的二项Logistic。第二阶段：已分型报告中的E-only、H-only、E+H多项Logistic。协变量为submission type、设计特异时间、年龄类别、性别类别、报告者类别、国家类别及其他伴随药物负担。缺失值采用显式unknown层级；完整病例仅作敏感性。

标准化至各设计合并经验协变量分布，输出两药标准化报告概率及lecanemab−donanemab概率差。病例分层bootstrap 1,000次，成功至少950次。

## 5. 支持域与稳定性

Accelerated Q0–Q7中估计产品倾向。0.10–0.90裁剪仅称support restriction，不称已平衡；overlap weighting每次bootstrap重拟倾向模型。HCP-only采用预设紧凑模型，EXP-only仅描述。

MLE门槛：设计矩阵满秩、条件数<30、每logit最小类别/有效设计列≥10、收敛码0、无极端系数或标准误。未达到门槛时降级为紧凑模型、偏倚缩减模型或描述，不输出常规Wald结论。

## 6. 冻结词典与裁定

v1.4消费2026-08-13完成的冻结人工复核包；这是一项版本升级后的实施输入，不伪装成原始预设。外层ZIP、内部manifest和9个正式文件逐项锁定大小及SHA-256。

冻结词典含358条数据库–PT–候选域决策：YES_PRIMARY 76、YES_SUPPLEMENTAL 38、NO 236、NO_DUPLICATE_SECONDARY 8。去除8条明确次级重复映射后形成350条唯一数据库–PT权威词典。全部条目完成MedDRA 29.0映射和双评者判定；一致率及可估计κ为1.00。

正式端点由冻结 `adjudicated_include` 与 `adjudicated_domain` 联接反应长表生成，不再由旧算法PT常量决定。宽泛症状复合定义为严格神经症状、严格癫痫/status或broad-symptom supportive component；不把infusion-or-broad component混入。

## 7. 癫痫/status次级分析

人工重复裁定保留索引报告 `228294044`，排除其重复报告 `230849873`。正式次级人群为1,569份唯一报告，严格癫痫/status事件56例（14/782对42/787）；原始57/1,570保留为duplicate sensitivity。

报告每组计数、Wilson 95% CI、双侧Fisher精确检验，以及适用时的Firth Logistic（lecanemab对donanemab，profile penalized-likelihood CI/P）。四时间设计和US/HCP/PER/EXP限制域均为报告结构敏感性，不作独立发现。status epilepticus共11例且存在完全分离，仅报告描述和product-only Firth；不增加时间或其他协变量。

## 8. 抗凝探索性分析

冻结裁定为明确主要暴露5例、临时主要暴露7例、排除2例。正式探索性定义只使用5例明确暴露；“明确+临时”12例仅为暴露分类敏感性。对照为无抗血小板、抗凝或溶栓共报告的1,459例。

结局包括监管严重性7代码、hard clinical outcome、住院、危及生命、死亡、H-involving报告模式及非ARIA额外出血/脑血管PT共报告。给出计数、Wilson CI和Fisher检验；可估计时仅拟合 `outcome ~ exposure + product` 的Firth模型。暴露组结局为0或全1时不估计效应。禁止分层效应模型、交互和确定性关联结论。

## 9. FDA时代与JADER

FDA 2025-08-28节点仅限lecanemab支持性描述：pre至2025Q2、2025Q3转折期、post为2025Q4–2026Q2。因稳定性不足，不发布多项调整模型，也不作政策效应、DID或ITS解释。

JADER报告四类比例及Wilson CI，并按报告情境描述；不做跨库合并、标准化或“外部验证”措辞。

## 10. 发布QA

必须同时通过：5个冻结快照哈希、人工ZIP外层/内部双哈希、9个内部文件哈希、冻结词典/抗凝/癫痫/签核计数、主要时间模型回归等价、bootstrap成功门槛、模型稳定性、图表完整性、活跃权威文件无未决人工状态、列级数据字典覆盖及最终manifest复算。任一硬门槛失败，发布状态为FAIL。
