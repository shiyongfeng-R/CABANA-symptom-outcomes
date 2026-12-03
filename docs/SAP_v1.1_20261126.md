# CABANA：症状变化在客观心律之外的增量预后价值
## 统计分析计划草案 v1.0（2026-11-26 萨摩亚当地日期）
本方案形成于已进行探索性可行性检查之后；不得声称为试验原预设分析或结果揭盲前注册。后续锁定分析计划、完整记录所有偏离；独立外部验证才可作为真正的验证性评估。不提交未核实的数据、模型或结论。

### 1. 研究目标和估计目标
主要问题：在治疗后约12个月仍生存且可随访、具有症状测量及同期客观心律记录的CABANA患者中，在临床危险因素和记录心律基础上，是否加入患者报告症状变化能够改善后续全因死亡或非计划心血管住院的预后判断？
主要关联估计量：症状频率评分改善每5分的调整后风险比及95%CI；若违反PH，报告预先规定的时间变化效应及2年绝对风险差，不强行解释单一恒定HR。
主要预测评价：加入症状变化的嵌套模型与未加入的模型在同一人群、2年风险窗口的内部验证后Brier评分差；辅以时间依赖AUC、C-index、校准和95%CI。关联和预测作为两个不同目标；不推断症状改善的因果效应，不把随机分组等同于治疗后表型随机化。

### 2. 设计与入组
已获批CABANA二次分析，原随机试验2204例。固定landmark为随机化后第395天，目标访问日365天，允许第335–395天12个月访视；所有预测变量记录不晚于landmark。纳入有基线评分、有效窗口内随访评分、同期可判读ECG及landmark后可观察随访、landmark时仍生存者。排除基线前或landmark后记录被错误纳入、无法确定心律及缺少终点可观察期者。主要分析不排除landmark前曾住院的生存者，记录其既往住院并作为敏感性/调整变量；另限制前期无事件者。报告完整纳排流程及有无合格记录患者的基线差异；不得把未经监测者归为无房颤。全组及性别分层皆保留原随机分组信息，交叉治疗不改变原分组。

### 3. 暴露及客观节律
MAFSI频率10项，每项0–4，总分0–40，delta=基线−12月，正值为改善。基线ARH ARHSYM01–10，随访assessfu AFSYM01–10；原始数据1–5需通过CRF、格式及项目语义逐项确认后减1，不凭名称匹配。主要分析连续变量、每5分；基线分数纳入模型。四表型作为描述性/次要分析（改善≥2分与未改善，结合窦律/房性心律失常），该阈值由原CABANA频率1.6分研究参照取整，非普遍获验证个体阈值；基线<2者存在地板效应，四组展示限定基线>=2，主要连续模型不排除。严重度、CCS-SAF变化及12月绝对评分（调整基线）作为敏感性；不以最优截点或P值确定阈值。
ECG定义：第335–395天，距12月症状访视不超过30天，选最近一次可判读ECG（所有记录在landmark前）。窦律代码1；AF/AFL/AT代码2/3/5；其他/起搏心律单独描述，主分析排除，冲突同距记录无法判定则排除。仅称“同期记录心律”，不是连续AF负荷、无复发或成功消融。敏感性缩窄至±14天及仅AF/窦律。brreport为规则选取的事件记录，STCABOX不能单独证明完整监测；如经独立数据字典与原试验协议复现监测分母和检测窗口，可另做有监测证据的复发分析，否则明确不可行，不用缺失记录推断无复发。

### 4. 终点与随访
主终点：第395天之后首次全因死亡或非计划心血管住院；住院HSPTYPE=2，HSPREAS=1，按HSPADMDT起始日，死亡DTHDT。核对裁定、重复住院合并规则、日期、撤回/失访及末次可靠随访日；事件延长观察期仅在确认其合法且可靠捕获时适用。起算day395，不允许暴露判定与终点窗口重叠。主预测窗口2年，行政治理截尾；主关联利用全部合法后续随访。次要终点：全因死亡、非计划CV住院、原试验主要复合终点（死亡、致残卒中、严重出血、心脏骤停）；住院单项用死亡作为竞争事件，原因特异Cox/累积发生率，Fine–Gray作为补充。单项事件少仅描述，不承诺有功效。

### 5. 建模及内部验证
三嵌套模型用相同分析样本及相同预测时点：
M0 临床：年龄、性别、原随机分组、基线MAFSI频率、AF类型、心衰、既往卒中/TIA、糖尿病、高血压、预置临床风险信息（若既往CAD/肾功能、landmark前住院可靠且自由度预算允许，按临床优先顺序纳入扩展模型）；字段须由CRF确认；不得按关联P筛选。
M1=M0+同期记录心律；M2=M1+连续MAFSI变化。性别既往探索PH偏离，主分析可采用性别分层Cox，所有嵌套模型同样分层；预测需使用对应性别基线风险。连续暴露主线性；预先有足够自由度时3结点限制性立方样条作为敏感性。检查PH（Schoenfeld残差），如MAFSI违反PH，采用时间交互（预定log时间或分段0–1年、>1年）并报告时变HR和2年绝对风险；不进行事后寻找最优分割。
既往探索约786例/165个事件，正式样本待复核，不做固定10 EPV即充分的保证；按候选参数自由度、事件率、预期解释度和收缩目标核查样本支持。事件不足时缩减扩展模块、使用临床预定简约模型/岭收缩，不做高维或机器学习。使用bootstrap至少500次，重新执行完整建模及预处理，估计乐观校正、校准截距/斜率（2年风险）、时间依赖AUC、Brier和ΔBrier/ΔC-index及抽样CI；不随机拆分偏小样本。临床净获益仅探索，预先说明可行动风险阈值，若无合理阈值不报告DCA。模型比较的似然比检验为获益证据之一，不用P值替代增量性能。不套用未证实临床用途。

### 6. 缺失与敏感性
报告条目缺失、访视缺失、ECG缺失、后续观察缺失。主分析实际有同期可判读心律者，目标总体明确为该队列；不能凭模型补造ECG心律。基线协变量/量表在合适的MAR假设和足够观测下多重插补（如20个插补，加入结局/累积风险信息，保证嵌套比较在同一插补样本，预测验证中插补在重抽样内依计划完成），完整病例对照。测量可得性选择偏倚用基线/landmark前可见协变量建选择倾向或逆概率权重探索，检查极端权重、重叠、稳定性，不能消除未观测混杂。标注选择与未测AF负荷局限。敏感性包括较窄时间窗口、单纯AF vs SR、仅前期事件自由者、不同症状量表、纳入前期住院、对截尾假设/缺失模式的敏感性。交互按治疗组仅探索，非主要；不宣称治疗因果异质性。预先定义方向，双侧95%CI，主分析一个主要对比，次要及交互解释探索并透明报告。

### 7. 外部验证
如取得独立有合法授权的JLU2队列，冻结评分定义、预测系数、landmark、结局及2年预测窗后，先无更新评估区分度及校准，再按需重新校准；与CABANA不同人群、监测方式和治疗背景明确列示，不将不兼容量表硬映射。萨摩亚项目仅作为独立实施可行性，不能以少量病例证明预后效应，不自动合并数据。

### 8. 数据治理、报告及交付
研究授权由PI核实，CABANA原始个体数据不外传云端/AI工具；仅在获批本地机构环境运行代码，输出合规汇总，不记录个体数据到日志。保留版本、输入校验、数据字典、统计代码和决策记录；锁定方案后再进行正式计算。按STROBE及TRIPOD+AI报告预测研究的完整度；探索性结果与外部评价明确区别。
参考：
- Mark et al. JAMA 2019, doi:10.1001/jama.2019.0692.
- Bunch et al. Circ Arrhythm Electrophysiol 2024, doi:10.1161/CIRCEP.123.012697.
- Farwati et al. Circ Arrhythm Electrophysiol 2021, doi:10.1161/CIRCEP.121.009938.
- TRIPOD+AI, BMJ 2024, doi:10.1136/bmj-2023-078378.

## Version 1.1 amendment, before further model validation
The original publication's baseline and 12-month MAFSI counts/rounded means were reconstructed exactly using ≥5 observed frequency items, scaling the mean of valid item scores (0–4) by 10. Complete-item scoring yields lower counts. Since the publication does not document the precise threshold, retain complete-item scoring as primary and use ≥5-item prorating as a separately labeled sensitivity analysis. Do not choose by significance. Report both counts and means against the publication. The released DEATH and STATUS tables identify the same 122 deaths, compared with 125 published; prior independent release reconstruction gives 186 versus 190 primary events and HR 0.86 rounded in both. Preserve the release data and disclose discrepancies. No artificial event additions. Use a fixed 730-day risk horizon and report optimism-corrected internal metrics; no external validation claims.
