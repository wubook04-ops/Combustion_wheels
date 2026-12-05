# Mechanism：CHEMKIN 机理分析流程

本目录用于处理 CHEMKIN 机理、NASA-7 热力学数据和速率文件，并开展 DRG、Louvain 社区、关键物种、状态模型及机理简化分析。当前各模块仍在开发中，以下内容按源码实际接口整理；涉及数值单位和物理解释的结果应结合原始文件核验。

## 1. 总体流程

```text
CHEMKIN 机理 + NASA-7 热力学 + 净速率 CSV
                    │
                    ▼
chemkin_mechanism.py / mechanism_workflow.py
解析元素、物种和反应；计算物种热力学量及反应热力学/速率量
                    │
                    ▼
drg_analysis.py
选定时间点，按反应速率和净计量数计算非对称 DRG 权重矩阵
                    │
                    ▼
community_reaction_network.py
将 DRG 权重矩阵转换为图，运行 Louvain，写出 partition CSV
                    │
          ┌─────────┴─────────┐
          ▼                   ▼
betweenness_centrality.py   community_structure_analysis.py
关键物种筛选                 社区成员/关键物种结构与时间状态签名
          │                   │
          ▼                   ▼
reduce_mechanism.py         markov_state_model_analyzer.py
尝试生成简化机理             状态转移、特征值与弛豫时间分析
```

这是代码的预期分析链，并不意味着所有步骤已端到端自动接通：Markov 状态索引仍由调用者提供；简化机理没有接入自动主流程；速率列的编号语义和单位需要核对；压力依赖反应的完整速率计算尚未实现。

## 2. 文件职责

| 文件 | 职责 |
|---|---|
| `chemkin_mechanism.py` | 元素、物种、反应数据结构；CHEMKIN/NASA-7 解析；物种和反应热力学/速率计算 |
| `read_file_extend.py` | 读取 CSV/XLSX；多文件时按列横向拼接 |
| `mechanism_workflow.py` | 预处理物种与反应、读取净速率列、保存 CSV，并返回物种字典和反应列表 |
| `drg_analysis.py` | 在指定时间点计算非对称 DRG 权重矩阵 |
| `community_reaction_network.py` | 构造图、运行 Louvain、按时间写出社区分区文件 |
| `betweenness_centrality.py` | 构建物种—反应二部图、计算物种投影图介数、筛选关键物种 |
| `community_structure_analysis.py` | 读取分区、映射物种、汇总关键物种社区结构、形成状态签名 |
| `markov_state_model_analyzer.py` | 根据状态序列计算转移矩阵、特征值和弛豫时间 |
| `reduce_mechanism.py` | 根据关键物种筛选反应，尝试写出新的简化机理文件 |

## 3. 数据结构

### 3.1 物种记录

`ChemkinStandardizer.species` 是以物种名为键的字典：

```python
species = {
    "H2": {
        "name": "H2",
        "elements": {"H": 2},
        "a_L": [...],       # NASA-7 低温系数
        "a_H": [...],       # NASA-7 高温系数
        "T_l": 200.0,
        "T_m": 1000.0,
        "T_h": 3500.0,
        "T": 1200.0,
        "H": ...,           # J/mol
        "S": ...,           # J/(mol·K)
        "Cp": ...,          # J/(mol·K)
    },
}
```

NASA-7 物性计算器 `Species` 会按 `T_l/T_m/T_h` 选择系数并计算 `H/S/Cp`；预处理后数值写回物种记录。

### 3.2 反应记录

`ChemkinStandardizer.reactions` 是反应记录组成的**列表**。每条记录包含反应编号、反应式、方向、净计量数、速率模型、Arrhenius 参数及辅助行数据。速率序列结构为：

```python
reaction["rate_net"] = [
    {
        "time_s": [...],
        "values": [...],
        "unit": "mol/cm3/s",
    },
]
```

列表中的每项是一条时间序列记录。注意：Excel 表头若是反应净速率（例如 `Net_rxn_rate_..._GasRxn#1_...`），可映射到反应记录；若是物种净生成率（例如 `Net rate of production for species n#12`），则应映射到物种记录，不能与反应进度速率混用。

## 4. 预处理与热力学/动力学

`MechanismWorkflow.main()` 当前按以下顺序工作：

1. `ChemkinStandardizer.load_mechanism()` 读取机理；`load_therm()` 读取 NASA-7 数据。
2. `MechanismPreprocessing.main()` 计算物种 `H/S/Cp`，并计算反应 `ΔH/ΔS/Kp/Kc/kf/kr`。
3. `ReadFileExtend` 读取速率 CSV；`MechanismPostprocessing.load_net_rate_series()` 将识别到的 Net 时间序列写进反应记录。
4. `Process.save_csv()` 保存 `species.csv` 和 `reactions.csv`。
5. 返回 `(species, reactions)`，其中 `species` 是字典，`reactions` 是列表。

当前 `MechanismWorkflow.main()` 内温度和压力固定为 1200 K、101325 Pa，不是由调用者传入；压力写进 evaluation 元数据，但当前反应速率计算没有完整使用实际压力进行 fall-off 修正。

NASA-7 输出采用 SI 热力学单位：`H` 为 J/mol，`S/Cp` 为 J/(mol·K)。CHEMKIN 默认活化能通常是 cal/mol；`cal_k_f()` 按默认值乘 4.184 转成 J/mol。`A` 单位依赖速率级数和浓度单位；当前单位换算使用简化的级数估算，对显式反应级数、同名物种净抵消、第三体和 fall-off/LOW 不能保证适用。机理中的 `UNITS` 声明尚未完整解析。

## 5. Net 速率文件的读取约定

`ReadFileExtend.load_and_process_file()` 返回成功/失败布尔值，实际 DataFrame 位于 `reader.data`。多个 CSV 文件会按列横向拼接，可能产生重复列名；不同行数还会产生缺失值。

`MechanismPostprocessing.load_net_rate_series()` 当前处理流程：

1. 输入可以是单个 DataFrame，或工作表名到 DataFrame 的字典；工作表字典模式选择名称含 `soln_no`、但不含 `rop_for_soln_no` 的工作表。
2. 查找 `Time_(sec)` 列；当前只在 `self.time_values` 尚未设置时读取时间轴，因此多表时间轴不同的情况没有正确分别保存。
3. 选择标题中含 `Net` 的列，用正则 `n#(\d+)` 提取编号，减 1 后作为反应列表索引。
4. 将时间和速率值作为 `{time_s, values, unit}` 记录追加到 `reaction["rate_net"]`；当前单位字符串固定为 `mol/cm3/s`，并不根据列标题自动推导。

本目录示例 CSV 的 Net 标题为 `Net_rxn_rate_..._GasRxn#1_(mole/cm3-sec)`。当前 `n#(\d+)` 正则会匹配 `GasRxn#1` 末尾的 `n#1`，再按反应 ID 处理。若输入表头为 `...species n#12...`，数字语义是物种编号，当前 loader 仍会错误地按反应编号写入。运行前必须核对实际列名与编号含义。

多文件横向合并若有同名 Net 列，`df[col]` 可能返回多列 DataFrame，而不是一列 Series；当前 loader 对此没有完整处理。当前流程也没有读取 Forward/Reverse 速率列或补齐实际逆速率。

## 6. DRG 与社区划分

### DRG

`DRG.compute_asymmetric_edge_weights()` 在每条反应的 `rate_net` 中取第一条序列，以目标时间查找速率，再乘以反应的 `net_stoic` 得到各物种的有符号通量贡献。分子为 X、Y 共同参与反应中 X 的绝对通量之和；分母为 X、Y 各自总绝对通量之和减去共同反应中 X 的绝对通量，最后计算非对称权重。

当前时间使用精确的 `list.index()` 查找，目标浮点时间必须恰好存在于 `time_s`。若反应有多条速率序列，目前固定取第一条。

### Louvain 社区

`CommunityReactionNetwork` 将矩阵非零项写入 `networkx.Graph()` 无向图，再调用 `community.best_partition()`。输入 DRG 矩阵是非对称的；无向图中同一对节点的两个方向会对应同一条边，后写入的权重会覆盖先写入值，当前没有显式做求和、平均或最大值对称化。

分区 CSV 格式为 `Node,Community`；Node 是物种字典迭代顺序对应的 0-based 索引。Louvain 社区编号仅在单个时间点内部有效，不可默认跨时间同编号代表同一社区。时间窗口通过绝对误差小于 `1e-12` 匹配起止时间；若未匹配到时间点，当前入口尚未对索引缺失做充分防护。

## 7. 关键物种、社区结构和 Markov

### 介数与关键物种

`SpeciesReactionGraph` 将物种与反应构成二部图，投影到物种图后计算介数中心性，筛选达到阈值的关键物种。`judge_species()` 把结果写入 `self.key_species`；返回筛选列表的是 `SpeciesReactionGraph.main()`。

当前反应式处理只尝试移除 `(+M)` 或独立 `M`，且通过拆分/修改列表重建反应标签，复杂反应式可能处理不正确。二部图边基于 `net_stoic` 中的非零物种建立，不一定能代表原始反应式中所有参与物种。

### 社区结构

`AnalysisCommunityNetwork` 从 partition CSV 的 Node ID 按物种字典插入顺序映射回名称；对每个时间点按关键物种的所属社区分组，再生成社区—物种 CSV。`group_timepoints_by_hub_structure()` 构造 `签名 -> 时间索引列表`，签名只保留 hub 的分组模式并排序，丢弃原 Community 数字标签。

### Markov 状态模型

`MarkovStateModelAnalyzer` 将状态签名映射到全局状态编号，生成轨迹状态矩阵，再计算多个 lag 的转移计数/概率矩阵、特征值和弛豫时间。多 lag 上限为 `min(时间点数 - 1, 20)`；弛豫时间用首两个时间点间隔乘 lag，要求时间点等间隔。不同 lag 中相同排名的特征值不保证对应同一物理模态，曲线仅适合探索性观察。

**接口尚未自动接通**：社区结构分析返回 `签名 -> 时间索引列表` 字典；Markov 分析器预期的是状态字典组成的列表。Markov 的 `Main.main()` 会调用社区分析，但没有把该次生成的状态索引传入分析器，而是使用构造参数中的外部 `state_indices`。目前示例使用手工给定状态数据。

## 8. 机理简化

`MechanismReducer.generate_reduced_mechanism()` 的意图是写出新的 `reduction_mech.dat`，不是原地修改源文件。但 `SpeciesReactionGraph.reduce_mech()` 尚未接入介数分析主流程。

当前 reducer 的筛选判断存在逻辑缺陷：遍历 `net_stoic` 时布尔标志被反复覆盖，最终可能只由最后一个物种决定是否保留反应，而非验证全部指定物种条件；输出目录、遗漏反应区 `END` 等也需核验。因此生成文件不能未经检查就当作有效简化机理使用。

## 9. 运行与验证建议

运行入口使用相对路径，需从包含 `DataFile/` 的工作目录启动，并确认机理、热力学和速率 CSV 文件存在。速率 CSV 多文件合并、Net 列映射和时间轴建议先用小样本单独核对。

建议按此顺序验证：

1. 核对 `species`、`reactions` 的数量和名称/编号映射。
2. 抽查 NASA-7 两段系数长度、温度界限，以及某物种 `H/S/Cp`。
3. 确认速率列是反应 Net rate 还是物种 Net production rate，核对列编号、单位和时间轴。
4. 手动抽查一个时间点、一个反应的净计量数、通量、DRG 分子/分母和权重。
5. 核对 partition 中 Node 与物种字典顺序、Louvain 社区规模。
6. 确认传给 Markov 的 `state_indices` 与同一次运行生成的社区状态和时间索引一致。
7. 检查简化机理的物种列表、反应筛选及各区块 `END`。
