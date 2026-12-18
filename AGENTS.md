# AMPT 数据分析项目协作规则

本文件适用于 `/home/huinaibing/git_repo/amptDataAnalysis` 及其子目录。修改文件前先确认文件用途，并尽量保持改动范围最小。上级 `/home/huinaibing/AGENTS.md` 中的通用规则仍然适用。

## 项目结构

- 主函数和入口脚本放在 `script/`。
- 共享头文件放在 `include/`，输入清单脚本放在 `script/input/`，Condor worker 和提交模板放在 `script/condor/`。配置保存在 `config/`，本地输出保存在 `results/`。
- `include/analysisConfig.h` 负责配置读取和 PID/output metadata，`analysisUtils.h` 负责共享选择、中心度转换、GFW 填充和输入迭代，`corrConfigManager.h` 维护与 O2 GFW 对应的 region 和 correlation，`dataLoader.h`/`eventManager.h` 负责流式读取和按事件分组，`utils.h` 提供 FlowContainer 和 v2-pT-rho 填充工具。公共逻辑应留在这些头文件中，四个主入口只负责各自 workflow 的编排和输出。

## 与 O2 任务的对应关系与同步范围

- 只有用户明确要求同步时，才同步修改 AMPT 和 O2 代码。修改一方不自动修改另一方，也不要仅为保持接口一致而增加另一项目的改动。
- 以下对应关系描述已有实现；未要求同步时，允许两边保留各自的组件与输出结构，后处理以本次指定的输入接口为准。

`script/` 下的 ROOT 入口宏分别对应 O2 主函数：`pidFlowPtCorr.cxx` 的三个主要数据入口对应 `calculate_v2ptrho.cpp`、`calculate_c22deltapt.cpp`、`calculate_pidptcorrelations.cpp`，`flowGfwOmegaXi.cxx` 的 `processData` 对应 `calculate_flowGfwOmegaXi.cpp`。这些入口使用相同的分析量定义，并把结果写成 O2/AnalysisResults-compatible 的 ROOT 结构。pidFlowPtCorr 对应输出的顶层任务目录统一为 `pid-flow-pt-corr`；flowGfwOmegaXi 对应输出的顶层任务目录为 `flow-gfw-omega-xi`。在用户明确要求同步的范围内，核对子目录、FlowContainer 名、profile/histogram 名、轴含义和 bootstrap 组织方式，使同步后的共同输出可由同一个 downstream ROOT 后处理脚本按相同路径读取。

| AMPT 入口脚本和函数 | 对应的 O2 主函数 | 对应输出 |
| --- | --- | --- |
| `script/calculate_v2ptrho.cpp` / `calculate_v2ptrho(...)` | `processData(...)` | `pid-flow-pt-corr` 下的 `FlowContainerCharged`、`FlowContainerPi`、`FlowContainerKa`、`FlowContainerPr`、`meanptCentNbs`，以及 `hPt/hPhi/hEta/hCent` QA 图 |
| `script/calculate_c22deltapt.cpp` / `calculate_c22deltapt(...)` | `processDataC22DeltaPt(...)` | `pid-flow-pt-corr/hEventCount/processDataC22DeltaPt` 和 `pid-flow-pt-corr/c22DeltaPt` 下的 charged/PID profiles |
| `script/calculate_pidptcorrelations.cpp` / `calculate_pidptcorrelations(...)` | `processPidPtCorrelations(...)` | `pid-flow-pt-corr/FlowContainerPidPtCorr` 和 `pid-flow-pt-corr/hEventCount/processPidPtCorrelations` |
| `script/calculate_flowGfwOmegaXi.cpp` / `calculate_flowGfwOmegaXi(...)` | `processData(...)` | `flow-gfw-omega-xi` 下的 charged flow 基础图（`hPhi/hEta/hPt/hCent/hMult` 等）、`c22/c24/c32/c22Full` 及 charged dpt profiles、Xi/Omega/K0s/Lambda 的 dpt profiles 与不变质量谱 |

只有用户明确要求同步时，才核对并同步 AMPT 与 O2 的相关结果对象名、目录、profile 列表、轴顺序、中心度 bin 和 bootstrap 定义；否则只修改本次指定的项目。明确同步的同一物理量应优先沿用共同命名，后处理按实际对象结构读取，避免按输入文件名判断来源。

AMPT truth 数据没有 reconstructed `sel8`、detector PID、track-quality、NUA/NUE 和 CCDB 校正。AMPT 入口使用 PDG code 区分带电粒子/粒子种类，以单位粒子权重填充，并通过 impact parameter 转换中心度；`calculate_flowGfwOmegaXi.cpp` 额外用 PDG code 和不变质量窗口重建 K0s、Lambda、Xi、Omega。“两边结构相同”指 ROOT 输出接口和物理量定义相同，不表示 detector-level 选择步骤或 event-count 每个 cut bin 的实际含义完全相同。AMPT 当前只生成适用于 truth 输入的 charged、pion、kaon、proton 及重建 V0/级联粒子结果，不生成 detector PID 失败对应的 unidentified 结果；除 `calculate_v2ptrho.cpp` 的 truth-level track/event QA 外，也不生成依赖 detector、NUA/NUE、CCDB 等信息的 O2 QA/校正输出。

## 四个入口脚本

### `calculate_v2ptrho.cpp`

- 对应 `processData(...)`，用于生成 charged 和 pion/kaon/proton 的 flow、mean-pT、pT moments 以及 `v_2-[p_T]` 相关量。
- charged 输出对象名为 `FlowContainerCharged`，PID 输出为 `FlowContainerPi`、`FlowContainerKa`、`FlowContainerPr`。PID 的两个 eta orientation 仍分开填入同一个 profile，以保持 O2 `processData` 的 profile error bookkeeping。
- 同时在 `pid-flow-pt-corr/meanptCentNbs` 下保存 POI-ref、ref-ref、Pure 和 mean-pT 的 `TProfile3D`，用于 v2-pT-rho 后处理。
- QA 图 `hPt/hPhi/hEta/hCent` 与 O2 `processData` 同名，统一保存在 `pid-flow-pt-corr`。`hCent` 每个事件填一次；`hPt/hPhi/hEta` 只填充通过 charged-flow 选择的 tracks（带电 PDG、charged pT 范围和 flow eta 范围），使用单位权重；`hPhi` 填入 `[0, 2π)`，以匹配 O2 默认 phi 轴。
- 四个 QA 轴必须从 `v2_pt_rho_output.qa_axes` 读取，不得在入口脚本中写死 binning。`hCent` 使用 `qa_axes.centrality`，它与 FlowContainer 使用的 `v2_pt_rho_output.axes.centrality` 相互独立；两者可以默认取相同边界，但修改其中一个时不要隐式改变另一个。
- `nch_centrality.enabled=true` 时，`use_threshold_classes` 在拟合曲线与离散 Nch 阈值标定之间切换。当前 cfg 默认启用阈值模式：分析轴来自 `axes.nch_threshold_centrality`，`hCent` 独立使用 `qa_axes.nch_threshold_centrality`，默认均为 `0–5–10–20–…–100%`。关闭该开关恢复拟合曲线及原来的细分箱；不删除拟合系数或原来的轴。阈值模式在宽 bin 内累计各项 profile，保留各自权重，下游再算 `cov=a-b*c` 和 rho；上游不增加重复的组装图。模式、阈值和实际轴写入 `nchCentralityCalibration`，不同模式的结果不能混合合并。
- 默认输出文件为 `myAnalysisResultV2PtRho.root`。

### `calculate_c22deltapt.cpp`

- 对应 `processDataC22DeltaPt(...)`，输出与 O2 相同的 `c22DeltaPt` 目录和对象路径，也是 `c22deltapt` 四个 ROOT 后处理脚本的 AMPT 输入来源。
- charged 对象是 `c22dmeanptCharged` 和 `hMeanPtCharged`；每种 PID 粒子保存 `hMeanPt<Species>`、`c22dmeanpt<Species>RefRef`，并按模式保存 `c22dmeanpt<Species>POIRef` 或 `c22dmeanpt<Species>Pure`。
- `usePure=-1` 读取 `config/calculate_c22deltapt.json` 中的 `c22_delta_pt_output.use_pure`，`usePure=0` 使用 PID POI-ref，`usePure=1` 使用 PID POI-POI Pure。该模式必须与 O2 的 `cfgC22DeltaPtUsePure` 含义保持一致。
- 默认输出文件为 `myAnalysisResultC22DeltaPt_pt04.root`。

### `calculate_pidptcorrelations.cpp`

- 对应 `processPidPtCorrelations(...)`，输出 `FlowContainerPidPtCorr`。
- profile 名与 O2 保持一致：`meanPtPi/Ka/Pr`，同种粒子的 `ptProductPiPi/KaKa/PrPr` 及 pair sample mean-pT，以及不同粒子的 `ptProductPiKa/PiPr/KaPr` 和相应两类粒子的 pair sample mean-pT。
- 同种粒子 pair 显式排除 self-pair；不同粒子 pair 使用两类粒子权重乘积。AMPT 权重为 `1`，但公式和 FlowContainer 的 pair weight 语义与 O2 入口一致。
- 默认输出文件为 `myAnalysisResultPidPtCorrelations.root`。

### `calculate_flowGfwOmegaXi.cpp`

- 对应 `flowGfwOmegaXi.cxx` 的 `processData(...)`，输出目录为 `flow-gfw-omega-xi`。
- 主要物理输出与 O2 `processData` 同名同轴：charged 的 `hPhi/hPhicorr/hEta/hPt/hCent/hMult/hVtxZ/hEventCount` 等基础图、`c22/c24/c32/c22Full`，以及 charged 的 `c22dpt/c24dpt/c22Fulldpt`；V0/级联粒子的 `Xic22dpt/Xic24dpt/Xic22Fulldpt/Xic24_gapdpt/Xic32dpt`、`Omegac*`、`K0sc*`、`Lambdac*` dpt profiles，以及 `InvMassXi/InvMassOmega/InvMassK0s/InvMassLambda/InvMassALambda`（含 `_all` 的 THnSparseF）。
- 从 PDG code 重建短寿命粒子：K0s 用 π+π-，Lambda/antiLambda 用 pπ-/pbarπ+，Xi/antiXi 用 π-Λ/π+antiLambda，Omega/antiOmega 用 K-Λ/K+antiLambda，并用不变质量窗口、快度窗和竞争质量排除；charged reference/POI 只要求 pT、η 和带电 PDG，不做 track-quality 筛选。
- AMPT truth 无 detector、track-quality、NUA/NUE、CCDB、local-density 等输入，因此不输出 QA、NUA 校正、MC density/locden、Jackknife 或 run-by-run detector 图；`hVtxZ/hMultTPC/hNTracksPVvsCentrality/hmultFV0AvsmultFT0A/hInteractionRate` 仅建立与 O2 同名的结构，truth 中不填充或只做最小占位。
- 默认输出文件为 `myAnalysisResultFlowGfwOmegaXi.root`。

## 参数、配置和运行

- 四个函数的共同参数依次是 input-file JSON 路径、输出 ROOT 路径、每个 JSON entry 最多读取的文件数、最多读取的 JSON entry 数、分析配置 JSON 路径；两个数量参数为 `-1` 时表示全部处理。`calculate_c22deltapt(...)` 在分析配置路径之前额外有一个 `usePure` 参数，`calculate_flowGfwOmegaXi(...)` 与 pidFlowPtCorr 三个入口的参数顺序一致。
- `config/cent_cfg_ampt.json` 列出 AMPT 输入路径前缀和文件数量；每个分析入口默认读取自己的 `config/<入口函数名>.json`（例如 `config/calculate_v2ptrho.json`），独立管理 flow eta subevent、独立的 mean-pT eta 范围、各粒子 pT 范围、impact-parameter 中心度转换、随机种子、Pure/POI-ref 模式以及对应入口的输出轴。修改某个任务的配置不会影响其他任务；`run_parallel.sh` 和 `submit_condor.sh` 默认按任务名选择配置，仍可显式指定自定义分析 JSON。
- `v2_pt_rho_output`、`c22_delta_pt_output` 和 `pid_pt_correlations_output` 分别控制三个 pidFlowPtCorr 对应入口的边界策略和输出 axes。其中 `v2_pt_rho_output.axes` 控制 FlowContainer/profile 的分析轴，`v2_pt_rho_output.qa_axes.{centrality,pt,phi,eta}` 单独控制 `hCent/hPt/hPhi/hEta` QA 轴；新增或修改 v2-pT-rho QA 图时必须沿用它，并继续使用现有 uniform/variable `AxisConfig` 格式。`calculate_flowGfwOmegaXi.cpp` 的输出轴按 O2 `flowGfwOmegaXi` 默认值硬编码（charged pT 38 bins、V0/级联 pT 14 bins、中心度 10 bins、mass bins 等），以保持与 O2 输出结构完全一致；只有用户明确要求同步时，才随 O2 默认 binning 的修改同步该脚本。修改本项目 binning 时，核对实际所用 downstream 脚本的兼容性。
- 本分支将所需 O2Physics 类保存在 `external/o2physics/`。入口宏应从 `script/` 目录在普通 ROOT 6（支持 C++17）环境中直接运行，不要编译，也不要同时加载 O2Physics 中的同名类。
- Condor 提交参数放在 `config/condor/submit_<任务名>_ampt.conf` 和 `submit_<任务名>_hydro.conf`，用 `submit_condor.sh <配置路径>` 显式选择；`submit_ampt.conf` 和 `submit_hydro.conf` 保留为 v2-pT-rho 的简写配置，不提供默认 `submit.conf`。配置沿用 Bash 变量格式，使用脚本提供的 `REPO_DIR` 和 `SCRIPT_DIR` 定位文件。修改提交参数时编辑配置文件。

```bash
cd /home/huinaibing/git_repo/amptDataAnalysis/script
root -l -b -q 'calculate_v2ptrho.cpp("../config/cent_cfg_ampt.json", "/tmp/v2ptrho.root", 1, 1, "../config/calculate_v2ptrho.json")'
root -l -b -q 'calculate_c22deltapt.cpp("../config/cent_cfg_ampt.json", "/tmp/c22.root", 1, 1, -1, "../config/calculate_c22deltapt.json")'
root -l -b -q 'calculate_pidptcorrelations.cpp("../config/cent_cfg_ampt.json", "/tmp/pidpt.root", 1, 1, "../config/calculate_pidptcorrelations.json")'
root -l -b -q 'calculate_flowGfwOmegaXi.cpp("../config/cent_cfg_ampt.json", "/tmp/flowGfwOmegaXi.root", 1, 1, "../config/calculate_flowGfwOmegaXi.json")'
```

Codex 运行这些命令时，在同一 shell 中加载普通 ROOT 环境，无需 `alienv`。例如本机可使用：

```bash
source /home/huinaibing/root/root/bin/thisroot.sh
cd /home/huinaibing/git_repo/amptDataAnalysis/script
root -l -b -q macro.cpp
```

不要编译 ROOT 代码；优先直接运行 ROOT 宏、脚本或命令，只有用户明确要求时才编译。

## 新增脚本的要点

在 `script/` 下新增独立 ROOT 入口时，按以下方式写，尽量复用现有公共逻辑：

- 主函数放 `script/*.cpp`，入口宏由普通 ROOT 直接运行，不要编译；运行环境与上面一致。GFW 和 FlowContainer 使用仓库内 `external/o2physics/GFWRoot.h` 和 `FlowContainerRoot.h`，并行合并使用 `script/merge_results.cpp`，以加载类并注册 FlowContainer 的合并方法。
- 事件和粒子读取使用 `analysisUtils.h` 的 `forEachConfiguredEvent(...)` 遍历 `Event`，再遍历 `event.particles` 里的 `Track`；粒子量用 `GetPt()/GetEta()/GetPhi()` 和 `pdgPid` 获取，不要直接访问 ROOT branch。
- 粒子种类用 `isChargedPdg`、`findSpecies`、`ptRangeForPdg` 和 `SpeciesDefinition` 判断；中心度用 `centralityFromImpactParameter(event.imp, config)`，不要写死转换公式。
- 公共逻辑留在 `include/` 下的 `analysisConfig.h`、`analysisUtils.h`、`utils.h` 等头文件中，`script/` 入口只负责本 workflow 的编排和输出。
- 新增选择 cut 和输出轴时，在对应的独立 `config/<入口函数名>.json` 下加一个 `xxx_output` 段（包含 `selection` 和 `axes`），沿用现有 uniform/variable `AxisConfig` 格式；同时在 `analysisConfig.h` 中增加对应 struct、默认值和 `readXxxOutputConfig(...)`，并在 `loadAnalysisConfig` 中按该段是否存在进行解析，入口调用时传入必须存在的输出段名。脚本用 `makeAxisEdges` 取轴，不要在脚本里写死 binning。
- 函数参数沿用统一顺序：`inputConfigFile, outputFile, maxFilesPerConfig, maxConfigs, analysisConfigFile`；两个数量参数为 `-1` 表示全部处理。确有额外模式参数时再参照 `calculate_c22deltapt` 插入。
- 输出写入独立 `TDirectory`。如果下游还要做归一化或组装（例如 `1/N_ev d²N/dp_T dη`），上游只输出原始计数，不在这里组装；事件计数用 `hEventCount` 或 `hCent`，需要分中心度画图时输出 pT-centrality 的 `TH2D` 或 pT-η-centrality 的 `TH3D`，让下游自行切中心度 bin。
- 完成后至少用 `maxFilesPerConfig=1, maxConfigs=1` 在普通 ROOT 环境中跑一次，确认配置解析、事件/粒子读取和输出对象路径正确。

## 通用要求

- 修改前阅读相关代码和配置，遵循项目已有的风格和运行方式。
- 不要覆盖、删除或回退与当前任务无关的用户改动。
- 完成修改后进行与改动风险匹配的检查；如果无法运行某项检查，明确说明原因。
