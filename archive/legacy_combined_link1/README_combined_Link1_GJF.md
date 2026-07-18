# 6+24 combined Link1 Gaussian input files

每一个 GJF 文件均在同一文件中依次包含：

1. DFT geometry optimization + frequency analysis
2. TD-DFT ECD calculation
3. ORD calculation

三个模块通过两个 `--Link1--` 串联。

## 计算条件

### Opt/freq
`RB3LYP/6-31G(d,p) em=gd3bj scrf=(smd,solvent=acetonitrile)`

### ECD
`TD=(nstates=40) RB3LYP/6-311G(d,p) scrf=(smd,solvent=acetonitrile)`

### ORD
`polar=optrot cphf=rdfreq RB3LYP/aug-cc-pVDZ scrf=(smd,solvent=acetonitrile)`

ORD 波长：
365, 405, 436, 546, 579, 589, 633, 880 nm

## 注意事项

这是你要求的串联版本。若 opt/freq 失败，后续 ECD 和 ORD 将不会正常完成。
因此请在计算结束后逐个检查日志中的：
- `Optimization completed`
- `Normal termination of Gaussian`
- Gibbs free energy
- 虚频


该目录仅包含根据历史复用计划至少需要重新运行的 13 个任务。
