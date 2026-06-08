# orca_g16_bridge — ORCA SCF + Gaussian 16 几何优化桥接程序

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**让 Gaussian 16 驱动几何优化，但每一步的 SCF 能量与梯度由 ORCA 计算。**

- Gaussian 的几何优化器更稳健（信赖域算法、冗余内坐标）
- ORCA 的 SCF 计算更快（尤其是 DFT 泛函）

---

**作者:** 陈建棋  
**单位:** 暨南大学化学与材料学院 
**研究方向:** 过渡金属均相催化

---

## 环境要求

| 组件 | 版本 |
|------|------|
| Gaussian | 16 |
| ORCA | 5.0+ (已在 6.1.1 测试) |
| Python | 3.7+ |

## 快速开始

### 1. 编写 Gaussian 输入文件

```gjf
%nprocshared=8
%mem=16GB
%chk=molecule.chk
#P B3LYP/Def2SVP Opt External="/path/to/orca_g16_bridge/orca_scf.py"

Water molecule - ORCA SCF + Gaussian Optimizer

0 1
O      0.000000    0.000000    0.117349
H      0.000000    0.756950   -0.469396
H      0.000000   -0.756950   -0.469396
```

关键点：
- Route 行中写 `B3LYP/Def2SVP`，程序自动映射为 ORCA 的 `b3lyp/def2-svp`
- `Opt` 让 Gaussian 做几何优化
- `External="/path/to/orca_scf.py"` 指定外部计算程序
- `%nprocshared` 和 `%mem` 会**自动检测**并传递给 ORCA
- **注意：Gaussian 中写 `Def2SVP`（无连字符），程序自动转为 ORCA 的 `def2-svp`**

### 2. 运行

```bash
g16 molecule.gjf
```

## 工作原理

```
┌──────────────────────────────────────────────┐
│              Gaussian 16                      │
│  ┌────────────────────────────────────────┐  │
│  │  Geometry Optimizer (Opt)              │  │
│  │  - Check convergence                   │  │
│  │  - Generate new geometry               │  │
│  │  - Trust-radius / redundant internals  │  │
│  └──────────┬─────────────────────────────┘  │
│             │ geometry (comm file)            │
│             ▼                                 │
│  ┌────────────────────────────────────────┐  │
│  │  orca_scf.py (External Interface)      │  │
│  │  - Parse Gaussian input                │  │
│  │  - Generate ORCA input                 │  │
│  │  - Run ORCA in scratch directory       │  │
│  │  - Parse ORCA output                   │  │
│  │  - Return Energy + Gradient            │  │
│  └──────────┬─────────────────────────────┘  │
│             │ Energy, Gradient                 │
│             ▼                                 │
│  ┌────────────────────────────────────────┐  │
│  │  Optimizer uses results for next step  │  │
│  └────────────────────────────────────────┘  │
└──────────────────────────────────────────────┘
                      │
                      ▼
             ┌─────────────────┐
             │     ORCA         │
             │  SCF + Gradient  │
             │  (Fast DFT)      │
             └─────────────────┘
```
> 说明：Gaussian 的几何优化器每步调用 orca_scf.py，后者在独立 scratch 目录中运行 ORCA 计算能量和梯度，结果返回给 Gaussian 用于判断收敛和生成下一步几何结构。

所有 ORCA 的缓存文件（`.gbw`、`.densities` 等）都在**独立的 scratch 目录**（默认 `/run/media/SCR/Temp/`）中运行，计算完成后**自动删除**，保持工作目录干净。

## 命令行选项

| 选项 | 默认值 | 说明 |
|------|--------|------|
| `--method, -m` | 自动检测 / `b3lyp` | DFT 泛函 |
| `--basis, -b` | 自动检测 / `def2-svp` | 基组 (ORCA 命名) |
| `--charge, -c` | 自动检测 | 分子电荷 |
| `--mult` | 自动检测 | 自旋多重度 |
| `--nprocs, -n` | 自动检测 → `4` | ORCA 并行核数 |
| `--memory` | 自动检测 → `4000` | ORCA 每核内存 (MB) |
| `--maxiter` | `150` | SCF 最大迭代次数 |
| `--force, -f` | 关闭 | 输出力 (-∇E) 而非梯度 |
| `--keep, -k` | 关闭 | 保留 ORCA 输出文件用于调试 |
| `--scratch` | `/run/media/SCR/Temp` | ORCA 缓存根目录 |
| `--orca-cmd` | `/home/.../orca` | ORCA 可执行文件路径 |
| `--extra` | `""` | 额外 ORCA 关键词 |

### `--nprocs` 和 `--memory` 的优先级

1. **命令行参数**（`--nprocs 8 --memory 6000`）
2. **环境变量**（`ORCA_NPROCS`、`ORCA_MEMORY`）
3. **Gaussian Link0 指令**（`%nprocshared=8`、`%mem=16GB`）— 自动检测
4. **代码内默认值**（`nprocs=4, memory=4000`）

通过 Gaussian route 行传递选项的示例：

```gjf
#P Opt External="/path/to/orca_scf.py --nprocs 16 --memory 8000 --method wb97x-d3 --basis def2-tzvp"
```

## 基组名映射 (Gaussian → ORCA)

Gaussian 写 `Def2SVP`（无连字符），ORCA 用 `def2-svp`（有连字符）。程序自动处理此转换。

| Gaussian 写法 | ORCA 写法 |
|---------------|-----------|
| `Def2SVP` | `def2-svp` |
| `Def2SVPP` | `def2-svpp` |
| `Def2TZVP` | `def2-tzvp` |
| `Def2TZVPP` | `def2-tzvpp` |
| `Def2QZVP` | `def2-qzvp` |
| `6-31G*` | `6-31G*` |
| `6-311+G**` | `6-311+G**` |
| `cc-pVDZ` | `cc-pVDZ` |

完整映射表见 `orca_scf.py` 中的 `BASIS_MAP` 字典。

## 环境变量

| 变量 | 说明 | 默认值 |
|------|------|--------|
| `ORCA_CMD` | ORCA 可执行文件路径 | `/home/.../orca` |
| `ORCA_NPROCS` | 默认并行核数 | `4` |
| `ORCA_MEMORY` | 默认每核内存 (MB) | `4000` |
| `ORCA_SCRATCH` | 缓存目录根路径 | `/run/media/SCR/Temp` |

## 输出文件

- `<stem>.EOut` — Gaussian 外部接口格式的能量+梯度（Gaussian 需要的唯一文件）
- `<stem>_orca.engrad` — ORCA 能量+梯度（仅 `--keep` 时保留）
- `<stem>_orca.property.txt` — ORCA 详细输出（仅 `--keep` 时保留）

## 常见问题

| 问题 | 解决方法 |
|------|----------|
| SCF 不收敛 | Gaussian route 加 `SCF=NoVarAcc`，或尝试 `--extra "%scf SlowConv end"` |
| 优化方向异常 | 尝试 `--force` 翻转梯度符号 |
| 找不到 ORCA | 设置 `--orca-cmd /path/to/orca` 或环境变量 `ORCA_CMD` |
| 磁盘空间不足 | 检查 `/run/media/SCR/Temp/`；成功后 scratch 目录会自动清理 |
| 需要调试 | 加 `--keep` 保留 ORCA 输出文件 |

## 文件说明

```
orca_g16_bridge/
├── orca_scf.py                     # Main bridge script
├── README.md                       # English documentation
├── README_zh.md                    # Chinese documentation (this file)
├── LICENSE                         # MIT License
├── HOW_TO_UPLOAD_TO_GITHUB.md      # GitHub upload guide
├── .gitignore                      # Git ignore rules
└── example/
    └── test_water.gjf              # Example Gaussian input
```

## 许可证

MIT License — 详见 [LICENSE](LICENSE) 文件。

## 引用

如果您在研究中使用了本工具，请引用 GitHub 仓库地址：

```bibtex
@misc{orca_g16_bridge,
  author       = {Chen Jianqi},
  title        = {orca\_g16\_bridge: ORCA SCF + Gaussian 16 Geometry Optimizer Bridge},
  year         = {2026},
  publisher    = {GitHub},
  howpublished = {\url{https://github.com/jqChen1566/orca_g16_bridge}},
  note         = {College of Chemistry and Materials Science,
                  Jinan University}
}
```

同时请分别引用 Gaussian 和 ORCA。
