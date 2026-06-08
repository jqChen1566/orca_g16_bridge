# orca_g16_bridge — ORCA SCF + Gaussian 16 Geometry Optimizer

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**Let Gaussian 16 drive the geometry optimization, but let ORCA compute the SCF energy and gradient at each step.**

- Gaussian's geometry optimizer is more robust (trust-radius, redundant internal coordinates)
- ORCA's SCF is faster (especially for DFT)

---

**Author:** Jianqi Chen  
**Affiliation:** College of Chemistry and Materials Science, Jinan University, China.  
**Research Interests:** Transition Metal Homogeneous Catalysis 

---

## Requirements

| Component | Version |
|-----------|---------|
| Gaussian | 16 |
| ORCA | 5.0+ (tested with 6.1.1) |
| Python | 3.7+ |

## Quick Start

### 1. Write a Gaussian input file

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

Key points:
- `B3LYP/Def2SVP` tells the bridge which method/basis to use
- `Opt` tells Gaussian to run geometry optimization
- `External="/path/to/orca_scf.py"` points to this script
- `%nprocshared` and `%mem` are **automatically detected** and passed to ORCA
- **Note:** Gaussian writes `Def2SVP` (no hyphen); the script auto-maps it to ORCA's `def2-svp`

### 2. Run

```bash
g16 molecule.gjf
```

## How It Works

```
┌──────────────────────────────────────────────┐
│              Gaussian 16                      │
│  ┌────────────────────────────────────────┐  │
│  │  Geometry Optimizer (Opt)              │  │
│  │  - Check convergence                   │  │
│  │  - Generate new geometry               │  │
│  │  - Trust-radius / redundant internals  │  │
│  └──────────┬─────────────────────────────┘  │
│             │ geometry (communication file)   │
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

All ORCA cache files (`.gbw`, `.densities`, etc.) are stored in a **dedicated scratch directory** (`/run/media/SCR/Temp/` by default) and **automatically deleted** after each calculation. This keeps your working directory clean and avoids filling up disk space.

## Command-Line Options

| Option | Default | Description |
|--------|---------|-------------|
| `--method, -m` | auto-detect / `b3lyp` | DFT functional |
| `--basis, -b` | auto-detect / `def2-svp` | Basis set (ORCA naming) |
| `--charge, -c` | auto-detect | Molecular charge |
| `--mult` | auto-detect | Spin multiplicity |
| `--nprocs, -n` | auto-detect → `4` | Number of cores for ORCA |
| `--memory` | auto-detect → `4000` | Memory per core (MB) for ORCA |
| `--maxiter` | `150` | Max SCF iterations |
| `--force, -f` | off | Output forces (-∇E) instead of gradient |
| `--keep, -k` | off | Keep ORCA output files for debugging |
| `--scratch` | `/run/media/SCR/Temp` | Scratch directory for ORCA cache |
| `--orca-cmd` | `/home/.../orca` | Path to ORCA executable |
| `--extra` | `""` | Extra ORCA keywords |

### Priority for `--nprocs` and `--memory`

1. **CLI arguments** (`--nprocs 8 --memory 6000`)
2. **Environment variables** (`ORCA_NPROCS`, `ORCA_MEMORY`)
3. **Gaussian Link0** (`%nprocshared=8`, `%mem=16GB`) — auto-detected
4. **Hardcoded defaults** (`nprocs=4, memory=4000`)

Example with CLI overrides:

```gjf
#P Opt External="/path/to/orca_scf.py --nprocs 16 --memory 8000 --method wb97x-d3 --basis def2-tzvp"
```

## Basis Set Name Mapping (Gaussian → ORCA)

Gaussian uses `Def2SVP` (no hyphen); ORCA uses `def2-svp` (with hyphen). The script handles this automatically.

| Gaussian | ORCA |
|----------|------|
| `Def2SVP` | `def2-svp` |
| `Def2SVPP` | `def2-svpp` |
| `Def2TZVP` | `def2-tzvp` |
| `Def2TZVPP` | `def2-tzvpp` |
| `Def2QZVP` | `def2-qzvp` |
| `6-31G*` | `6-31G*` |
| `6-311+G**` | `6-311+G**` |
| `cc-pVDZ` | `cc-pVDZ` |

See the `BASIS_MAP` dictionary in `orca_scf.py` for the full list.

## Environment Variables

| Variable | Description | Default |
|----------|-------------|---------|
| `ORCA_CMD` | Path to ORCA executable | `/home/.../orca` |
| `ORCA_NPROCS` | Default number of cores | `4` |
| `ORCA_MEMORY` | Default memory per core (MB) | `4000` |
| `ORCA_SCRATCH` | Scratch directory root | `/run/media/SCR/Temp` |

## Output Files

- `<stem>.EOut` — Energy + gradient in Gaussian External format (the only file Gaussian needs)
- `<stem>_orca.engrad` — ORCA energy + gradient in machine-readable format (only with `--keep`)
- `<stem>_orca.property.txt` — ORCA detailed output (only with `--keep`)

## Troubleshooting

| Problem | Solution |
|---------|----------|
| SCF not converging | Add `SCF=NoVarAcc` to Gaussian route or try `--extra "%scf SlowConv end"` |
| Optimization going wrong direction | Try `--force` to flip gradient sign |
| ORCA not found | Set `--orca-cmd /path/to/orca` or `ORCA_CMD` env var |
| Disk full | Check `/run/media/SCR/Temp/`; old scratch dirs are auto-cleaned on success |
| Debug needed | Add `--keep` to preserve ORCA output files |

## License

MIT License — see [LICENSE](LICENSE) file.

## Citation

If you use this tool in your research, please cite the GitHub repository:

```bibtex
@misc{orca_g16_bridge,
  author       = {Jianqi Chen, Juan Li},
  title        = {orca\_g16\_bridge: ORCA SCF + Gaussian 16 Geometry Optimizer Bridge},
  year         = {2026},
  publisher    = {GitHub},
  howpublished = {\url{https://github.com/jqChen1566/orca_g16_bridge}},
  note         = {College of Chemistry and Materials Science,
                  Jinan University}
}
```

You should also cite Gaussian and ORCA as appropriate for the methods used.
