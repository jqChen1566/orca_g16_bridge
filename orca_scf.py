#!/usr/bin/env python3
"""
orca_scf.py — Bridge: ORCA SCF + Gaussian 16 Geometry Optimizer
===============================================================
Let Gaussian 16 drive the geometry optimization, while ORCA computes
the SCF energy and gradient at each step.

让 Gaussian 16 驱动几何优化，但每一步的 SCF 能量与梯度由 ORCA 计算。

Gaussian's optimizer is more robust (trust-radius, redundant internals),
while ORCA's SCF is faster (especially for DFT).

Author / 作者:     Jianqi Chen
Affiliation / 单位: College of Chemistry and Materials Science
                    Jinan University
Research / 方向:   Transition Metal Homogeneous Catalysis
                    
GitHub / 仓库:     https://github.com/jqChen1566/orca_g16_bridge

Usage (in the Gaussian route line):
    #P Opt External="/path/to/orca_scf.py"

    # Specify method & basis:
    #P B3LYP/Def2SVP Opt External="/path/to/orca_scf.py"

    # Control ORCA resources:
    #P Opt External="/path/to/orca_scf.py --nprocs 8 --memory 8000"

Requirements / 环境要求:
    - Gaussian 16
    - ORCA 5.0+ (set ORCA_CMD env var or use --orca-cmd)
    - Python 3.7+

Citation (BibTeX) / 引用格式:
    @misc{orca_g16_bridge,
      author       = {Chen Jianqi},
      title        = {orca_g16_bridge: ORCA SCF + Gaussian 16 Geometry
                      Optimizer Bridge},
      year         = {2026},
      publisher    = {GitHub},
      howpublished = {\\url{https://github.com/jqChen1566/orca_g16_bridge}},
    }

Basis set mapping (Gaussian → ORCA):
    def2svp  → def2-svp
    def2svpp → def2-svpp
    def2tzvp → def2-tzvp
    ... (see BASIS_MAP below)
"""

import os
import sys
import re
import subprocess
import shutil
import argparse
import tempfile
import textwrap
from pathlib import Path
from typing import List, Tuple, Optional

# ============================================================================
# Default Configuration / 默认配置
# ============================================================================

# Path to ORCA executable / ORCA 可执行文件路径
ORCA_CMD = os.environ.get("ORCA_CMD", "/home/chen_jianqi/orca/orca_6_1_1/orca")

# Default number of processors / 默认并行核数
NPROCS = int(os.environ.get("ORCA_NPROCS", "4"))

# Default memory per core in MB / 默认每核内存 (MB)
MEMORY = int(os.environ.get("ORCA_MEMORY", "4000"))

# Default DFT functional / 默认泛函
DEFAULT_METHOD = "b3lyp"

# Default basis set (ORCA naming) / 默认基组 (ORCA 命名)
DEFAULT_BASIS = "def2-svp"

# Maximum SCF iterations / SCF 最大迭代次数
SCF_MAXITER = 150

# ORCA timeout in seconds / ORCA 超时 (秒)
TIMEOUT = 7200

# ============================================================================
# Basis Set Name Mapping: Gaussian → ORCA
# 基组名称映射: Gaussian → ORCA
# Gaussian uses "def2svp" (no hyphen), ORCA uses "def2-svp" (with hyphen).
# Gaussian 用 "def2svp" (无连字符)，ORCA 用 "def2-svp" (有连字符).
# ============================================================================

BASIS_MAP = {
    # def2 series / def2 系列
    "def2svp":    "def2-svp",
    "def2svpp":   "def2-svpp",
    "def2tzvp":   "def2-tzvp",
    "def2tzvpp":  "def2-tzvpp",
    "def2qzvp":   "def2-qzvp",
    "def2qzvpp":  "def2-qzvpp",
    # Pople series / Pople 系列
    "sto-3g":     "STO-3G",
    "3-21g":      "3-21G",
    "6-31g":      "6-31G",
    "6-31g*":     "6-31G*",
    "6-31g**":    "6-31G**",
    "6-31+g*":    "6-31+G*",
    "6-31+g**":   "6-31+G**",
    "6-311g":     "6-311G",
    "6-311g*":    "6-311G*",
    "6-311g**":   "6-311G**",
    "6-311+g*":   "6-311+G*",
    "6-311+g**":  "6-311+G**",
    "6-311++g**": "6-311++G**",
    # Dunning series / Dunning 系列
    "cc-pvdz":    "cc-pVDZ",
    "cc-pvtz":    "cc-pVTZ",
    "cc-pvqz":    "cc-pVQZ",
    "cc-pv5z":    "cc-pV5Z",
    "aug-cc-pvdz":  "aug-cc-pVDZ",
    "aug-cc-pvtz":  "aug-cc-pVTZ",
    "aug-cc-pvqz":  "aug-cc-pVQZ",
}


def map_basis(g16_basis: str) -> str:
    """Map a Gaussian basis set name to ORCA naming convention.

    将 Gaussian 基组名映射为 ORCA 基组名。

    Parameters
    ----------
    g16_basis : str
        Gaussian basis set name, e.g. "Def2SVP" or "6-31G*"
        Gaussian 基组名, 如 "Def2SVP" 或 "6-31G*"

    Returns
    -------
    str
        ORCA basis set name, e.g. "def2-svp"
        ORCA 基组名, 如 "def2-svp"
    """
    # Normalize: remove spaces/parens, lowercase
    # 标准化: 去掉空格和括号, 转小写
    key = g16_basis.lower().replace(" ", "").replace("(", "").replace(")", "")
    return BASIS_MAP.get(key, g16_basis)


# ============================================================================
# Gaussian Input File Parser / Gaussian 输入文件解析器
# ============================================================================

class GaussianInput:
    """Parser for Gaussian External Interface communication file.

    Gaussian External 接口通信文件解析器。

    The communication file format / 通信文件格式:
        #Route line(s)
        [blank line / 空行]
        Title line
        [blank line / 空行]
        charge multiplicity
        AtomSymbol  x  y  z
        ...

    May also contain extra parameter lines.
    也可能包含额外的参数行。
    """

    def __init__(self, filepath: str):
        self.filepath = filepath
        self.route_lines: List[str] = []
        self.route: str = ""
        self.charge: int = 0
        self.mult: int = 1
        self.atoms: List[Tuple[str, float, float, float]] = []
        self.title: str = ""
        self._parse()

    def _parse(self) -> None:
        """Parse the Gaussian communication file.

        解析 Gaussian 通信文件。"""
        with open(self.filepath, 'r') as f:
            raw = f.read()

        lines = raw.splitlines()

        idx = 0
        # Parse route lines (start with #) and Link0 directives (start with %)
        # 解析 route 行 (以 # 开头) 和 Link0 指令 (以 % 开头)
        while idx < len(lines) and (
            lines[idx].strip().startswith('#') or
            lines[idx].strip().startswith('%') or
            lines[idx].strip() == ''
        ):
            stripped = lines[idx].strip()
            if stripped.startswith('#'):
                self.route_lines.append(stripped)
            idx += 1

        self.route = ' '.join(self.route_lines)

        # Skip empty lines / 跳过空行
        while idx < len(lines) and lines[idx].strip() == '':
            idx += 1

        # Title line / 标题行
        if idx < len(lines) and lines[idx].strip():
            self.title = lines[idx].strip()
            idx += 1

        # Skip empty lines / 跳过空行
        while idx < len(lines) and lines[idx].strip() == '':
            idx += 1

        # Charge & multiplicity / 电荷与自旋多重度
        if idx < len(lines):
            parts = lines[idx].split()
            if len(parts) >= 2:
                try:
                    self.charge = int(parts[0])
                    self.mult = int(parts[1])
                except ValueError:
                    pass
            idx += 1

        # Atom coordinates / 原子坐标
        for i in range(idx, len(lines)):
            stripped = lines[i].strip()
            if not stripped:
                break
            parts = stripped.split()
            if len(parts) >= 4:
                symbol = parts[0].capitalize()
                try:
                    x = float(parts[1])
                    y = float(parts[2])
                    z = float(parts[3])
                    self.atoms.append((symbol, x, y, z))
                except ValueError:
                    # Likely a non-coordinate line; stop parsing
                    # 可能遇到非坐标行, 终止解析
                    break

    @property
    def natoms(self) -> int:
        """Number of atoms / 原子数"""
        return len(self.atoms)

    def get_link0(self, key: str, default=None):
        """Extract a value from Gaussian Link0 directives.

        从 Gaussian Link0 指令中提取值。

        E.g. %nprocshared=8, %mem=16GB, %chk=test.chk

        Parameters
        ----------
        key : str
            Directive name (e.g. 'nprocshared', 'mem')
            指令名 (如 'nprocshared', 'mem')
        default : any
            Default value if not found / 找不到时的默认值

        Returns
        -------
        str or None
            Value string / 值字符串
        """
        try:
            with open(self.filepath, 'r') as f:
                for line in f:
                    line = line.strip()
                    if line.lower().startswith(f'%{key.lower()}'):
                        val = line.split('=', 1)[1].strip()
                        return val
        except Exception:
            pass
        return default

    def get_nprocshared(self, default: int = NPROCS) -> int:
        """Extract number of processors from %nprocshared.

        从 %nprocshared 提取并行核数。

        Parameters
        ----------
        default : int
            Fallback value / 回退默认值

        Returns
        -------
        int
            Number of processors / 并行核数
        """
        val = self.get_link0('nprocshared')
        if val is None:
            val = self.get_link0('nprocshared')  # also try lindaw / 也尝试 lindaw
        if val is None:
            return default
        try:
            return int(val)
        except ValueError:
            return default

    def get_total_memory_mb(self, default: int = None) -> int:
        """Extract total memory in MB from %mem directive.

        从 %mem 提取总内存 (单位 MB)。

        Supports / 支持格式:
            16GB, 8000MB, 100MW, 8000000 (default unit: words)

        Parameters
        ----------
        default : int, optional
            Fallback value / 回退默认值

        Returns
        -------
        int
            Total memory in MB / 总内存 (MB)
        """
        import re as _re
        val = self.get_link0('mem')
        if val is None:
            return default if default else MEMORY * NPROCS
        val = val.strip().upper()
        # Parse number and unit / 解析数字和单位
        m = _re.match(r'([\d.]+)\s*(GB|MB|MW|GW)?', val)
        if not m:
            return default if default else MEMORY * NPROCS
        num = float(m.group(1))
        unit = m.group(2) if m.group(2) else 'MW'
        if unit == 'GB':
            return int(num * 1000)  # ~1000 MB per GB / 约1000 MB
        elif unit == 'MB':
            return int(num)
        elif unit == 'MW':
            return int(num * 8.0 / 1_000_000)  # 1 MW ≈ 8 bytes → MB
        elif unit == 'GW':
            return int(num * 8.0 / 1_000)
        return int(num)

    def __repr__(self) -> str:
        return (f"GaussianInput(charge={self.charge}, mult={self.mult}, "
                f"natoms={self.natoms})")


# ============================================================================
# Route Line Parser: Detect Method & Basis Set
# Route 行解析: 检测泛函和基组
# ============================================================================

def parse_route_for_method_basis(route: str):
    """Extract DFT functional and basis set from Gaussian route line.

    从 Gaussian route 行提取泛函和基组。

    Supported formats / 支持格式:
        B3LYP/Def2SVP
        B3LYP/def2-SVP
        b3lyp def2svp
        #P B3LYP/6-31G* Opt

    Parameters
    ----------
    route : str
        Gaussian route section / Gaussian route 部分

    Returns
    -------
    tuple
        (method, basis) — both lowercase, ORCA naming for basis
        (泛函, 基组) — 均为小写, 基组使用 ORCA 命名
    """
    method = DEFAULT_METHOD
    basis = DEFAULT_BASIS

    # Strip Gaussian keyword markers / 去掉 # 关键字标记
    cleaned = route.replace('#P', ' ').replace('#p', ' ')\
                   .replace('#N', ' ').replace('#n', ' ')\
                   .replace('#T', ' ').replace('#t', ' ')

    # Pattern: Method/Basis (most common Gaussian syntax)
    # Match functionals with optional -D4/-D3BJ suffix, but strip for method name
    # 模式: 泛函/基组 (最常见的 Gaussian 写法)
    # 匹配带可选 -D4/-D3BJ 后缀的泛函名, 提取纯泛函名
    match = re.search(r'\b([a-zA-Z0-9]+(?:-[dD]\d[^\s/,]*)?)\s*/\s*([a-zA-Z0-9\-\+\*\(\)]+)\b', cleaned)
    if match:
        method_raw = match.group(1)  # e.g. "B3LYP-D4" or just "B3LYP"
        # Strip dispersion suffix to get the pure functional name
        # 去掉色散后缀得到纯泛函名
        method = re.sub(r'-[dD]\d.*$', '', method_raw).lower()
        basis_raw = match.group(2)
        basis = map_basis(basis_raw)
        return method, basis

    # Pattern: Method Basis (space-separated)
    # 模式: 泛函 基组 (空格分隔)
    # Exclude known Gaussian keywords / 排除 Gaussian 关键字
    g16_keywords = {'opt', 'freq', 'scf', 'mp2', 'ccsd', 'td', 'nmr',
                    'force', 'geom', 'guess', 'pop', 'scrf', 'integral',
                    'density', 'stable', 'volume', 'polar', 'nosymm',
                    'symmetry', 'int', 'external'}
    tokens = cleaned.split()
    for i, tok in enumerate(tokens):
        lowtok = tok.lower().split('=')[0].split('(')[0]
        if lowtok in g16_keywords:
            continue
        # If token contains /, prefer first pattern above
        # 如果 token 包含 /, 优先用上面的模式
        if '/' in tok:
            continue
        # Try to match basis set name / 尝试匹配基组名
        mapped = map_basis(tok)
        if mapped != tok or any(b in lowtok for b in ['def2', 'cc-pv', '6-31', '6-311', 'sto', '3-21']):
            basis = mapped
            # Previous non-keyword token is the method
            # 前一个非关键字 token 是泛函
            for j in range(i - 1, -1, -1):
                prev = tokens[j].lower().split('=')[0].split('(')[0]
                if prev not in g16_keywords and '/' not in prev:
                    method = prev
                    break
            break

    return method, basis


# ============================================================================
# Dispersion Correction Detection / 色散校正检测
# ============================================================================

# Mapping: Gaussian dispersion keyword → ORCA keyword
# 色散校正映射: Gaussian → ORCA
DISPERSION_MAP = {
    "-d4":    "D4",       # e.g. B3LYP-D4
    "-d3bj":  "D3BJ",     # e.g. B3LYP-D3BJ
    "-d3(bj)": "D3BJ",    # e.g. B3LYP-D3(BJ)
    "gd3bj":  "D3BJ",     # EmpiricalDispersion=GD3BJ
    "-d3":    "D3ZERO",   # e.g. B3LYP-D3 (zero-damping)
    "gd3":    "D3ZERO",   # EmpiricalDispersion=GD3
    "-d2":    "D2",       # e.g. B3LYP-D2
    "gd2":    "D2",       # EmpiricalDispersion=GD2
}


def parse_dispersion(route: str) -> str:
    """Detect dispersion correction from Gaussian route line.

    从 Gaussian route 行检测色散校正关键词。

    Supported patterns / 支持的模式:
        B3LYP-D4          → ORCA: D4
        B3LYP-D3BJ        → ORCA: D3BJ
        B3LYP-D3(BJ)      → ORCA: D3BJ
        B3LYP-D3          → ORCA: D3ZERO
        EmpiricalDispersion=GD3BJ  → ORCA: D3BJ
        EmpiricalDispersion=GD3    → ORCA: D3ZERO

    Parameters
    ----------
    route : str
        Gaussian route section / Gaussian route 部分

    Returns
    -------
    str
        ORCA dispersion keyword, or empty string if none detected
        ORCA 色散校正关键词, 未检测到时返回空字符串
    """
    route_lower = route.lower()

    # High-priority: check for EmpiricalDispersion=
    # 高优先级: 检查 EmpiricalDispersion=
    m = re.search(r'empiricaldispersion\s*=\s*(\w+)', route_lower)
    if m:
        key = m.group(1)
        if key in DISPERSION_MAP:
            return DISPERSION_MAP[key]

    # Check functional suffix: e.g. B3LYP-D4, B3LYP-D3BJ, B3LYP-D3(BJ)
    # 检查泛函后缀: 如 B3LYP-D4, B3LYP-D3BJ, B3LYP-D3(BJ)
    # Match "-D4", "-D3BJ", "-D3(BJ)", "-D3", "-D2" after a functional name
    m = re.search(r'\b[a-z0-9]+(-d\d[^\s/,]*)', route_lower)
    if m:
        suffix = m.group(1)  # e.g. "-d4", "-d3bj", "-d3(bj)", "-d3"
        # Normalize: remove parentheses and extra chars
        suffix_clean = suffix.replace('(', '').replace(')', '')
        if suffix_clean in DISPERSION_MAP:
            return DISPERSION_MAP[suffix_clean]

    return ""


# ============================================================================
# ORCA Input Generator / ORCA 输入文件生成器
# ============================================================================

def write_orca_input(
    atoms: List[Tuple[str, float, float, float]],
    method: str,
    basis: str,
    charge: int,
    mult: int,
    nprocs: int = NPROCS,
    memory: int = MEMORY,
    maxiter: int = SCF_MAXITER,
    dispersion: str = "",
    extra_keywords: str = "",
    output_path: str = "orca.inp",
) -> str:
    """Generate an ORCA input file for single-point energy + gradient.

    生成 ORCA 单点能+梯度计算的输入文件。

    Parameters
    ----------
    atoms : list
        Atom list [(symbol, x, y, z), ...] / 原子列表 [(元素符号, x, y, z), ...]
    method : str
        DFT functional (ORCA format), e.g. 'b3lyp'
        DFT 泛函 (ORCA 格式), 如 'b3lyp'
    basis : str
        Basis set (ORCA format), e.g. 'def2-svp'
        基组 (ORCA 格式), 如 'def2-svp'
    charge : int
        Molecular charge / 分子电荷
    mult : int
        Spin multiplicity / 自旋多重度
    nprocs : int
        Number of processors / 并行核数
    memory : int
        Memory per core in MB / 每核内存 (MB)
    maxiter : int
        Max SCF iterations / SCF 最大迭代次数
    dispersion : str
        ORCA dispersion keyword, e.g. 'D4', 'D3BJ', '' for none
        ORCA 色散校正关键词, 如 'D4', 'D3BJ', '' 表示不使用
    extra_keywords : str
        Additional ORCA keywords / 额外的 ORCA 关键词
    output_path : str
        Output file path / 输出文件路径

    Returns
    -------
    str
        Path to ORCA input file / ORCA 输入文件路径
    """
    xyz_block = ""
    for symbol, x, y, z in atoms:
        xyz_block += f"  {symbol:<3s}  {x:14.8f}  {y:14.8f}  {z:14.8f}\n"

    # Build the ! keyword line / 构建 ! 关键词行
    disp_str = f" {dispersion}" if dispersion else ""
    orca_input = textwrap.dedent(f"""\
        ! {method.upper()}{disp_str} {basis} TightSCF EnGrad
        %pal nprocs {nprocs} end
        %maxcore {memory}
        %scf
          MaxIter {maxiter}
        end
        {extra_keywords}
        * xyz {charge} {mult}
        {xyz_block}*
    """)

    with open(output_path, 'w') as f:
        f.write(orca_input)

    return output_path


# ============================================================================
# ORCA Execution / ORCA 执行
# ============================================================================

def run_orca(input_path: str, orca_cmd: str = ORCA_CMD,
             timeout: int = TIMEOUT) -> Tuple[str, int, str]:
    """Run ORCA and return the working directory.

    运行 ORCA 并返回工作目录。

    ORCA produces output files in the current working directory, named after
    the input file stem:
      ORCA 6+: .engrad, .property.txt, .gbw, etc.
      ORCA 5:  .out (traditional text output)

    Parameters
    ----------
    input_path : str
        Path to ORCA input file / ORCA 输入文件路径
    orca_cmd : str
        Absolute path to ORCA executable / ORCA 可执行文件的绝对路径
    timeout : int
        Timeout in seconds / 超时秒数

    Returns
    -------
    tuple
        (workdir, returncode, stderr_string)
        (工作目录, 返回码, stderr 字符串)
    """
    workdir = os.path.dirname(os.path.abspath(input_path))
    cmd = [orca_cmd, os.path.basename(input_path)]

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            cwd=workdir,
        )
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"ORCA calculation timed out ({timeout}s): {input_path}"
                           f"\nORCA 计算超时 ({timeout}s): {input_path}")

    return workdir, result.returncode, result.stderr


# ============================================================================
# ORCA Output Parser / ORCA 输出解析器
# ============================================================================

def parse_orca_engrad(engrad_path: str) -> Tuple[float, List[Tuple[float, float, float]]]:
    """Parse ORCA 6 .engrad file for energy and gradient.

    解析 ORCA 6 的 .engrad 文件，提取能量和梯度。

    .engrad file format / .engrad 文件格式:
        # Number of atoms
        <natoms>
        # The current total energy in Eh
        <energy>
        # The current gradient in Eh/bohr
        <g1x> <g1y> <g1z>  (1-3 values per line, 3*natoms total)
        # The atomic numbers and current coordinates in Bohr
        ...

    Parameters
    ----------
    engrad_path : str
        Path to .engrad file / .engrad 文件路径

    Returns
    -------
    tuple
        (energy_hartree, gradient_list)
        (能量_Hartree, 梯度列表)

    Raises
    ------
    RuntimeError
        If file format is invalid / 若文件格式无效
    """
    with open(engrad_path, 'r') as f:
        content = f.read()

    # Extract non-comment, non-empty lines / 提取非注释非空行
    lines = [l.strip() for l in content.splitlines()
             if l.strip() and not l.strip().startswith('#')]

    if len(lines) < 2:
        raise RuntimeError(f"Invalid .engrad file format: {engrad_path}"
                           f"\n.engrad 文件格式异常: {engrad_path}")

    natoms = int(lines[0])
    energy = float(lines[1])

    # Gradient: next 3*natoms floating-point values
    # 梯度: 接下来 3*natoms 个浮点数
    grad_flat = []
    idx = 2
    while len(grad_flat) < 3 * natoms and idx < len(lines):
        for val in lines[idx].split():
            grad_flat.append(float(val))
        idx += 1

    if len(grad_flat) < 3 * natoms:
        raise RuntimeError(
            f"Insufficient gradient values in .engrad: "
            f"expected {3*natoms}, got {len(grad_flat)}"
            f"\n.engrad 中梯度值不足：期望 {3*natoms}，实际 {len(grad_flat)}"
        )

    # Pack into (gx, gy, gz) triples / 打包为 (gx, gy, gz) 三元组
    gradient = []
    for i in range(natoms):
        gx = grad_flat[3 * i]
        gy = grad_flat[3 * i + 1]
        gz = grad_flat[3 * i + 2]
        gradient.append((gx, gy, gz))

    return energy, gradient


def check_scf_convergence_property(property_path: str) -> bool:
    """Check SCF convergence status in ORCA property.txt.

    检查 ORCA property.txt 中的 SCF 收敛状态。

    Parameters
    ----------
    property_path : str
        Path to .property.txt file / .property.txt 文件路径

    Returns
    -------
    bool
        True if SCF converged normally / True 表示 SCF 正常收敛
    """
    if not os.path.exists(property_path):
        return True  # Cannot check, assume OK / 无法检查, 假设通过
    with open(property_path, 'r') as f:
        content = f.read()
    if 'NORMAL TERMINATION' in content:
        return True
    if 'ERROR' in content or 'ABORT' in content.upper():
        return False
    return True


def parse_orca_output(workdir: str, input_stem: str = "orca"
                      ) -> Tuple[float, List[Tuple[float, float, float]]]:
    """Parse ORCA output for total energy and gradient.

    解析 ORCA 输出，提取总能量与梯度。

    Prefers ORCA 6 .engrad format, falls back to ORCA 5 .out format.
    优先使用 ORCA 6 的 .engrad 文件, 回退到 ORCA 5 的 .out 文件。

    Parameters
    ----------
    workdir : str
        ORCA working directory / ORCA 工作目录
    input_stem : str
        ORCA input file stem (without path or extension)
        ORCA 输入文件 stem (不含路径和扩展名)

    Returns
    -------
    energy : float
        Total energy in Hartree / 总能量 (Hartree)
    gradient : list of (gx, gy, gz)
        Gradient ∂E/∂R in Hartree/Bohr, one tuple per atom
        梯度 ∂E/∂R (Hartree/Bohr)，每个原子一项

    Raises
    ------
    RuntimeError
        If SCF not converged or energy/gradient not found
        若 SCF 未收敛或找不到能量/梯度
    """
    engrad_file = os.path.join(workdir, input_stem + ".engrad")
    property_file = os.path.join(workdir, input_stem + ".property.txt")
    out_file = os.path.join(workdir, input_stem + ".out")

    # ── Preferred: ORCA 6 .engrad format / 优先: ORCA 6 .engrad 格式 ──
    if os.path.exists(engrad_file):
        if not check_scf_convergence_property(property_file):
            raise RuntimeError("ORCA SCF did not converge or terminated abnormally!"
                               "\nORCA SCF 未收敛或异常终止！")

        energy, gradient = parse_orca_engrad(engrad_file)

        if gradient:
            return energy, gradient

    # ── Fallback: ORCA 5 .out format / 回退: ORCA 5 .out 格式 ──
    if os.path.exists(out_file):
        with open(out_file, 'r') as f:
            content = f.read()

        # Check SCF convergence / 检查 SCF 收敛
        if re.search(r'SCF NOT CONVERGED|The SCF has not yet converged', content):
            raise RuntimeError("ORCA SCF did not converge!\nORCA SCF 未收敛！")

        # Parse energy / 解析能量
        energy = None
        m = re.search(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)', content)
        if m:
            energy = float(m.group(1))
        if energy is None:
            m = re.search(r'Total Energy\s*[=:]\s*(-?\d+\.\d+)', content)
            if m:
                energy = float(m.group(1))
        if energy is None:
            raise RuntimeError("Could not find total energy in ORCA output."
                               "\n在 ORCA 输出中未找到总能量。")

        # Parse gradient (traditional .out format) / 解析梯度 (传统 .out 格式)
        gradient = []
        grad_match = re.search(
            r'CARTESIAN GRADIENT\s*\n\s*-+\s*\n(.*?)(?:\n\s*\n|\n\s*-+\s*\n|$)',
            content, re.DOTALL
        )
        if grad_match:
            for line in grad_match.group(1).strip().splitlines():
                parts = line.strip().split()
                if len(parts) >= 5:
                    try:
                        gradient.append((
                            float(parts[-3]), float(parts[-2]), float(parts[-1])
                        ))
                    except ValueError:
                        continue

        if not gradient:
            raise RuntimeError("Could not find gradient in ORCA .out file."
                               "\n在 ORCA .out 中未找到梯度。")

        return energy, gradient

    raise RuntimeError(
        "Cannot find ORCA output files. Tried:\n"
        f"  {engrad_file}\n"
        f"  {out_file}"
        f"\n找不到 ORCA 输出文件。尝试过: {engrad_file}, {out_file}"
    )


# ============================================================================
# Gaussian External Interface Output Writer
# Gaussian 外部接口输出写入器
# ============================================================================

def write_gaussian_output(
    atoms: List[Tuple[str, float, float, float]],
    energy: float,
    gradient: List[Tuple[float, float, float]],
    output_path: str,
    sign: float = 1.0,
) -> str:
    """Write energy and gradient in Gaussian External interface format.

    写出 Gaussian 外部接口所需的能量和梯度文件。

    Output format (Gaussian External interface spec):
        Energy = <energy>
        <symbol> <x> <y> <z> <sign*gx> <sign*gy> <sign*gz>
        ...

    Parameters
    ----------
    atoms : list
        Atom list / 原子列表
    energy : float
        Total energy in Hartree / 总能量 (Hartree)
    gradient : list
        Gradient (∂E/∂R, Hartree/Bohr) / 梯度 (∂E/∂R, Hartree/Bohr)
    output_path : str
        Output file path / 输出文件路径
    sign : float
        Gradient sign: +1 = gradient, -1 = force
        梯度符号: +1 = gradient, -1 = force

    Returns
    -------
    str
        Output file path / 输出文件路径
    """
    with open(output_path, 'w') as f:
        f.write(f"Energy = {energy:16.12f}\n")
        for i, (symbol, x, y, z) in enumerate(atoms):
            if i < len(gradient):
                gx, gy, gz = gradient[i]
                f.write(f"{symbol:<4s} {x:16.10f} {y:16.10f} {z:16.10f} "
                        f"{sign * gx:16.10f} {sign * gy:16.10f} {sign * gz:16.10f}\n")
            else:
                # No gradient for this atom (should not happen)
                # 该原子无梯度 (不应发生)
                f.write(f"{symbol:<4s} {x:16.10f} {y:16.10f} {z:16.10f} "
                        f"0.0 0.0 0.0\n")

    return output_path


# ============================================================================
# Main Program / 主程序
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="ORCA SCF + Gaussian 16 Geometry Optimizer Bridge\n"
                    "ORCA SCF + Gaussian 16 几何优化器 桥接程序",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent("""\
            Examples / 示例:
              Gaussian route:
                #P B3LYP/Def2SVP Opt External="/home/user/orca_scf.py"

                #P Opt External="/home/user/orca_scf.py --method b3lyp --basis def2-svp"

                #P Opt=CalcFC External="/home/user/orca_scf.py --nprocs 8 --memory 6000"

            Basis set mapping (Gaussian -> ORCA) / 基组名映射:
              Def2SVP -> def2-svp,  Def2TZVP -> def2-tzvp,  6-31G* -> 6-31G*
              cc-pVDZ -> cc-pVDZ,  etc. / 等等...
        """),
    )

    parser.add_argument(
        'input_file',
        help="Gaussian communication/input file (passed automatically by Gaussian)\n"
             "Gaussian 通信/输入文件 (由 Gaussian 自动传入)"
    )
    parser.add_argument(
        '--method', '-m', type=str, default=None,
        help=f"DFT functional (default: auto-detect or {DEFAULT_METHOD})\n"
             f"DFT 泛函 (默认: 自动检测或 {DEFAULT_METHOD})"
    )
    parser.add_argument(
        '--basis', '-b', type=str, default=None,
        help=f"Basis set in ORCA naming (default: auto-detect or {DEFAULT_BASIS})\n"
             f"基组名 ORCA 格式 (默认: 自动检测或 {DEFAULT_BASIS})"
    )
    parser.add_argument(
        '--charge', '-c', type=int, default=None,
        help="Molecular charge (default: read from input file)\n"
             "电荷 (默认: 从输入文件读取)"
    )
    parser.add_argument(
        '--mult', type=int, default=None,
        help="Spin multiplicity (default: read from input file)\n"
             "自旋多重度 (默认: 从输入文件读取)"
    )
    parser.add_argument(
        '--nprocs', '-n', type=int, default=None,
        help=f"Number of cores for ORCA (default: auto-detect %%nprocshared or {NPROCS})\n"
             f"ORCA 并行核数 (默认: 自动检测 %%nprocshared 或 {NPROCS})"
    )
    parser.add_argument(
        '--memory', type=int, default=None,
        help=f"Memory per core in MB for ORCA (default: auto-detect %%mem or {MEMORY})\n"
             f"ORCA 每核内存/MB (默认: 自动检测 %%mem 或 {MEMORY})"
    )
    parser.add_argument(
        '--maxiter', type=int, default=SCF_MAXITER,
        help=f"Max SCF iterations (default: {SCF_MAXITER})\n"
             f"SCF 最大迭代次数 (默认: {SCF_MAXITER})"
    )
    parser.add_argument(
        '--force', '-f', action='store_true',
        help="Output forces (F=-gradient) instead of gradient (some Gaussian interfaces)\n"
             "输出力 (F=-gradient) 而非梯度 (Gaussian 某些接口需要)"
    )
    parser.add_argument(
        '--keep', '-k', action='store_true',
        help="Keep ORCA output files (.engrad, .property.txt) alongside .EOut for debugging\n"
             "保留 ORCA 输出文件 (.engrad, .property.txt) 到 .EOut 同目录以供调试"
    )
    parser.add_argument(
        '--orca-cmd', type=str, default=None,
        help=f"Path to ORCA executable (default: {ORCA_CMD})\n"
             f"ORCA 可执行文件路径 (默认: {ORCA_CMD})"
    )
    parser.add_argument(
        '--dispersion', '-d', type=str, default=None,
        help="Dispersion correction: D4, D3BJ, D3ZERO, D2 (default: auto-detect from route)\n"
             "色散校正: D4, D3BJ, D3ZERO, D2 (默认: 自动检测)"
    )
    parser.add_argument(
        '--extra', type=str, default="",
        help="Extra ORCA keywords to append to input file\n"
             "传递给 ORCA 的额外关键词"
    )
    parser.add_argument(
        '--scratch', type=str,
        default=os.environ.get("ORCA_SCRATCH", "/run/media/SCR/Temp"),
        help="Scratch directory root for ORCA cache files "
             "(default: /run/media/SCR/Temp, also via ORCA_SCRATCH env var)\n"
             "ORCA 缓存根目录 (默认: /run/media/SCR/Temp，可通过 ORCA_SCRATCH 环境变量设置)"
    )

    args = parser.parse_args()

    # Set ORCA command / 设置 ORCA 命令
    orca_cmd = args.orca_cmd if args.orca_cmd else ORCA_CMD

    # ── Create temp working directory under scratch root ──
    # All ORCA cache files stay here, auto-cleaned after calculation.
    # 在 scratch 根目录下创建临时工作目录，所有 ORCA 缓存文件在此，计算完成后自动清空。
    scratch_root = args.scratch if args.scratch else tempfile.gettempdir()
    os.makedirs(scratch_root, exist_ok=True)
    workdir = tempfile.mkdtemp(prefix='orca_g16_', dir=scratch_root)
    print(f"[orca_scf] Scratch directory: {workdir}", file=sys.stderr)

    exit_code = 0
    try:
        # ── Step 1: Parse Gaussian input / 步骤 1: 解析 Gaussian 输入 ──
        print(f"[orca_scf] Parsing Gaussian input: {args.input_file}", file=sys.stderr)
        g16_inp = GaussianInput(args.input_file)
        print(f"[orca_scf]   {g16_inp}", file=sys.stderr)
        for atom in g16_inp.atoms:
            print(f"[orca_scf]     {atom[0]} {atom[1]:10.6f} {atom[2]:10.6f} {atom[3]:10.6f}",
                  file=sys.stderr)

        # ── Step 2a: Determine method/basis/charge/multiplicity ──
        # 步骤 2a: 确定方法/基组/电荷/多重度
        charge = args.charge if args.charge is not None else g16_inp.charge
        mult = args.mult if args.mult is not None else g16_inp.mult

        if args.method:
            method = args.method.lower()
            basis = args.basis if args.basis else DEFAULT_BASIS
        else:
            method, basis = parse_route_for_method_basis(g16_inp.route)
            if args.basis:
                basis = args.basis

        # ── Step 2a.5: Detect dispersion correction ──
        # 步骤 2a.5: 检测色散校正
        if args.dispersion is not None:
            dispersion = args.dispersion
        else:
            dispersion = parse_dispersion(g16_inp.route)

        print(f"[orca_scf] Method={method}  Basis={basis}  "
              f"Dispersion={dispersion if dispersion else 'none'}  "
              f"Charge={charge}  Mult={mult}", file=sys.stderr)

        # ── Step 2b: Determine nprocs and memory ──
        # Priority: CLI > env vars > Gaussian Link0 > defaults
        # 步骤 2b: 确定并行数和内存
        # 优先级: 命令行 > 环境变量 > Gaussian Link0 > 默认值
        if args.nprocs is not None:
            nprocs = args.nprocs
        else:
            nprocs = g16_inp.get_nprocshared(default=NPROCS)
        if args.memory is not None:
            memory_per_core = args.memory
        else:
            # Get total memory from %mem, divide by nprocs for per-core value
            # 从 %mem 获取总内存, 除以核数得到每核值
            total_mem_mb = g16_inp.get_total_memory_mb()
            memory_per_core = max(500, total_mem_mb // nprocs)

        print(f"[orca_scf] NProcs={nprocs}  Memory={memory_per_core} MB/core  "
              f"(total_mem ~{nprocs * memory_per_core // 1000} GB)", file=sys.stderr)

        # ── Step 3: Generate ORCA input file / 步骤 3: 生成 ORCA 输入文件 ──
        orca_inp = os.path.join(workdir, "orca.inp")
        write_orca_input(
            atoms=g16_inp.atoms,
            method=method,
            basis=basis,
            charge=charge,
            mult=mult,
            nprocs=nprocs,
            memory=memory_per_core,
            maxiter=args.maxiter,
            dispersion=dispersion,
            extra_keywords=args.extra,
            output_path=orca_inp,
        )

        # ── Step 4: Run ORCA / 步骤 4: 运行 ORCA ──
        print(f"[orca_scf] Running ORCA ...", file=sys.stderr)
        workdir, retcode, stderr = run_orca(orca_inp, orca_cmd=orca_cmd,
                                            timeout=TIMEOUT)

        if retcode != 0:
            print(f"[orca_scf] WARNING: ORCA exit code = {retcode}", file=sys.stderr)
            if stderr:
                print(f"[orca_scf] ORCA stderr (last 10 lines):", file=sys.stderr)
                for line in stderr.strip().splitlines()[-10:]:
                    print(f"[orca_scf]   {line}", file=sys.stderr)

        # ── Step 5: Parse ORCA output ──
        # ORCA 6 output: orca.engrad (+ orca.property.txt)
        # ORCA 5 output: orca.out
        # 步骤 5: 解析 ORCA 输出
        energy, gradient = parse_orca_output(workdir, input_stem="orca")
        print(f"[orca_scf] Energy = {energy:16.12f} Hartree", file=sys.stderr)
        print(f"[orca_scf] Gradient: {len(gradient)} atoms", file=sys.stderr)

        # ── Step 6: Write Gaussian External output ──
        # Gaussian expects output file with same stem as input, suffix .EOut
        # 步骤 6: 写出 Gaussian 外部接口输出
        # Gaussian 期望输出文件与输入文件同 stem, 后缀 .EOut
        base = os.path.splitext(args.input_file)[0]
        g16_out = base + ".EOut"
        sign = -1.0 if args.force else 1.0

        write_gaussian_output(
            atoms=g16_inp.atoms,
            energy=energy,
            gradient=gradient,
            output_path=g16_out,
            sign=sign,
        )
        print(f"[orca_scf] Results written to: {g16_out}", file=sys.stderr)

        # ── Debug mode: preserve ORCA output files ──
        # 调试模式: 保留 ORCA 输出文件
        if args.keep:
            base_stem = os.path.splitext(args.input_file)[0]
            for ext in [".engrad", ".property.txt", ".out"]:
                src = os.path.join(workdir, "orca" + ext)
                if os.path.exists(src):
                    dst = base_stem + "_orca" + ext
                    shutil.copy(src, dst)
                    print(f"[orca_scf] ORCA output copy: {dst}", file=sys.stderr)

    except Exception as e:
        import traceback
        print(f"[orca_scf] ERROR: {e}", file=sys.stderr)
        traceback.print_exc(file=sys.stderr)
        exit_code = 1

    finally:
        # ── Always clean up scratch directory (contains .gbw etc.) ──
        # 始终清理 ORCA 缓存目录 (含 .gbw 等大文件)
        if args.keep:
            print(f"[orca_scf] Scratch files kept at: {workdir}", file=sys.stderr)
            print(f"[orca_scf] (Please delete manually when done)", file=sys.stderr)
        else:
            shutil.rmtree(workdir, ignore_errors=True)
            print(f"[orca_scf] Scratch directory cleaned", file=sys.stderr)

    sys.exit(exit_code)


if __name__ == "__main__":
    main()
