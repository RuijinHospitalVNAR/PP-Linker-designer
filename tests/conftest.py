"""pytest 共享 fixture：把仓库根加入 sys.path。"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(REPO_ROOT))


@pytest.fixture(scope="session")
def repo_root() -> Path:
    return REPO_ROOT


@pytest.fixture(scope="session")
def config(repo_root) -> dict:
    from src.hcmi_linker_pipeline.config import load_config

    return load_config(repo_root / "config.yaml").raw


@pytest.fixture()
def ca_pdb_writer():
    """生成锯齿形 CA-only PDB（单位 Å）的工厂。"""

    def _write(n_res: int, start: int = 1, chain: str = "A", spacing_a: float = 3.8,
               x0: float = 10.0, zigzag_a: float = 1.0, perturb_every: int = 0,
               perturb_a: float = 0.0) -> str:
        lines = []
        for i in range(n_res):
            x = x0 + i * spacing_a + (perturb_a if (perturb_every and i % perturb_every == 0) else 0.0)
            y = (i % 2) * zigzag_a
            lines.append(
                f"ATOM  {5*i+1:5d}  CA  ALA {chain}{i+start:4d}    {x:8.3f}{y:8.3f}   0.000  1.00  0.00           C"
            )
        return "\n".join(lines) + "\n"

    return _write
