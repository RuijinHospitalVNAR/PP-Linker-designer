from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict

import yaml


@dataclass
class Config:
    raw: Dict[str, Any]

    @property
    def paths(self) -> Dict[str, Any]:
        return self.raw.get("paths", {})

    @property
    def linker_library(self) -> Dict[str, Any]:
        return self.raw.get("linker_library", {})

    @property
    def filters(self) -> Dict[str, Any]:
        return self.raw.get("filters", {})

    @property
    def weights(self) -> Dict[str, Any]:
        return self.raw.get("weights", {})

    @property
    def md(self) -> Dict[str, Any]:
        return self.raw.get("md", {})

    @property
    def run(self) -> Dict[str, Any]:
        return self.raw.get("run", {})


def load_config(path: str | Path) -> Config:
    path = Path(path)
    with path.open("r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    return Config(raw=data)
