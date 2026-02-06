from __future__ import annotations

import hashlib
import json
from typing import Any, Dict


def compute_candidate_id(sequence: str, config_subset: Dict[str, Any]) -> str:
    """基于 linker 序列和配置子集（与筛选相关参数）生成稳定的 SHA1 ID。

    参数
    ------
    sequence:
        完整 linker 氨基酸序列（单字母）。
    config_subset:
        与构建/筛选强相关的配置子集（例如 filters、weights、md 设置），
        需是 JSON 可序列化对象。
    """

    payload = {
        "sequence": sequence,
        "config": config_subset,
    }
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha1(blob).hexdigest()
