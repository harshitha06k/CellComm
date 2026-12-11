"""Load project preprocessing configuration without absolute paths."""
from __future__ import annotations

from pathlib import Path
import tomllib


def load_preprocessing_config(path: str | Path) -> dict[str, object]:
    """Load TOML settings and resolve configured paths relative to project root."""
    config_path = Path(path).resolve()
    with config_path.open("rb") as handle:
        config = tomllib.load(handle)
    project_root = config_path.parent.parent
    paths = config.get("paths", {})
    config["paths"] = {
        key: (project_root / value).resolve() if not Path(value).is_absolute() else Path(value)
        for key, value in paths.items()
    }
    return config
