from collections import namedtuple
from pathlib import Path
from unittest.mock import patch

import pytest

from src.ligand_receptor.expression_analysis import _require_cache_space
from src.ligand_receptor.run_analysis import PROJECT_ROOT, _project_path


def test_analysis_cache_and_output_paths_are_project_local():
    cache = _project_path("Data/processed/expression_sparse", PROJECT_ROOT / "Data" / "processed" / "expression_sparse", "--cache")
    output = _project_path("results/smoke", PROJECT_ROOT / "results", "--output")
    assert cache == PROJECT_ROOT / "Data" / "processed" / "expression_sparse"
    assert output == PROJECT_ROOT / "results" / "smoke"
    with pytest.raises(ValueError, match="inside"):
        _project_path("D:/analysis/cache", PROJECT_ROOT / "Data" / "processed" / "expression_sparse", "--cache")


def test_disk_check_fails_before_cache_creation_when_space_is_low():
    Usage = namedtuple("Usage", "total used free")
    with patch("src.ligand_receptor.expression_analysis.shutil.disk_usage", return_value=Usage(10**9, 10**9, 0)):
        with pytest.raises(OSError, match="Insufficient disk space"):
            _require_cache_space(Path("cache"), Path("Data/raw_data_10x.txt"), 200, 64734)
