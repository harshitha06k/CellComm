"""Leakage-resistant cell and sample-group partitions."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit, train_test_split


@dataclass(frozen=True)
class CellPartitions:
    train: np.ndarray
    validation: np.ndarray
    test: np.ndarray
    strategy: str
    group_column: str | None = None


def assert_disjoint_cells(*partitions: np.ndarray) -> None:
    sets = [set(np.asarray(p, dtype=np.int64).tolist()) for p in partitions]
    for i, left in enumerate(sets):
        for right in sets[i + 1 :]:
            overlap = left.intersection(right)
            if overlap:
                raise AssertionError(f"Underlying cells overlap between partitions: {sorted(overlap)[:5]}")


def _group_partition(groups: np.ndarray, holdout_fraction: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    unique = pd.unique(groups)
    if len(unique) < 3:
        raise ValueError("Group split requires at least three distinct groups for train/validation/test")
    splitter = GroupShuffleSplit(n_splits=1, test_size=holdout_fraction, random_state=seed)
    keep, holdout = next(splitter.split(np.zeros(len(groups)), groups=groups))
    return keep, holdout


def split_cells(
    metadata: pd.DataFrame,
    *,
    strategy: str = "group",
    label_column: str | None = "annotation",
    group_column: str = "Fetus",
    test_size: float = 0.2,
    validation_size: float = 0.1,
    random_seed: int = 42,
) -> CellPartitions:
    """Split cell row indices before pair generation or fitting any transform.

    ``cell`` stratifies labels but allows the same Fetus/sample in each partition.
    ``group`` keeps entire metadata groups together and is the safer default when
    evaluating generalization beyond a sampled developmental/sample grouping.
    """
    n = len(metadata)
    if n < 3 or not (0 < test_size < 1) or not (0 < validation_size < 1):
        raise ValueError("Need at least three cells and test/validation fractions in (0,1)")
    all_rows = np.arange(n, dtype=np.int64)
    if strategy == "cell":
        labels = metadata[label_column].to_numpy() if label_column and label_column in metadata else None
        remaining, test = train_test_split(
            all_rows, test_size=test_size, random_state=random_seed, stratify=labels
        )
        val_fraction_of_remaining = validation_size / (1 - test_size)
        remaining_labels = labels[remaining] if labels is not None else None
        train, validation = train_test_split(
            remaining,
            test_size=val_fraction_of_remaining,
            random_state=random_seed + 1,
            stratify=remaining_labels,
        )
        parts = CellPartitions(train, validation, test, strategy)
    elif strategy == "group":
        if group_column not in metadata:
            raise ValueError(f"Group column {group_column!r} is absent")
        groups = metadata[group_column].to_numpy()
        keep, test = _group_partition(groups, test_size, random_seed)
        val_fraction_of_remaining = validation_size / (1 - test_size)
        train_local, val_local = _group_partition(
            groups[keep], val_fraction_of_remaining, random_seed + 1
        )
        parts = CellPartitions(keep[train_local], keep[val_local], test, strategy, group_column)
        train_groups = set(groups[parts.train])
        val_groups = set(groups[parts.validation])
        test_groups = set(groups[parts.test])
        if train_groups & val_groups or train_groups & test_groups or val_groups & test_groups:
            raise AssertionError("Group labels overlap across partitions")
    else:
        raise ValueError("strategy must be 'cell' or 'group'")
    assert_disjoint_cells(parts.train, parts.validation, parts.test)
    return parts
