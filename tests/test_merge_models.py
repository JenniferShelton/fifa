import importlib.util
import pickle
import runpy
import sys
from pathlib import Path
from types import ModuleType
from typing import List
from unittest.mock import Mock

import pandas as pd
import pytest
from interpret.glassbox import ExplainableBoostingClassifier

SRC = Path(__file__).resolve().parents[1] / "src"


def load_module(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, str(SRC / (name + ".py")))
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def merger(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    monkeypatch.syspath_prepend(str(SRC))
    # BAM extraction is unrelated to model merging and requires pysamstats.
    bam_module = ModuleType("process_bam_file")
    setattr(bam_module, "get_column_idx", Mock())
    setattr(bam_module, "process_bam_file", Mock())
    monkeypatch.setitem(sys.modules, "process_bam_file", bam_module)
    classifier = load_module("classify_with_scaling")
    monkeypatch.setitem(sys.modules, "classify_with_scaling", classifier)
    module = load_module("merge_models")
    monkeypatch.setitem(sys.modules, "merge_models", module)
    return module


@pytest.fixture
def model_paths(tmp_path: Path) -> List[str]:
    features = pd.DataFrame({"a": range(12), "b": [0, 1, 2] * 4})
    labels = [0] * 6 + [1] * 6
    paths = []
    for seed in (1, 2):
        model = ExplainableBoostingClassifier(
            interactions=0,
            outer_bags=1,
            max_rounds=10,
            max_bins=4,
            validation_size=0,
            min_samples_leaf=1,
            n_jobs=1,
            random_state=seed,
        ).fit(features, labels)
        path = tmp_path / ("model%d.pkl" % seed)
        with path.open("wb") as handle:
            pickle.dump(model, handle)
        paths.append(str(path))
    return paths


@pytest.mark.parametrize("model_count", [1, 2])
@pytest.mark.parametrize("save", [False, True])
@pytest.mark.parametrize("benchmark_present", [False, True])
def test_merge_needs_no_benchmark_data(
    merger: ModuleType,
    model_paths: List[str],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    model_count: int,
    save: bool,
    benchmark_present: bool,
) -> None:
    execution_dir = tmp_path / "execution"
    execution_dir.mkdir()
    monkeypatch.chdir(execution_dir)
    if benchmark_present:
        directory = tmp_path / "data"
        directory.mkdir()
        for filename in ("FFG1_extracted_features.csv", "real_labels.csv"):
            (directory / filename).write_text("invalid benchmark data\n")
    read_csv = Mock(side_effect=AssertionError("Unexpected benchmark read"))
    monkeypatch.setattr(pd, "read_csv", read_csv)
    output = tmp_path / "merged.pkl"

    merger.merge_ebms(model_paths[:model_count], str(output) if save else None)

    read_csv.assert_not_called()
    assert output.exists() == save
    if save:
        with output.open("rb") as handle:
            model = pickle.load(handle)
        assert list(model.feature_names_in_) == ["a", "b"]
        predictions = model.predict(pd.DataFrame({"a": [0, 11], "b": [0, 2]}))
        assert predictions.tolist() == [0, 1]


def prepare_cli(monkeypatch: pytest.MonkeyPatch) -> None:
    for name in (
        "parallelizing_bam_metrics",
        "train_new_ebm",
        "train_with_hyperparameter",
        "recover_annotations",
    ):
        module = ModuleType(name)
        for attribute in ("process_bam_file", "predict_with_rna", "load_models"):
            setattr(module, attribute, Mock())
        monkeypatch.setitem(sys.modules, name, module)


def test_cli_merge_saves_without_benchmark_data(
    merger: ModuleType,
    model_paths: List[str],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    prepare_cli(monkeypatch)
    monkeypatch.chdir(tmp_path)
    output = tmp_path / "merged.pkl"
    monkeypatch.setattr(
        sys, "argv", ["cli.py", "merge", "-m"] + model_paths + ["-o", str(output)]
    )

    runpy.run_path(str(SRC / "cli.py"), run_name="__main__")

    assert output.is_file()
    with output.open("rb") as handle:
        model = pickle.load(handle)
    predictions = model.predict(pd.DataFrame({"a": [0, 11], "b": [0, 2]}))
    assert predictions.tolist() == [0, 1]


def test_cli_forwards_merge_arguments(
    merger: ModuleType,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    prepare_cli(monkeypatch)
    merge = Mock()
    monkeypatch.setattr(merger, "merge_ebms", merge)
    arguments = ["cli.py", "merge", "-m", "model.pkl", "-o", "merged.pkl"]
    monkeypatch.setattr(sys, "argv", arguments)

    runpy.run_path(str(SRC / "cli.py"), run_name="__main__")

    merge.assert_called_once_with(["model.pkl"], "merged.pkl")
