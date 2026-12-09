import json
from pathlib import Path

import numpy as np
import pytest

from tests.e2e_runner_factory import prepare_complex_data_e2e_runner
from tests.e2e_runners import E2ERunner, StatsComputer
from tests.types import DiffusionModelType, DWIStage, StatsDict, ToleranceProfile
from tests.utils import assert_stats

ground_truth = json.loads(Path("tests/benchmark/D5_complex_data.json").read_text())

test_dir = Path("tests/")
data_dir = test_dir / "data/D5/"
scratch_dir = test_dir / "tmp_D5/"


@pytest.fixture(scope="module", autouse=True)
def runner(request: pytest.FixtureRequest):
    test_runner: E2ERunner = prepare_complex_data_e2e_runner(scratch_dir, data_dir)

    try:
        test_runner.run()
        yield test_runner

    finally:
        no_cleanup = request.config.getoption("--no-cleanup")

        if not no_cleanup:
            test_runner.cleanup()


@pytest.fixture(scope="module")
def stats_computer(runner: E2ERunner):
    valid_echo_times = [60.0]
    stats_computer = StatsComputer(runner, roi_dir=data_dir, valid_echo_times=valid_echo_times)
    return stats_computer


@pytest.fixture(scope="module")
def tol_profile(tolerance_config: dict) -> ToleranceProfile:
    profile = tolerance_config["dataset_profiles"]["D5"]
    return tolerance_config["tolerances"][profile]


def test_wm_ratio(stats_computer: StatsComputer, tol_profile: ToleranceProfile):
    print("E2E TEST: D5 COMPLEX DATA")
    wm_ratio = stats_computer.compute_wm_ratio()
    expected_ratio = ground_truth["wm_ratio"]
    print(f"wm_ratio: {wm_ratio}, expected_ratio: {expected_ratio}")
    assert np.isclose(wm_ratio, expected_ratio, atol=tol_profile["wm_ratio_atol"])


@pytest.mark.parametrize("preproc_stage, expected_stats", ground_truth["b0_stats"].items())
def test_b0_stats(
    stats_computer: StatsComputer,
    preproc_stage: DWIStage,
    expected_stats: StatsDict,
    tol_profile: ToleranceProfile,
):
    print("E2E TEST: D5 COMPLEX DATA")
    b0_stats = stats_computer.compute_b0_roi_stats(preproc_stage)
    assert_stats(b0_stats, expected_stats, tol_profile=tol_profile, context=preproc_stage)
    print()


def parse_fa_with_te(fa_with_te: str) -> tuple[str, float]:
    fa_model, echo_time = fa_with_te.split("_te")
    return fa_model, float(echo_time)


fa_test_cases = [
    (*parse_fa_with_te(fa_with_te), gt_stats)
    for fa_with_te, gt_stats in ground_truth["fa_stats"].items()
]


@pytest.mark.parametrize("fa_model, echo_time, expected_stats", fa_test_cases)
def test_fa_stats(
    stats_computer: StatsComputer,
    fa_model: DiffusionModelType,
    echo_time: float,
    expected_stats: StatsDict,
    tol_profile: ToleranceProfile,
):
    print("E2E TEST: D5 COMPLEX DATA")
    fa_stats = stats_computer.compute_fa_roi_stats(fa_model, echo_time)
    assert_stats(fa_stats, expected_stats, tol_profile=tol_profile, context=fa_model)
    print()
