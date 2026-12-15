"""Unit tests for the pure helpers behind run_eddy's setup section."""

from designer2.pipeline.steps import _eddy_options


def test_eddy_options_without_seed():
    assert _eddy_options(False) == "--cnr_maps --repol --data_is_shelled"


def test_eddy_options_with_seed_appends_initrand():
    assert _eddy_options(True) == "--cnr_maps --repol --data_is_shelled --initrand"
