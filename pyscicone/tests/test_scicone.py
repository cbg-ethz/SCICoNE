import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pytest

from scicone import SCICoNE
from scicone.scicone import find_binary


def test_binaries_are_found():
    """The four installed executables must resolve to something runnable."""
    sci = SCICoNE()
    for binary in (sci.simulation_binary, sci.bp_binary,
                   sci.inference_binary, sci.score_binary):
        assert binary is not None
        assert os.access(binary, os.X_OK)


def test_explicit_binary_path_is_not_silently_overridden():
    """An explicit path is used as given, rather than falling back to $PATH."""
    assert find_binary("inference", binary_path="/nonexistent-scicone-bin") is None
    with pytest.raises(RuntimeError, match="Could not find the SCICoNE executables"):
        SCICoNE(binary_path="/nonexistent-scicone-bin")


def _three_groups():
    """120 cells in three groups whose counts differ two- and three-fold."""
    rng = np.random.RandomState(0)
    centers = rng.poisson(50, size=(3, 20)) * np.array([[1], [2], [3]])
    return np.vstack([rng.poisson(c, size=(40, 20)) for c in centers]).astype(float)


def test_clustering_recovers_groups_reproducibly():
    """learn_tree clusters through PhenoGraph; that step shipped broken once (#135)."""
    sci = SCICoNE()
    data = _three_groups()
    _, sizes, first, _ = sci.condense_segmented_clusters(data, seed=7)
    _, _, second, _ = sci.condense_segmented_clusters(data, seed=7)
    assert sorted(sizes.astype(int)) == [40, 40, 40]
    assert np.array_equal(first, second)


def test_unknown_clustering_algo_is_rejected():
    with pytest.raises(ValueError, match="clustering_algo"):
        SCICoNE().condense_segmented_clusters(_three_groups(), clustering_algo="kmeans")


_SIMULATE = """
import sys
from scicone import SCICoNE
binary_path = sys.argv[2] if len(sys.argv) > 2 else None
SCICoNE(binary_path, sys.argv[1]).simulate_data(n_cells=20, n_nodes=3, n_bins=200, n_regions=5,
                                                n_reads=10000, seed=42)
"""


def _simulate_in(cwd, output_path, binary_path=None):
    """Run simulate_data in a fresh interpreter, so that a regression into an endless
    loop fails the test on the timeout instead of hanging it."""
    args = [sys.executable, "-c", _SIMULATE, str(output_path)]
    if binary_path is not None:
        args.append(str(binary_path))
    return subprocess.run(args, cwd=cwd, timeout=120, capture_output=True, text=True)


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0,
                    reason="root can write to a read-only directory")
def test_simulate_data_from_a_read_only_directory(tmp_path):
    """simulate_data used to re-run the simulation forever when the working directory
    was not writable (#135)."""
    read_only = tmp_path / "read_only"
    read_only.mkdir()
    output = tmp_path / "output"
    output.mkdir()
    read_only.chmod(0o555)
    try:
        result = _simulate_in(read_only, output)
    finally:
        read_only.chmod(0o755)
    assert result.returncode == 0, result.stderr


def test_simulate_data_with_output_on_another_filesystem(tmp_path):
    """...and when its output directory was on another filesystem, which os.rename
    cannot cross (#135)."""
    if not os.path.isdir("/dev/shm") or os.stat("/dev/shm").st_dev == os.stat(tmp_path).st_dev:
        pytest.skip("needs a second filesystem")
    output = tempfile.mkdtemp(dir="/dev/shm")
    try:
        result = _simulate_in(tmp_path, output)
    finally:
        shutil.rmtree(output, ignore_errors=True)
    assert result.returncode == 0, result.stderr


def test_simulate_data_reports_a_failed_simulation(tmp_path):
    """A failed simulation must raise, not be re-run forever with the same seed."""
    sci = SCICoNE()
    binaries = tmp_path / "bin"
    binaries.mkdir()
    for name, path in (("inference", sci.inference_binary), ("breakpoint_detection", sci.bp_binary),
                       ("score", sci.score_binary)):
        (binaries / f"scicone-{name}").symlink_to(path)
    failing = binaries / "scicone-simulation"
    failing.write_text("#!/bin/sh\nexit 1\n")
    failing.chmod(0o755)

    result = _simulate_in(tmp_path, tmp_path, binary_path=binaries)
    assert result.returncode != 0
    assert "The simulation failed (exit code 1)" in result.stderr
