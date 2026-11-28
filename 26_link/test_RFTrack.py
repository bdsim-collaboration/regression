"""Check RF-Track input conversion and pre-existing loss markers.

Requires BDSIM Python bindings with RF-Track support, RF_Track and NumPy.
Run from the regression repository: python -m pytest -v 26_link/test_RFTrack.py

Each worker runs in a fresh process using the repository fixtures. Inspect
the particles loaded into BDSIM; returned coordinates and secondaries are
outside the scope of these four checks.
"""

from collections.abc import Callable
from pathlib import Path
from typing import Any


def bunch6d_loading() -> int:
    """Preserve input positions, momentum, arrival times and particle IDs."""
    import numpy as np
    from rftrack_link_test_helpers import (
        C_MM_PER_NS, create_tracker, loaded_particles, make_bunch6d,
    )

    with create_tracker() as tracker:
        bunch, phase = make_bunch6d()
        # Bunch6d stores slopes in mrad; BDSIM stores direction cosines.
        slopes = phase[:, [1, 3]] * 1e-3
        norm = np.sqrt(1.0 + np.sum(slopes**2, axis=1))
        directions = np.column_stack((slopes, np.ones(len(phase)))) / norm[:, None]

        tracker.TrackRFTrack(bunch)
        loaded = loaded_particles(tracker)
        assert loaded.shape == (3, 8)
        np.testing.assert_array_equal(loaded[:, 0], [0, 1, 2])
        np.testing.assert_allclose(
            loaded[:, 1:3], phase[:, [0, 2]], rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(
            loaded[:, 3:6], directions, rtol=1e-12, atol=1e-10,
        )
        # Convert RF-Track's mm/c to BDSIM's ns.
        np.testing.assert_allclose(
            loaded[:, 6], phase[:, 4] / C_MM_PER_NS, rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(
            loaded[:, 7], phase[:, 5], rtol=1e-12, atol=1e-10,
        )

    return 0


def bunch6dt_loading() -> int:
    """Project particles to a common plane using their input creation times."""
    import numpy as np
    from rftrack_link_test_helpers import (
        C_MM_PER_NS, create_tracker, loaded_particles, make_bunch6dt,
    )

    with create_tracker() as tracker:
        bunch = make_bunch6dt()
        # Snapshot the input: tracking may update both coordinates and bunch.t.
        phase = np.array(
            bunch.get_phase_space("%X %Px %Y %Py %Z %Pz %t0 %m", "all"), copy=True,
        )
        input_time = float(bunch.t)
        dz = np.max(phase[:, 4]) - phase[:, 4]
        momenta = phase[:, [1, 3, 5]]
        momentum = np.linalg.norm(momenta, axis=1)
        energy = np.sqrt(momentum**2 + phase[:, 7]**2)
        positions = phase[:, [0, 2]] + dz[:, None] * momenta[:, :2] / momenta[:, 2:3]
        # Start at max(input_time, t0), then add the drift time dz*E/Pz.
        times = (np.maximum(input_time, phase[:, 6]) + dz*energy/momenta[:, 2])

        tracker.TrackRFTrack(bunch)
        loaded = loaded_particles(tracker)
        assert loaded.shape == (3, 8)
        np.testing.assert_array_equal(loaded[:, 0], [0, 1, 2])
        np.testing.assert_allclose(loaded[:, 1:3], positions, rtol=1e-12, atol=1e-10)
        np.testing.assert_allclose(
            loaded[:, 3:6], momenta / momentum[:, None], rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(
            loaded[:, 6], times / C_MM_PER_NS, rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(loaded[:, 7], momentum, rtol=1e-12, atol=1e-10)

    return 0


def bunch6d_lost_particles() -> int:
    """Skip an already lost particle without renumbering the surviving IDs."""
    import numpy as np
    from rftrack_link_test_helpers import (
        C_MM_PER_NS, create_tracker, loaded_particles, make_bunch6d,
    )

    with create_tracker() as tracker:
        bunch, phase = make_bunch6d()
        # Use a distinctive marker to detect an accidental overwrite.
        lost_s = 0.037
        # RF-Track uses S_lost = NaN for active particles.
        # Set a finite loss marker to test exclusion and marker preservation.
        bunch.get_particle(1).S_lost = lost_s
        survivors = np.array([0, 2])
        phase = phase[survivors]
        slopes = phase[:, [1, 3]] * 1e-3
        norm = np.sqrt(1.0 + np.sum(slopes**2, axis=1))
        directions = np.column_stack((slopes, np.ones(len(phase)))) / norm[:, None]

        tracker.TrackRFTrack(bunch)
        loaded = loaded_particles(tracker)
        assert loaded.shape == (2, 8)
        np.testing.assert_array_equal(loaded[:, 0], survivors)
        np.testing.assert_allclose(
            loaded[:, 1:3], phase[:, [0, 2]], rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(
            loaded[:, 3:6], directions, rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(
            loaded[:, 6], phase[:, 4] / C_MM_PER_NS, rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(
            loaded[:, 7], phase[:, 5], rtol=1e-12, atol=1e-10,
        )
        assert bunch.get_particle(1).S_lost == lost_s

    return 0


def bunch6dt_lost_particles() -> int:
    """Exclude a lost downstream particle when choosing the injection plane."""
    import numpy as np
    from rftrack_link_test_helpers import (
        C_MM_PER_NS, create_tracker, loaded_particles, make_bunch6dt,
    )

    with create_tracker() as tracker:
        bunch = make_bunch6dt(lost_downstream=True)
        lost_time = 5.0
        # RF-Track uses t_lost = NaN for active particles.
        # Set a finite loss marker to test exclusion and marker preservation.
        bunch.get_particle(1).t_lost = lost_time
        survivors = np.array([0, 2])
        phase = np.array(
            bunch.get_phase_space("%X %Px %Y %Py %Z %Pz %t0 %m", "all"), copy=True,
        )[survivors]
        input_time = float(bunch.t)
        # The lost particle at Z = 50 mm and index 1 must not set the injection plane.
        z_max = np.max(phase[:, 4])
        assert z_max == 2.0
        # Verify the Zmax calculation indirectly through the injected transverse coordinates and arrival times.
        dz = z_max - phase[:, 4]
        momenta = phase[:, [1, 3, 5]]
        momentum = np.linalg.norm(momenta, axis=1)
        energy = np.sqrt(momentum**2 + phase[:, 7]**2)
        positions = phase[:, [0, 2]] + dz[:, None] * momenta[:, :2] / momenta[:, 2:3]
        times = (np.maximum(input_time, phase[:, 6]) + dz*energy/momenta[:, 2])

        tracker.TrackRFTrack(bunch)
        loaded = loaded_particles(tracker)
        assert loaded.shape == (2, 8)
        np.testing.assert_array_equal(loaded[:, 0], survivors)
        np.testing.assert_allclose(loaded[:, 1:3], positions, rtol=1e-12, atol=1e-10)
        np.testing.assert_allclose(
            loaded[:, 3:6], momenta / momentum[:, None], rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(
            loaded[:, 6], times / C_MM_PER_NS, rtol=1e-12, atol=1e-10,
        )
        np.testing.assert_allclose(loaded[:, 7], momentum, rtol=1e-12, atol=1e-10)
        assert bunch.get_particle(1).t_lost == lost_time

    return 0


def test_bunch6d_loading(
    testdata_store: Any,
    make_bdsim_test_code: Callable[..., str],
    run_bdsim_test_code_as_subprocess: Callable[[str], str],
) -> None:
    code = make_bdsim_test_code(
        bunch6d_loading, dir=str(Path(__file__).resolve().parent),
    )
    run_bdsim_test_code_as_subprocess(code)
    testdata_store.new_test_entry("26_link/rftrack_bunch6d_loading", __file__, -1, -1)


def test_bunch6dt_loading(
    testdata_store: Any,
    make_bdsim_test_code: Callable[..., str],
    run_bdsim_test_code_as_subprocess: Callable[[str], str],
) -> None:
    code = make_bdsim_test_code(
        bunch6dt_loading, dir=str(Path(__file__).resolve().parent),
    )
    run_bdsim_test_code_as_subprocess(code)
    testdata_store.new_test_entry("26_link/rftrack_bunch6dt_loading", __file__, -1, -1)


def test_bunch6d_lost_particles(
    testdata_store: Any,
    make_bdsim_test_code: Callable[..., str],
    run_bdsim_test_code_as_subprocess: Callable[[str], str],
) -> None:
    code = make_bdsim_test_code(
        bunch6d_lost_particles, dir=str(Path(__file__).resolve().parent),
    )
    run_bdsim_test_code_as_subprocess(code)
    testdata_store.new_test_entry(
        "26_link/rftrack_bunch6d_lost_particles", __file__, -1, -1,
    )


def test_bunch6dt_lost_particles(
    testdata_store: Any,
    make_bdsim_test_code: Callable[..., str],
    run_bdsim_test_code_as_subprocess: Callable[[str], str],
) -> None:
    code = make_bdsim_test_code(
        bunch6dt_lost_particles, dir=str(Path(__file__).resolve().parent),
    )
    run_bdsim_test_code_as_subprocess(code)
    testdata_store.new_test_entry(
        "26_link/rftrack_bunch6dt_lost_particles", __file__, -1, -1,
    )
