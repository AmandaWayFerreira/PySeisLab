import pytest

from pyseislab.processing.semblance import (
    semblance,
    semblance_at_time_velocity,
    semblance_velocity_scan,
    semblance_panel,
    windowed_semblance_at_time_velocity,
    windowed_semblance_panel,
    pick_semblance_maximum,
)

def test_semblance_perfect_coherence():

    amplitudes = [
        1.0,
        1.0,
        1.0,
        1.0,
    ]

    value = semblance(
        amplitudes
    )

    assert value == pytest.approx(1.0)


def test_semblance_no_coherence():

    amplitudes = [
        1.0,
        -1.0,
        1.0,
        -1.0,
    ]

    value = semblance(
        amplitudes
    )

    assert value == pytest.approx(0.0)

def test_semblance_zero_amplitudes():

    amplitudes = [
        0.0,
        0.0,
        0.0,
    ]

    value = semblance(
        amplitudes
    )

    assert value == pytest.approx(0.0)

def test_semblance_rejects_empty_input():

    with pytest.raises(ValueError):
        semblance([])

def test_semblance_at_correct_time_velocity():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,  # evento em 1.00 s
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,  # evento em 1.25 s
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    value = semblance_at_time_velocity(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocity=2000.0,
        dt=0.25,
    )

    assert value == pytest.approx(1.0)

def test_semblance_decreases_for_wrong_velocity():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,  # evento em 1.00 s
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,  # evento em 1.25 s
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    correct = semblance_at_time_velocity(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocity=2000.0,
        dt=0.25,
    )

    wrong = semblance_at_time_velocity(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocity=3000.0,
        dt=0.25,
    )

    assert correct > wrong

def test_semblance_velocity_scan_finds_correct_velocity():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    velocities = [
        1500.0,
        2000.0,
        3000.0,
    ]

    values = semblance_velocity_scan(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocities=velocities,
        dt=0.25,
    )

    best_index = values.index(
        max(values)
    )

    best_velocity = velocities[
        best_index
    ]

    assert best_velocity == pytest.approx(
        2000.0
    )

def test_semblance_panel_shape():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    times = [
        0.75,
        1.00,
        1.25,
    ]

    velocities = [
        1500.0,
        2000.0,
        3000.0,
    ]

    panel = semblance_panel(
        traces=traces,
        offsets=offsets,
        times=times,
        velocities=velocities,
        dt=0.25,
    )

    assert len(panel) == 3

    assert all(
        len(row) == 3
        for row in panel
    )

def test_semblance_panel_maximum_at_correct_time_velocity():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    times = [
        0.75,
        1.00,
        1.25,
    ]

    velocities = [
        1500.0,
        2000.0,
        3000.0,
    ]

    panel = semblance_panel(
        traces=traces,
        offsets=offsets,
        times=times,
        velocities=velocities,
        dt=0.25,
    )

    maximum = max(
        max(row)
        for row in panel
    )

    correct_time_index = times.index(
        1.00
    )

    correct_velocity_index = velocities.index(
        2000.0
    )

    correct_value = panel[
        correct_time_index
    ][
        correct_velocity_index
    ]

    assert correct_value == pytest.approx(
        maximum
    )

def test_windowed_semblance_zero_window_matches_point_semblance():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    point_value = semblance_at_time_velocity(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocity=2000.0,
        dt=0.25,
    )

    windowed_value = (
        windowed_semblance_at_time_velocity(
            traces=traces,
            offsets=offsets,
            t0=1.0,
            velocity=2000.0,
            dt=0.25,
            half_window=0,
        )
    )

    assert windowed_value == pytest.approx(
        point_value
    )

def test_windowed_semblance_perfect_coherent_wavelet():

    traces = [
        [
            0.0,   # 0.00 s
            0.0,   # 0.25 s
            0.0,   # 0.50 s
            -0.5,  # 0.75 s
            1.0,   # 1.00 s
            -0.5,  # 1.25 s
            0.0,   # 1.50 s
            0.0,   # 1.75 s
        ],
        [
            0.0,   # 0.00 s
            0.0,   # 0.25 s
            0.0,   # 0.50 s
            0.0,   # 0.75 s
            -0.5,  # 1.00 s
            1.0,   # 1.25 s
            -0.5,  # 1.50 s
            0.0,   # 1.75 s
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    value = windowed_semblance_at_time_velocity(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocity=2000.0,
        dt=0.25,
        half_window=1,
    )

    assert value == pytest.approx(1.0)

def test_windowed_semblance_decreases_for_wrong_velocity():

    traces = [
        [
            0.0,   # 0.00 s
            0.0,   # 0.25 s
            0.0,   # 0.50 s
            -0.5,  # 0.75 s
            1.0,   # 1.00 s
            -0.5,  # 1.25 s
            0.0,   # 1.50 s
            0.0,   # 1.75 s
        ],
        [
            0.0,   # 0.00 s
            0.0,   # 0.25 s
            0.0,   # 0.50 s
            0.0,   # 0.75 s
            -0.5,  # 1.00 s
            1.0,   # 1.25 s
            -0.5,  # 1.50 s
            0.0,   # 1.75 s
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    correct = windowed_semblance_at_time_velocity(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocity=2000.0,
        dt=0.25,
        half_window=1,
    )

    wrong = windowed_semblance_at_time_velocity(
        traces=traces,
        offsets=offsets,
        t0=1.0,
        velocity=3000.0,
        dt=0.25,
        half_window=1,
    )

    assert correct > wrong

def test_windowed_semblance_panel_shape():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            -0.5,
            1.0,
            -0.5,
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            -0.5,
            1.0,
            -0.5,
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    times = [
        0.75,
        1.00,
        1.25,
    ]

    velocities = [
        1500.0,
        2000.0,
        3000.0,
    ]

    panel = windowed_semblance_panel(
        traces=traces,
        offsets=offsets,
        times=times,
        velocities=velocities,
        dt=0.25,
        half_window=1,
    )

    assert len(panel) == 3

    assert all(
        len(row) == 3
        for row in panel
    )

def test_windowed_semblance_panel_maximum_at_correct_time_velocity():

    traces = [
        [
            0.0,
            0.0,
            0.0,
            -0.5,
            1.0,
            -0.5,
            0.0,
            0.0,
        ],
        [
            0.0,
            0.0,
            0.0,
            0.0,
            -0.5,
            1.0,
            -0.5,
            0.0,
        ],
    ]

    offsets = [
        0.0,
        1500.0,
    ]

    times = [
        0.75,
        1.00,
        1.25,
    ]

    velocities = [
        1500.0,
        2000.0,
        3000.0,
    ]

    panel = windowed_semblance_panel(
        traces=traces,
        offsets=offsets,
        times=times,
        velocities=velocities,
        dt=0.25,
        half_window=1,
    )

    maximum = max(
        max(row)
        for row in panel
    )

    time_index = times.index(
        1.00
    )

    velocity_index = velocities.index(
        2000.0
    )

    correct_value = panel[
        time_index
    ][
        velocity_index
    ]

    assert correct_value == pytest.approx(
        maximum
    )

def test_pick_semblance_maximum():

    panel = [
        [0.1, 0.2, 0.1],
        [0.3, 0.95, 0.4],
        [0.2, 0.3, 0.2],
    ]

    times = [
        0.40,
        0.50,
        0.60,
    ]

    velocities = [
        1800.0,
        2000.0,
        2200.0,
    ]

    picked_time, picked_velocity, picked_value = (
        pick_semblance_maximum(
            panel=panel,
            times=times,
            velocities=velocities,
        )
    )

    assert picked_time == pytest.approx(0.50)

    assert picked_velocity == pytest.approx(
        2000.0
    )

    assert picked_value == pytest.approx(
        0.95
    )