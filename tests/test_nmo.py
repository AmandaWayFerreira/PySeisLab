import pytest


from pyseislab.processing.nmo import (
    hyperbolic_moveout_time, nmo_input_time,
    linear_interpolate_trace,
    nmo_correct_trace,
    nmo_correct_cmp,
)


def test_hyperbolic_moveout_at_zero_offset():

    time = hyperbolic_moveout_time(
        t0=0.5,
        offset=0.0,
        velocity=2000.0,
    )

    assert time == pytest.approx(0.5)

def test_hyperbolic_moveout_nonzero_offset():

    time = hyperbolic_moveout_time(
        t0=1.0,
        offset=1500.0,
        velocity=2000.0,
    )

    expected = 1.25

    assert time == pytest.approx(expected)

def test_hyperbolic_moveout_is_symmetric():

    positive = hyperbolic_moveout_time(
        t0=1.0,
        offset=1000.0,
        velocity=2000.0,
    )

    negative = hyperbolic_moveout_time(
        t0=1.0,
        offset=-1000.0,
        velocity=2000.0,
    )

    assert positive == pytest.approx(negative)


def test_hyperbolic_moveout_rejects_negative_t0():

    with pytest.raises(ValueError):
        hyperbolic_moveout_time(
            t0=-1.0,
            offset=1000.0,
            velocity=2000.0,
        )


def test_hyperbolic_moveout_rejects_zero_velocity():

    with pytest.raises(ValueError):
        hyperbolic_moveout_time(
            t0=1.0,
            offset=1000.0,
            velocity=0.0,
        )


def test_hyperbolic_moveout_rejects_negative_velocity():

    with pytest.raises(ValueError):
        hyperbolic_moveout_time(
            t0=1.0,
            offset=1000.0,
            velocity=-2000.0,
        )

def test_nmo_input_time():

    time = nmo_input_time(
        t0=1.0,
        offset=1500.0,
        velocity=2000.0,
    )

    assert time == pytest.approx(1.25)

def test_linear_interpolate_trace_halfway():

    trace = [
        0.0,
        2.0,
        4.0,
    ]

    amplitude = linear_interpolate_trace(
        trace=trace,
        time=0.003,
        dt=0.002,
    )

    assert amplitude == pytest.approx(3.0)

def test_linear_interpolate_trace_exact_sample():

    trace = [
        0.0,
        2.0,
        4.0,
    ]

    amplitude = linear_interpolate_trace(
        trace=trace,
        time=0.002,
        dt=0.002,
    )

    assert amplitude == pytest.approx(2.0)


def test_linear_interpolate_trace_rejects_negative_time():

    trace = [
        0.0,
        2.0,
        4.0,
    ]

    with pytest.raises(ValueError):
        linear_interpolate_trace(
            trace=trace,
            time=-0.001,
            dt=0.002,
        )


def test_linear_interpolate_trace_rejects_time_outside_trace():

    trace = [
        0.0,
        2.0,
        4.0,
    ]

    with pytest.raises(ValueError):
        linear_interpolate_trace(
            trace=trace,
            time=0.006,
            dt=0.002,
        )

def test_nmo_correct_trace_zero_offset():

    trace = [
        0.0,
        1.0,
        3.0,
        1.0,
        0.0,
    ]

    corrected = nmo_correct_trace(
        trace=trace,
        offset=0.0,
        velocity=2000.0,
        dt=0.002,
    )

    assert corrected == pytest.approx(trace)

def test_nmo_correct_trace_moves_event_to_t0():

    trace = [
        0.0,  # 0.00 s
        0.0,  # 0.25 s
        0.0,  # 0.50 s
        0.0,  # 0.75 s
        0.0,  # 1.00 s
        1.0,  # 1.25 s <- evento original
        0.0,  # 1.50 s
    ]

    corrected = nmo_correct_trace(
        trace=trace,
        offset=1500.0,
        velocity=2000.0,
        dt=0.25,
    )

    # t0 = 1.00 s corresponde ao índice 4
    assert corrected[4] == pytest.approx(1.0)

def test_nmo_correct_cmp():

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

    corrected = nmo_correct_cmp(
        traces=traces,
        offsets=offsets,
        velocity=2000.0,
        dt=0.25,
    )

    # Após NMO, os dois eventos devem aparecer
    # em t0 = 1.00 s, correspondente ao índice 4.
    assert corrected[0][4] == pytest.approx(1.0)
    assert corrected[1][4] == pytest.approx(1.0)