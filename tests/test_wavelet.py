from pyseislab.synthetic.wavelet import (ricker_amplitude, 
                                          ricker_wavelet,
                                          )


def test_ricker_amplitude_at_zero_is_one():
    amplitude = ricker_amplitude(
        time=0.0,
        frequency=25.0
    )

    assert abs(
        amplitude - 1.0
    ) < 1e-12

def test_ricker_amplitude_is_symmetric():
    positive_time = ricker_amplitude(
        time=0.02,
        frequency=25.0
    )

    negative_time = ricker_amplitude(
        time=-0.02,
        frequency=25.0
    )

    assert abs(
        positive_time - negative_time
    ) < 1e-12

def test_ricker_wavelet_is_centered_and_has_expected_length():
    times, amplitudes = ricker_wavelet(
        frequency=25.0,
        dt=0.002,
        duration=0.128
    )

    assert len(times) == 65
    assert len(amplitudes) == 65

    center_index = len(times) // 2

    assert abs(
        times[center_index]
    ) < 1e-12

    assert abs(
        amplitudes[center_index] - 1.0
    ) < 1e-12