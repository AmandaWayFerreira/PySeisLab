from pyseislab.synthetic.trace import (
    single_ricker_event_trace,
    multiple_ricker_events_trace,
)

from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel

from pyseislab.synthetic.trace import (
    single_ricker_event_trace,
    multiple_ricker_events_trace,
    synthetic_trace_from_earth_model,
)

from pyseislab.raytracing.layered import (
    internal_reflection_times_from_earth_model,
)

from pyseislab.synthetic.reflectivity import (
    reflection_coefficients_from_earth_model,
)


def test_single_ricker_event_trace_peaks_at_reflection_time():
    reflection_time = 0.8
    event_amplitude = 0.75
    frequency = 25.0
    dt = 0.002
    duration = 2.0

    times, amplitudes = single_ricker_event_trace(
        reflection_time=reflection_time,
        amplitude=event_amplitude,
        frequency=frequency,
        dt=dt,
        duration=duration
    )

    assert len(times) == 1001
    assert len(amplitudes) == 1001

    reflection_index = int(
        round(reflection_time / dt)
    )

    assert abs(
        times[reflection_index]
        - reflection_time
    ) < 1e-12

    assert abs(
        amplitudes[reflection_index]
        - event_amplitude
    ) < 1e-12

def test_multiple_ricker_events_trace_is_sum_of_events():
    reflection_times = [
        0.6,
        1.2,
    ]

    event_amplitudes = [
        0.5,
        -0.3,
    ]

    frequency = 25.0
    dt = 0.002
    duration = 2.0

    times, combined_trace = (
        multiple_ricker_events_trace(
            reflection_times=reflection_times,
            amplitudes=event_amplitudes,
            frequency=frequency,
            dt=dt,
            duration=duration
        )
    )

    times1, trace1 = single_ricker_event_trace(
        reflection_time=reflection_times[0],
        amplitude=event_amplitudes[0],
        frequency=frequency,
        dt=dt,
        duration=duration
    )

    times2, trace2 = single_ricker_event_trace(
        reflection_time=reflection_times[1],
        amplitude=event_amplitudes[1],
        frequency=frequency,
        dt=dt,
        duration=duration
    )

    assert len(times) == 1001
    assert len(combined_trace) == 1001

    for combined, amplitude1, amplitude2 in zip(
        combined_trace,
        trace1,
        trace2
    ):
        expected = amplitude1 + amplitude2

        assert abs(
            combined - expected
        ) < 1e-12

def test_synthetic_trace_from_earth_model():
    surface = Interface(
        "Surface",
        0,
        2000,
        HorizontalGeometry(0)
    )

    interface1 = Interface(
        "Interface 1",
        0,
        2000,
        HorizontalGeometry(500)
    )

    interface2 = Interface(
        "Interface 2",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    bottom = Interface(
        "Bottom",
        0,
        2000,
        HorizontalGeometry(1500)
    )

    material1 = Material(
        2000,
        1000,
        2200
    )

    material2 = Material(
        2500,
        1250,
        2300
    )

    material3 = Material(
        3000,
        1500,
        2400
    )

    model = EarthModel([
        Layer(
            "Layer 1",
            surface,
            interface1,
            material1
        ),
        Layer(
            "Layer 2",
            interface1,
            interface2,
            material2
        ),
        Layer(
            "Layer 3",
            interface2,
            bottom,
            material3
        ),
    ])

    offset = 1000
    x = 1000
    frequency = 25.0
    dt = 0.002
    duration = 2.0

    times, calculated_trace = (
        synthetic_trace_from_earth_model(
            earth_model=model,
            offset=offset,
            x=x,
            frequency=frequency,
            dt=dt,
            duration=duration
        )
    )

    reflection_times = (
        internal_reflection_times_from_earth_model(
            earth_model=model,
            offset=offset,
            x=x
        )
    )

    reflection_coefficients = (
        reflection_coefficients_from_earth_model(
            earth_model=model
        )
    )

    expected_times, expected_trace = (
        multiple_ricker_events_trace(
            reflection_times=reflection_times,
            amplitudes=reflection_coefficients,
            frequency=frequency,
            dt=dt,
            duration=duration
        )
    )

    assert len(times) == 1001
    assert len(calculated_trace) == 1001

    for (
        calculated_time,
        expected_time,
        calculated_amplitude,
        expected_amplitude
    ) in zip(
        times,
        expected_times,
        calculated_trace,
        expected_trace
    ):
        assert abs(
            calculated_time - expected_time
        ) < 1e-12

        assert abs(
            calculated_amplitude - expected_amplitude
        ) < 1e-12