from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel

from pyseislab.acquisition.cmp_acquisition import (
    CMPAcquisition,
)

from pyseislab.synthetic.cmp import (
    synthetic_cmp_from_earth_model,
)

from pyseislab.synthetic.trace import (
    synthetic_trace_from_earth_model,
)


def test_synthetic_cmp_from_earth_model():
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

    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[
            0,
            250,
            500,
            750,
            1000,
        ]
    )

    gather = acquisition.create_gather()

    frequency = 25.0
    dt = 0.002
    duration = 2.0

    times, offsets, traces = (
        synthetic_cmp_from_earth_model(
            earth_model=model,
            cmp_gather=gather,
            frequency=frequency,
            dt=dt,
            duration=duration
        )
    )

    assert len(offsets) == 5
    assert len(traces) == 5
    assert len(times) == 1001

    for trace in traces:
        assert len(trace) == 1001

    for pair, calculated_trace in zip(
        gather.pairs,
        traces
    ):
        expected_times, expected_trace = (
            synthetic_trace_from_earth_model(
                earth_model=model,
                offset=pair.offset,
                x=gather.midpoint,
                frequency=frequency,
                dt=dt,
                duration=duration
            )
        )

        assert len(expected_times) == len(times)

        for calculated, expected in zip(
            calculated_trace,
            expected_trace
        ):
            assert abs(
                calculated - expected
            ) < 1e-12