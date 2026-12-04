import numpy as np

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.synthetic.vti_cmp import (
    generate_mixed_vti_cmp,
)


def test_generate_mixed_vti_cmp_shape():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    offsets = np.array([
        0.0,
        100.0,
        200.0,
        300.0,
    ])

    time_axis = np.arange(
        0.0,
        1.5,
        0.001,
    )

    cmp = generate_mixed_vti_cmp(
        offsets=offsets,
        time_axis=time_axis,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
        frequency=25.0,
    )

    assert cmp.shape == (
        len(time_axis),
        len(offsets),
    )

    assert np.all(np.isfinite(cmp))

def test_vti_cmp_reflection_peak_matches_ray_traveltime():

    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime_curve,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    offsets = np.array([
        0.0,
        100.0,
        200.0,
        300.0,
        500.0,
    ])

    dt = 0.001

    time_axis = np.arange(
        0.0,
        1.5,
        dt,
    )

    cmp = generate_mixed_vti_cmp(
        offsets=offsets,
        time_axis=time_axis,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
        frequency=25.0,
    )

    traveltimes = mixed_reflection_traveltime_curve(
        offsets=offsets,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    for j, expected_time in enumerate(traveltimes):

        # Localiza o pico positivo da wavelet
        peak_index = np.argmax(cmp[:, j])

        # Converte o indice para tempo
        peak_time = time_axis[peak_index]

        # Erro maximo devido a discretizacao temporal
        assert abs(peak_time - expected_time) <= dt / 2 + 1e-10

def test_generate_three_layer_vti_cmp_two_events():

    from pyseislab.synthetic.vti_cmp import (
        generate_three_layer_vti_cmp,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    offsets = np.array([0.0])

    dt = 0.001

    time_axis = np.arange(
        0.0,
        1.5,
        dt,
    )

    cmp = generate_three_layer_vti_cmp(
        offsets=offsets,
        time_axis=time_axis,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
        frequency=25.0,
    )

    assert cmp.shape == (
        len(time_axis),
        len(offsets),
    )

    # Amostras correspondentes aos tempos verticais
    index_first = np.argmin(
        np.abs(time_axis - 0.50)
    )

    index_second = np.argmin(
        np.abs(time_axis - 0.90)
    )

    # Verifica a amplitude dos dois eventos
    assert np.isclose(
        cmp[index_first, 0],
        1.0,
        atol=1e-6,
    )

    assert np.isclose(
        cmp[index_second, 0],
        0.7,
        atol=1e-6,
    )