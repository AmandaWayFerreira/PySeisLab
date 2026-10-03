def acoustic_impedance(vp, density):
    """
    Calcula a impedância acústica de um meio.

    Parameters
    ----------
    vp : float
        Velocidade da onda P, em m/s.

    density : float
        Densidade do meio, em kg/m³.

    Returns
    -------
    float
        Impedância acústica, em kg/(m² s).
    """

    if vp <= 0:
        raise ValueError(
            "Vp deve ser maior que zero."
        )

    if density <= 0:
        raise ValueError(
            "A densidade deve ser maior que zero."
        )

    return density * vp

def normal_incidence_reflection_coefficient(
    vp1,
    density1,
    vp2,
    density2
):
    """
    Calcula o coeficiente de reflexão acústica
    para incidência normal em uma interface.

    Parameters
    ----------
    vp1 : float
        Velocidade P do meio superior, em m/s.

    density1 : float
        Densidade do meio superior, em kg/m³.

    vp2 : float
        Velocidade P do meio inferior, em m/s.

    density2 : float
        Densidade do meio inferior, em kg/m³.

    Returns
    -------
    float
        Coeficiente de reflexão acústica.
    """

    impedance1 = acoustic_impedance(
        vp=vp1,
        density=density1
    )

    impedance2 = acoustic_impedance(
        vp=vp2,
        density=density2
    )

    return (
        impedance2 - impedance1
    ) / (
        impedance2 + impedance1
    )

def reflection_coefficient_from_materials(
    material1,
    material2
):
    """
    Calcula o coeficiente de reflexão acústica
    entre dois materiais para incidência normal.

    Parameters
    ----------
    material1 : Material
        Material do meio superior.

    material2 : Material
        Material do meio inferior.

    Returns
    -------
    float
        Coeficiente de reflexão acústica.
    """

    return normal_incidence_reflection_coefficient(
        vp1=material1.vp,
        density1=material1.rho,
        vp2=material2.vp,
        density2=material2.rho
    )

def reflection_coefficients_from_earth_model(
    earth_model
):
    """
    Calcula os coeficientes de reflexão acústica
    entre camadas consecutivas de um EarthModel.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico contendo as camadas.

    Returns
    -------
    list of float
        Coeficientes de reflexão das interfaces
        internas entre camadas consecutivas.
    """

    layers = earth_model.layers

    if len(layers) < 2:
        return []

    coefficients = []

    for upper_layer, lower_layer in zip(
        layers[:-1],
        layers[1:]
    ):
        coefficient = (
            reflection_coefficient_from_materials(
                material1=upper_layer.material,
                material2=lower_layer.material
            )
        )

        coefficients.append(
            coefficient
        )

    return coefficients