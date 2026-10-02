import math


def find_horizontal_reflection_point(
    source,
    receiver,
    depth,
    num_samples=1001
):
    """
    Encontra numericamente o ponto de reflexão em um
    refletor horizontal para um meio homogêneo isotrópico.

    O ponto escolhido é aquele que minimiza o comprimento
    total do caminho fonte-refletor-receptor.
    """

    if depth < 0:
        raise ValueError(
            "A profundidade do refletor não pode ser negativa."
        )

    if num_samples < 2:
        raise ValueError(
            "num_samples deve ser pelo menos 2."
        )

    xmin = min(source.x, receiver.x)
    xmax = max(source.x, receiver.x)

    best_x = None
    best_length = float("inf")

    for i in range(num_samples):
        fraction = i / (num_samples - 1)

        x = xmin + fraction * (xmax - xmin)

        source_distance = math.sqrt(
            (x - source.x) ** 2 +
            (depth - source.z) ** 2
        )

        receiver_distance = math.sqrt(
            (receiver.x - x) ** 2 +
            (receiver.z - depth) ** 2
        )

        total_length = (
            source_distance +
            receiver_distance
        )

        if total_length < best_length:
            best_length = total_length
            best_x = x

    return best_x, depth

def find_horizontal_reflection_point_golden(
    source,
    receiver,
    depth,
    tolerance=1e-8
):
    """
    Encontra o ponto de reflexão em um refletor horizontal
    usando busca da seção áurea.

    O método minimiza o comprimento total do caminho
    fonte-refletor-receptor.
    """

    if depth < 0:
        raise ValueError(
            "A profundidade do refletor não pode ser negativa."
        )

    if tolerance <= 0:
        raise ValueError(
            "A tolerância deve ser maior que zero."
        )

    def path_length(x):
        source_distance = math.sqrt(
            (x - source.x) ** 2
            + (depth - source.z) ** 2
        )

        receiver_distance = math.sqrt(
            (receiver.x - x) ** 2
            + (receiver.z - depth) ** 2
        )

        return source_distance + receiver_distance

    a = min(source.x, receiver.x)
    b = max(source.x, receiver.x)

    golden_ratio = (math.sqrt(5) - 1) / 2

    c = b - golden_ratio * (b - a)
    d = a + golden_ratio * (b - a)

    while abs(b - a) > tolerance:
        if path_length(c) < path_length(d):
            b = d
            d = c
            c = b - golden_ratio * (b - a)
        else:
            a = c
            c = d
            d = a + golden_ratio * (b - a)

    reflection_x = (a + b) / 2

    return reflection_x, depth