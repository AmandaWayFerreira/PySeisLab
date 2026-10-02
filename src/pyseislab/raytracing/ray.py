import math


class Ray:
    """
    Representa o caminho geométrico de um raio sísmico
    no plano x-z.
    """

    def __init__(self, points):
        if len(points) < 2:
            raise ValueError(
                "Um raio deve possuir pelo menos dois pontos."
            )

        self.points = points

    @property
    def length(self):
        """
        Calcula o comprimento geométrico total do raio.
        """

        total_length = 0.0

        for start, end in zip(
            self.points[:-1],
            self.points[1:]
        ):
            x1, z1 = start
            x2, z2 = end

            segment_length = math.sqrt(
                (x2 - x1) ** 2 +
                (z2 - z1) ** 2
            )

            total_length += segment_length

        return total_length

    def travel_time(self, velocity):
        """
        Calcula o tempo de trânsito do raio em um meio
        homogêneo com velocidade constante.
        """

        if velocity <= 0:
            raise ValueError(
                "A velocidade deve ser maior que zero."
            )

        return self.length / velocity
