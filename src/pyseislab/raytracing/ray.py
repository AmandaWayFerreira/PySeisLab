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

    @property
    def segments(self):
        """
        Retorna os segmentos que formam o raio.

        Cada segmento é representado por um par
        (ponto_inicial, ponto_final).
        """

        return list(
            zip(
                self.points[:-1],
                self.points[1:]
            )
        )

    @property
    def segment_lengths(self):
        """
        Retorna o comprimento de cada segmento do raio.

        Returns
        -------
        list of float
            Comprimentos dos segmentos na mesma ordem
            definida por self.segments.
        """

        lengths = []

        for start, end in self.segments:
            x1, z1 = start
            x2, z2 = end

            length = math.sqrt(
                (x2 - x1) ** 2
                + (z2 - z1) ** 2
            )

            lengths.append(length)

        return lengths
    

   