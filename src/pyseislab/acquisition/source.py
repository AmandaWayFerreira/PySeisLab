class Source:
    """
    Representa uma fonte sísmica no plano x-z.
    """

    def __init__(self, x, z):

        if z < 0:
            raise ValueError(
                "A profundidade da fonte não pode ser negativa."
            )

        self.x = x
        self.z = z