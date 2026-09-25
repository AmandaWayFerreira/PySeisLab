class Receiver:
    """
    Representa um receptor sísmico no plano x-z.
    """

    def __init__(self, x, z):

        if z < 0:
            raise ValueError(
                "A profundidade do receptor não pode ser negativa."
            )

        self.x = x
        self.z = z