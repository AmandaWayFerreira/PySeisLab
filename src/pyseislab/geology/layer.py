class Layer:
    """
    Representa uma camada geológica delimitada por duas interfaces.
    """

    def __init__(self, name, top, bottom, material):
        self.name = name
        self.top = top
        self.bottom = bottom
        self.material = material
        self.xmin = max(top.xmin, bottom.xmin)
        self.xmax = min(top.xmax, bottom.xmax)

        if self.xmax <= self.xmin:
            raise ValueError(
                "As interfaces não possuem um domínio horizontal em comum."

        )           
        if self.thickness(self.xmin) <= 0:
            raise ValueError(
                "A interface inferior deve estar abaixo da interface superior."
            )
        if self.thickness(self.xmax) <= 0:
            raise ValueError(
                "A interface inferior deve estar abaixo da interface superior."
        )

    def thickness(self, x):
        return self.bottom.z(x) - self.top.z(x)

    def contains(self, x, z):
        return (
                self.xmin <= x <= self.xmax
                and self.top.z(x) <= z < self.bottom.z(x)
            )