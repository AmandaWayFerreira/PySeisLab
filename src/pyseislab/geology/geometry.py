class Geometry:
    """
    Classe base para representar a geometria de uma interface geológica.
    """

    def z(self, x):
        raise NotImplementedError(
            "O método z(x) deve ser implementado pela geometria."
        )

class HorizontalGeometry(Geometry):
    """
    Representa uma interface horizontal.
    """

    def __init__(self, depth):

        if depth < 0:
            raise ValueError("A profundidade não pode ser negativa.")
        self.depth = depth

    def z(self, x):
        return self.depth

class InclinedGeometry(Geometry):
    """
    Representa uma interface geológica plana inclinada.
    """

    def __init__(self, x0, z0, slope):
        self.x0 = x0
        self.z0 = z0
        self.slope = slope

    def z(self, x):
        return self.z0 + self.slope * (x - self.x0)
