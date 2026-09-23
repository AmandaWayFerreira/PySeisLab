class EarthModel:
    """
    Representa um modelo geológico formado por um conjunto de camadas.
    """

    def __init__(self, layers):
        
        if len(layers) == 0:
            raise ValueError("O modelo geológico deve conter pelo menos uma camada.")   

        

        for i in range(len(layers) - 1):
            if layers[i].bottom is not layers[i + 1].top:
                raise ValueError(
                    "Camadas consecutivas devem compartilhar a mesma interface."
        )

        self.layers = layers

        self.xmin = max(layer.xmin for layer in layers)
        self.xmax = min(layer.xmax for layer in layers)

        if self.xmax <= self.xmin:
            raise ValueError(
                "As camadas não possuem um domínio horizontal em comum."
             )

    def find_layer(self, x, z):

        for layer in self.layers:
            if layer.contains(x, z):
                return layer

        return None

    def material_at(self, x, z):

        layer = self.find_layer(x, z)

        if layer is None:
            return None

        return layer.material