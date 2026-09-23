class Interface:
    """
    Representa uma interface geológica.
    """

    def __init__(self, name, xmin, xmax, geometry):

        if xmax <= xmin:
            raise ValueError("xmax deve ser maior que xmin.")
       

        self.name = name
        self.xmin = xmin
        self.xmax = xmax
        self.geometry = geometry   
    def z(self, x):

        if x < self.xmin or x > self.xmax:
            raise ValueError("x está fora do domínio da interface.")

        return self.geometry.z(x)
       

    

        