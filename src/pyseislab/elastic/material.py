class Material:
    """
    Representa um material elástico isotrópico.
    """

    def __init__(self, vp, vs, rho):

        if vp <= 0:
            raise ValueError("Vp deve ser maior que zero.")

        if vs <= 0:
            raise ValueError("Vs deve ser maior que zero.")
        
        if vp <= vs:
            raise ValueError("Vp deve ser maior que Vs.")

        if rho <= 0:
            raise ValueError("rho deve ser maior que zero.")


        self.vp = vp
        self.vs = vs
        self.rho = rho

        # Parâmetro de Lamé: módulo de cisalhamento
        self.mu = rho * vs**2

        # Primeiro parâmetro de Lamé
        self.lambda_ = rho * vp**2 - 2 * self.mu

        # Módulo de compressibilidade
        self.bulk_modulus = self.lambda_ + (2 / 3) * self.mu

        if self.bulk_modulus <= 0:
            raise ValueError("O material não satisfaz a condição de estabilidade.")

    def __repr__(self):
        return (
            "Material isotrópico\n"
            f"Vp = {self.vp} m/s\n"
            f"Vs = {self.vs} m/s\n"
            f"rho = {self.rho} kg/m³"
        )