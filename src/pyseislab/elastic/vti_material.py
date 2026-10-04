class VTIMaterial:
    """
    Material elástico com anisotropia VTI
    (Vertical Transverse Isotropy).

    Parameters
    ----------
    vp0 : float
        Velocidade vertical da onda P, em m/s.

    vs0 : float
        Velocidade vertical da onda S, em m/s.

    rho : float
        Densidade, em kg/m³.

    epsilon : float
        Parâmetro de anisotropia de Thomsen epsilon.

    delta : float
        Parâmetro de anisotropia de Thomsen delta.
    """

    def __init__(
        self,
        vp0,
        vs0,
        rho,
        epsilon,
        delta,
    ):
        if vp0 <= 0:
            raise ValueError(
                "vp0 deve ser positivo."
            )

        if vs0 <= 0:
            raise ValueError(
                "vs0 deve ser positivo."
            )

        if vp0 <= vs0:
            raise ValueError(
                "vp0 deve ser maior que vs0."
            )

        if rho <= 0:
            raise ValueError(
                "rho deve ser positivo."
            )

        self.vp0 = float(vp0)
        self.vs0 = float(vs0)
        self.rho = float(rho)

        self.epsilon = float(epsilon)
        self.delta = float(delta)

    def __repr__(self):
        return (
            "VTIMaterial("
            f"vp0={self.vp0}, "
            f"vs0={self.vs0}, "
            f"rho={self.rho}, "
            f"epsilon={self.epsilon}, "
            f"delta={self.delta}"
            ")"
        )

    @property
    def c33(self):
            """
            Coeficiente de rigidez c33.

            Para um meio VTI:

                c33 = rho * vp0²

            Returns
            -------
            float
                c33 em Pa.
            """

            return self.rho * self.vp0 ** 2   

    @property
    def c55(self):
        """
        Coeficiente de rigidez c55.

        Para um meio VTI:

            c55 = rho * vs0²

        Returns
        -------
        float
            c55 em Pa.
        """

        return self.rho * self.vs0 ** 2

    @property
    def c11(self):
        """
        Coeficiente de rigidez c11.

        Para um meio VTI:

            c11 = c33 * (1 + 2 * epsilon)

        Returns
        -------
        float
            c11 em Pa.
        """

        return self.c33 * (
            1.0 + 2.0 * self.epsilon
        )

    @property
    def c13(self):
        """
        Coeficiente de rigidez c13.

        Obtido a partir do parâmetro de Thomsen delta.

        Returns
        -------
        float
            c13 em Pa.
        """

        difference = (
            self.c33 - self.c55
        )

        radicand = (
            difference ** 2
            + 2.0
            * self.delta
            * self.c33
            * difference
        )

        if radicand < 0:
            raise ValueError(
                "Os parâmetros VTI fornecidos produzem "
                "um valor inválido para c13."
            )

        return (
            radicand ** 0.5
            - self.c55
        )