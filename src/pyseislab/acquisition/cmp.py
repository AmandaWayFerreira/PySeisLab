class CMPGather:
    """
    Representa um conjunto de pares fonte-receptor
    associados a um mesmo common midpoint (CMP).
    """

    def __init__(self, pairs):

        if len(pairs) == 0:
            raise ValueError(
                "O CMP gather deve conter pelo menos um par fonte-receptor."
            )

        midpoint = pairs[0].midpoint

        for pair in pairs[1:]:
            if pair.midpoint != midpoint:
                raise ValueError(
                    "Todos os pares devem possuir o mesmo midpoint."
                )

        self.pairs = pairs
        self.midpoint = midpoint 

    def offsets(self):
        return [pair.offset for pair in self.pairs]

    def sorted_pairs(self):
        return sorted(self.pairs, key=lambda pair: abs(pair.offset))