from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.acquisition.pair import SourceReceiverPair
from pyseislab.acquisition.cmp import CMPGather



class CMPAcquisition:
    """
    Define a geometria de uma aquisição CMP.

    Parameters
    ----------
    midpoint : float
        Coordenada horizontal do CMP.

    offsets : list
        Offsets fonte-receptor utilizados na aquisição.
    """

    def __init__(self, midpoint, offsets):

        if len(offsets) == 0:
            raise ValueError(
                "A aquisição CMP deve conter pelo menos um offset."
            )

        for offset in offsets:
            if not isinstance(offset, (int, float)):
                raise TypeError(
                    "Todos os offsets devem ser valores numéricos."
                )

        if not isinstance(midpoint, (int, float)):
            raise TypeError(
                "O midpoint deve ser um valor numérico."
            )

        self.midpoint = midpoint
        self.offsets = offsets

    def create_pair(self, offset):
        source_x = self.midpoint - offset / 2
        receiver_x = self.midpoint + offset / 2

        source = Source(source_x, 0)    
        receiver = Receiver(receiver_x, 0)

        return SourceReceiverPair(source, receiver)

    def create_pairs(self):
        return [
            self.create_pair(offset)
            for offset in self.offsets
        ]

    def create_gather(self):
        pairs = self.create_pairs()
        return CMPGather(pairs)