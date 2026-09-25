from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver


class SourceReceiverPair:
    """
    Representa um par fonte-receptor de uma aquisição sísmica.
    """

    def __init__(self, source, receiver):
        self.source = source
        self.receiver = receiver

        self.offset = receiver.x - source.x #calcula o offset entre a fonte e o receptor
        self.midpoint = (source.x + receiver.x) / 2   #calcula o ponto médio entre a fonte e o receptor.