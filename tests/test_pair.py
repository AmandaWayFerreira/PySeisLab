from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.acquisition.pair import SourceReceiverPair


def test_source_receiver_pair_creation():
    source = Source(-500, 0)
    receiver = Receiver(500, 0)

    pair = SourceReceiverPair(source, receiver)

    assert pair.source is source
    assert pair.receiver is receiver

def test_pair_offset():
    source = Source(-500, 0)
    receiver = Receiver(500, 0)

    pair = SourceReceiverPair(source, receiver)

    assert pair.offset == 1000

def test_pair_negative_offset():
    source = Source(500, 0)
    receiver = Receiver(-500, 0)

    pair = SourceReceiverPair(source, receiver)

    assert pair.offset == -1000

def test_pair_midpoint():
    source = Source(-500, 0)
    receiver = Receiver(500, 0)

    pair = SourceReceiverPair(source, receiver)

    assert pair.midpoint == 0

def test_pair_midpoint_away_from_origin():
    source = Source(500, 0)
    receiver = Receiver(1500, 0)

    pair = SourceReceiverPair(source, receiver)

    assert pair.midpoint == 1000
    assert pair.offset == 1000