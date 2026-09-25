import pytest

from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.acquisition.pair import SourceReceiverPair
from pyseislab.acquisition.cmp import CMPGather

#testando difentes tipos de offsets para o mesmo ponto médio
def test_cmp_gather_creation():
    source1 = Source(-250, 0)
    receiver1 = Receiver(250, 0)

    source2 = Source(-500, 0)
    receiver2 = Receiver(500, 0)

    pair1 = SourceReceiverPair(source1, receiver1)
    pair2 = SourceReceiverPair(source2, receiver2)

    cmp = CMPGather([pair1, pair2])

    assert len(cmp.pairs) == 2
    assert cmp.pairs[0] is pair1
    assert cmp.pairs[1] is pair2

def test_cmp_gather_midpoint():
    source1 = Source(-250, 0)
    receiver1 = Receiver(250, 0)

    source2 = Source(-500, 0)
    receiver2 = Receiver(500, 0)

    pair1 = SourceReceiverPair(source1, receiver1)
    pair2 = SourceReceiverPair(source2, receiver2)

    cmp = CMPGather([pair1, pair2])

    assert cmp.midpoint == 0

# não misturar dois midpoints diferentes em um mesmo CMPGather
def test_cmp_gather_rejects_different_midpoints():
    source1 = Source(-500, 0)
    receiver1 = Receiver(500, 0)

    source2 = Source(500, 0)
    receiver2 = Receiver(1500, 0)

    pair1 = SourceReceiverPair(source1, receiver1)
    pair2 = SourceReceiverPair(source2, receiver2)

    with pytest.raises(ValueError):
        CMPGather([pair1, pair2])

def test_cmp_gather_rejects_empty_pairs():
    with pytest.raises(ValueError):
        CMPGather([])

#teste para offsets diferentes em um mesmo CMPGather
def test_cmp_gather_offsets():
    source1 = Source(-250, 0)
    receiver1 = Receiver(250, 0)

    source2 = Source(-500, 0)
    receiver2 = Receiver(500, 0)

    source3 = Source(-750, 0)
    receiver3 = Receiver(750, 0)

    pair1 = SourceReceiverPair(source1, receiver1)
    pair2 = SourceReceiverPair(source2, receiver2)
    pair3 = SourceReceiverPair(source3, receiver3)

    cmp = CMPGather([pair1, pair2, pair3])

    assert cmp.offsets() == [500, 1000, 1500]


def test_cmp_gather_sorted_pairs():
    source1 = Source(-750, 0)
    receiver1 = Receiver(750, 0)

    source2 = Source(-250, 0)
    receiver2 = Receiver(250, 0)

    source3 = Source(-500, 0)
    receiver3 = Receiver(500, 0)

    pair1 = SourceReceiverPair(source1, receiver1)  # offset = 1500
    pair2 = SourceReceiverPair(source2, receiver2)  # offset = 500
    pair3 = SourceReceiverPair(source3, receiver3)  # offset = 1000

    cmp = CMPGather([pair1, pair2, pair3])

    sorted_pairs = cmp.sorted_pairs()

    assert [pair.offset for pair in sorted_pairs] == [500, 1000, 1500]


def test_cmp_gather_sorted_pairs_with_negative_offsets():
    source1 = Source(750, 0)
    receiver1 = Receiver(-750, 0)    # offset = -1500

    source2 = Source(-250, 0)
    receiver2 = Receiver(250, 0)     # offset = 500

    source3 = Source(500, 0)
    receiver3 = Receiver(-500, 0)    # offset = -1000

    pair1 = SourceReceiverPair(source1, receiver1)
    pair2 = SourceReceiverPair(source2, receiver2)
    pair3 = SourceReceiverPair(source3, receiver3)

    cmp = CMPGather([pair1, pair2, pair3])

    sorted_pairs = cmp.sorted_pairs()

    assert [pair.offset for pair in sorted_pairs] == [500, -1000, -1500]