import pytest

from pyseislab.acquisition.cmp_acquisition import CMPAcquisition
from pyseislab.acquisition.cmp import CMPGather


def test_cmp_acquisition_creation():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[500, 1000, 1500, 2000]
    )

    assert acquisition.midpoint == 1000
    assert acquisition.offsets == [500, 1000, 1500, 2000]


def test_cmp_acquisition_create_pair():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[500, 1000, 1500, 2000]
    )

    pair = acquisition.create_pair(500)

    assert pair.source.x == 750
    assert pair.receiver.x == 1250

    assert pair.source.z == 0
    assert pair.receiver.z == 0

    assert pair.midpoint == 1000
    assert pair.offset == 500


def test_cmp_acquisition_create_pairs():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[500, 1000, 1500, 2000]
    )

    pairs = acquisition.create_pairs()

    assert len(pairs) == 4

    assert [pair.source.x for pair in pairs] == [
        750, 500, 250, 0
    ]

    assert [pair.receiver.x for pair in pairs] == [
        1250, 1500, 1750, 2000
    ]

    assert [pair.offset for pair in pairs] == [
        500, 1000, 1500, 2000
    ]

    assert [pair.midpoint for pair in pairs] == [
        1000, 1000, 1000, 1000
    ]


def test_cmp_acquisition_create_gather():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[500, 1000, 1500, 2000]
    )

    gather = acquisition.create_gather()

    assert isinstance(gather, CMPGather)
    assert gather.midpoint == 1000
    assert gather.offsets() == [500, 1000, 1500, 2000]
    assert len(gather.pairs) == 4

def test_cmp_acquisition_rejects_empty_offsets():
    with pytest.raises(ValueError):
        CMPAcquisition(
            midpoint=1000,
            offsets=[]
        )

# garantir que aquisição funcione com zero offset

def test_cmp_acquisition_zero_offset():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[0]
    )

    pair = acquisition.create_pairs()[0]

    assert pair.source.x == 1000
    assert pair.receiver.x == 1000
    assert pair.midpoint == 1000
    assert pair.offset == 0

def test_cmp_acquisition_negative_offset():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[-500]
    )

    pair = acquisition.create_pairs()[0]

    assert pair.source.x == 1250
    assert pair.receiver.x == 750
    assert pair.midpoint == 1000
    assert pair.offset == -500              #aquisição preparada para lidar com os tres casos de offset: positivo, negativo e zero. O offset negativo é interpretado como a fonte à direita do ponto médio e o receptor à esquerda. 


def test_cmp_acquisition_rejects_non_numeric_offset():
    with pytest.raises(TypeError):
        CMPAcquisition(
            midpoint=1000,
            offsets=[500, "1000", 1500]
        )

def test_cmp_acquisition_rejects_non_numeric_midpoint():
    with pytest.raises(TypeError):
        CMPAcquisition(
            midpoint="1000",
            offsets=[500, 1000, 1500]
        )

def test_cmp_acquisition_allows_negative_midpoint():
    acquisition = CMPAcquisition(
        midpoint=-1000,
        offsets=[500]
    )

    pair = acquisition.create_pairs()[0]

    assert acquisition.midpoint == -1000
    assert pair.source.x == -1250
    assert pair.receiver.x == -750
    assert pair.midpoint == -1000
    assert pair.offset == 500