import pytest

import configurations as cfg


def test_average_is_statistical_and_keeps_totals():
    fe = cfg.build_configuration(26)
    assert fe[(3, 2, 3)] == pytest.approx(2.4)
    assert fe[(3, 2, 5)] == pytest.approx(3.6)
    for z in (13, 26, 58, 64, 92, 118):
        for mode in cfg.OCCUPATION_MODES:
            assert cfg.electron_count(cfg.build_configuration(z, mode=mode)) == pytest.approx(z, abs=1e-9)


def test_jj_lowest_reproduces_first_version():
    al = cfg.build_configuration(13, mode="jj-lowest")
    assert al[(3, 1, 1)] == 1 and (3, 1, 3) not in al


def test_ion_follows_mendeleev_order():
    fe2 = cfg.build_configuration(26, charge=2)
    assert (4, 0, 1) not in fe2                    # 4s leaves before 3d
    assert cfg.electron_count(fe2) == pytest.approx(24)


def test_custom_and_explicit_configurations():
    assert cfg.build_configuration(26, config="[Ar] 3d5 4s1")[(4, 0, 1)] == 1
    h_like = cfg.build_configuration(26, config="1s1/2=1 2p3/2=0")
    assert h_like == {(1, 0, 1): 1.0, (2, 1, 3): 0.0}
    cr = cfg.build_configuration(26, overrides="3d3/2=4 3d5/2=2")
    assert (cr[(3, 2, 3)], cr[(3, 2, 5)]) == (4, 2)


@pytest.mark.parametrize("kwargs", [
    dict(z=2, config="1s3"), dict(z=10, config="1p2"), dict(z=2, config="1s1/2=3"),
    dict(z=2, config="2s3/2=1"), dict(z=2, config="1s2 2s2"), dict(z=2, charge=2),
    dict(z=8, charge=-1), dict(z=8, config="1s2 xx"), dict(z=8, charge=1, config="1s2"),
    dict(z=8, config="1s1/2=2 2s2"),
])
def test_impossible_input_is_rejected(kwargs):
    with pytest.raises(ValueError):
        cfg.build_configuration(**kwargs)


def test_hole_creation_borrows_from_partner():
    al = cfg.build_configuration(13)
    hole, note = cfg.remove_electron(al, (3, 1, 1))
    assert hole[(3, 1, 1)] == 0 and hole[(3, 1, 3)] == 0
    assert cfg.electron_count(hole) == pytest.approx(12) and note
    with pytest.raises(ValueError):
        cfg.remove_electron(al, (4, 0, 1))
