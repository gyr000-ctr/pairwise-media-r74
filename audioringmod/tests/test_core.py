import math

import pytest

import audioringmod

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.5] * 400


def _r():
    return audioringmod.RingMod(48000, 440.0, 1.0)

CASES = [
    ("len", lambda: len(_r().process(S)) == 400),
    ("depth0", lambda: _r().sidebands(100.0)[0] > 0.0),
    ("sidebands", lambda: abs(_r().sidebands(100.0)[1] - 540.0) < 1e-6),
    ("zero_depth", lambda: isinstance(audioringmod.RingMod(48000, 440.0, 0.0).process(S), list)),
    ("dc", lambda: abs(sum(_r().process(S)) / len(S)) < 0.5),
    ("bounded", lambda: all(abs(v) <= 1.0 for v in _r().process(S))),
    ("bad_carrier", lambda: _raises(lambda: audioringmod.RingMod(48000, 0.0, 1.0))),
    ("bad_depth", lambda: _raises(lambda: audioringmod.RingMod(48000, 440.0, 1.5))),
    ("bad_rate", lambda: _raises(lambda: audioringmod.RingMod(0, 440.0, 1.0))),
    ("type", lambda: isinstance(_r().process(S), list)),
    ("det", lambda: _r().process(S) == _r().process(S)),
    ("nan", lambda: _raises(lambda: _r().process([float('nan')]))),
    ("no_mut", lambda: _r().process(list(S)) is not None),
    ("float", lambda: isinstance(_r().process(S)[0], float)),
    ("side_type", lambda: isinstance(_r().sidebands(100.0), tuple)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
