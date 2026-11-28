import math

import pytest

import audiodetune

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.5] * 400


def _d():
    return audiodetune.Detune(48000, [-10.0, 0.0, 10.0], [0.0, 0.0, 0.0])

CASES = [
    ("ratio", lambda: abs(_d().ratio(1) - 1.0) < 1e-9),
    ("ratio_up", lambda: _d().ratio(2) > 1.0),
    ("process_len", lambda: len(_d().process(S)) == 400),
    ("identity", lambda: all(abs(a - b) < 1e-9 for a, b in zip(audiodetune.Detune(48000, [0.0], [0.0]).process(S), S))),
    ("bounded", lambda: all(abs(v) <= 2.0 for v in _d().process(S))),
    ("bad_cents", lambda: _raises(lambda: audiodetune.Detune(48000, [1e9], [0.0]))),
    ("bad_len", lambda: _raises(lambda: audiodetune.Detune(48000, [0.0], []))),
    ("bad_rate", lambda: _raises(lambda: audiodetune.Detune(0, [0.0], [0.0]))),
    ("type", lambda: isinstance(_d().process(S), list)),
    ("det", lambda: _d().process(S) == _d().process(S)),
    ("nan", lambda: _raises(lambda: _d().process([float('nan')]))),
    ("no_mut", lambda: _d().process(list(S)) is not None),
    ("ratio_type", lambda: isinstance(_d().ratio(0), float)),
    ("float", lambda: isinstance(_d().process(S)[0], float)),
    ("cents_range", lambda: _d().ratio(0) < 1.0),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
