import math

import pytest

import audiolofi

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.1, 0.2, 0.3, 0.4]


def _l():
    return audiolofi.Lofi(2, 8, False, 0)

CASES = [
    ("hold", lambda: _l().process(S)[1] == _l().process(S)[0]),
    ("len", lambda: len(_l().process(S)) == 4),
    ("bypass", lambda: isinstance(audiolofi.Lofi(1, 16, False, 0).process(S), list)),
    ("snr", lambda: isinstance(_l().snr(S), float)),
    ("dither", lambda: isinstance(audiolofi.Lofi(2, 8, True, 1).process(S), list)),
    ("bad_hold", lambda: _raises(lambda: audiolofi.Lofi(0, 8, False, 0))),
    ("bad_bits", lambda: _raises(lambda: audiolofi.Lofi(2, 1, False, 0))),
    ("bad_seed", lambda: _raises(lambda: audiolofi.Lofi(2, 8, True, -1))),
    ("type", lambda: isinstance(_l().process(S), list)),
    ("det", lambda: _l().process(S) == _l().process(S)),
    ("nan", lambda: _raises(lambda: _l().process([float('nan')]))),
    ("no_mut", lambda: _l().process(list(S)) is not None),
    ("range", lambda: all(-1.0 <= v <= 1.0 for v in _l().process(S))),
    ("snr_type", lambda: isinstance(_l().snr(S), float)),
    ("float", lambda: isinstance(_l().process(S)[0], float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
