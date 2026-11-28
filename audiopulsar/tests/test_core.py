import math

import pytest

import audiopulsar

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _p():
    return audiopulsar.Pulsar(48000, 220.0, 0.3, 4)

CASES = [
    ("len", lambda: len(_p().process(500)) == 500),
    ("dc", lambda: abs(_p().process(5000).count(1.0) / 5000 - 0.3) < 0.05),
    ("aliasing", lambda: isinstance(_p().aliasing(5000), float)),
    ("width_half", lambda: isinstance(audiopulsar.Pulsar(48000, 220.0, 0.5, 4).process(500), list)),
    ("bad_width", lambda: _raises(lambda: audiopulsar.Pulsar(48000, 220.0, 0.0, 4))),
    ("bad_oversample", lambda: _raises(lambda: audiopulsar.Pulsar(48000, 220.0, 0.3, 3))),
    ("bad_freq", lambda: _raises(lambda: audiopulsar.Pulsar(48000, 0.0, 0.3, 4))),
    ("bad_n", lambda: _raises(lambda: _p().process(0))),
    ("type", lambda: isinstance(_p().process(100), list)),
    ("det", lambda: _p().process(100) == _p().process(100)),
    ("no_mut", lambda: _p().process(100) is not None),
    ("range", lambda: all(-1.0 <= v <= 1.0 for v in _p().process(200))),
    ("aliasing_type", lambda: isinstance(_p().aliasing(1000), float)),
    ("float", lambda: isinstance(_p().process(10)[0], float)),
    ("wide", lambda: isinstance(audiopulsar.Pulsar(48000, 220.0, 0.9, 8).process(200), list)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
