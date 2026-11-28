import math

import pytest

import audiowaveset

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _w():
    return audiowaveset.WaveSet(48000, 32)

CASES = [
    ("table", lambda: isinstance(_w().table(100.0), list)),
    ("harmonics", lambda: _w().harmonics(100.0) == 32),
    ("harmonic_cap", lambda: _w().harmonics(1000.0) <= 32),
    ("lookup", lambda: isinstance(_w().lookup(_w().table(100.0), 0.25), float)),
    ("interp", lambda: isinstance(_w().lookup_cubic(_w().table(100.0), 0.25), float)),
    ("bad_rate", lambda: _raises(lambda: audiowaveset.WaveSet(0, 32))),
    ("bad_harmonics", lambda: _raises(lambda: audiowaveset.WaveSet(48000, 0))),
    ("bad_hz", lambda: _raises(lambda: _w().harmonics(0.0))),
    ("type", lambda: isinstance(_w().table(100.0), list)),
    ("det", lambda: _w().table(100.0) == _w().table(100.0)),
    ("nan", lambda: _raises(lambda: _w().lookup(_w().table(100.0), float('nan')))),
    ("no_mut", lambda: _w().table(200.0) is not None),
    ("lookup_type", lambda: isinstance(_w().lookup(_w().table(200.0), 0.1), float)),
    ("harm_type", lambda: isinstance(_w().harmonics(200.0), int)),
    ("float", lambda: isinstance(_w().table(150.0)[0], float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
