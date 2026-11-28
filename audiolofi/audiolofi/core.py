"""audiolofi core: lo-fi chain = sample-and-hold downsampling + bit-depth
quantization + optional dither.

The public API is :class:`Lofi`.  Everything here uses only the Python
standard library.

Signal conventions
------------------
* Audio samples are floats, nominally in ``[-1.0, 1.0]``.
* ``hold`` is the sample-and-hold factor.  ``hold == 1`` disables
  downsampling; otherwise every input sample is repeated ``hold`` times
  (zero-order hold), i.e. ``y[i] == x[(i // hold) * hold]``.
* ``bits`` is the output word length, in ``[2, 32]``.  Quantization is the
  analytic nearest-level rule ``y = round(x * q) / q`` with
  ``q = 2 ** (bits - 1)`` (the usual signed normalized mapping, so
  ``2 ** bits`` levels across the ``[-1, 1]`` span).  ``bits >= 16`` is
  treated as full precision and is a no-op for the bit-depth stage.
* ``dither`` (when bits < 16) adds TPDF dither of +/-1 LSB before
  quantization, using a ``random.Random(seed)`` instance that is
  re-seeded for every call, so processing is deterministic.
* With ``hold == 1`` and ``bits >= 16`` the whole chain is bypassed and
  the output is an exact copy of the input (float conversion aside).
"""

import math
import random

__all__ = [
    "Lofi",
    "LofiError",
    "LofiParameterError",
    "LofiSampleError",
]

#: Bits at or above which the bit-depth stage is considered transparent.
FULL_PRECISION_BITS = 16
BITS_MIN = 2
BITS_MAX = 32


class LofiError(ValueError):
    """Base class for invalid lo-fi configurations or sample data."""


class LofiParameterError(LofiError):
    """A constructor parameter is invalid (hold / bits / dither / seed)."""


class LofiSampleError(LofiError):
    """The sample buffer contains a non-finite value (NaN or infinity)."""


def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)


class Lofi:
    """A lo-fi processing chain."""

    def __init__(self, hold=1, bits=FULL_PRECISION_BITS, dither=False, seed=0):
        if not _is_int(hold):
            raise TypeError("hold must be an integer")
        if hold < 1:
            raise LofiParameterError("hold must be >= 1, got %r" % (hold,))

        if not _is_int(bits):
            raise TypeError("bits must be an integer")
        if bits < BITS_MIN or bits > BITS_MAX:
            raise LofiParameterError(
                "bits must be in [%d, %d], got %r"
                % (BITS_MIN, BITS_MAX, bits)
            )

        if not isinstance(dither, bool):
            raise TypeError("dither must be a bool")

        if seed is None:
            seed = 0
        if not _is_int(seed):
            raise TypeError("seed must be an integer")
        if seed < 0:
            raise LofiParameterError(
                "seed must be a non-negative integer, got %r" % (seed,)
            )

        self.hold = hold
        self.bits = bits
        self.dither = dither
        self.seed = seed

        # The bit-depth stage is transparent at full precision; dither only
        # makes sense in front of an actual quantizer.
        self._quantize = bits < FULL_PRECISION_BITS
        self._bypass = (hold == 1) and not self._quantize
        self._q = float(1 << (bits - 1)) if self._quantize else 1.0
        self._step = 1.0 / self._q

    # ------------------------------------------------------------------
    # input handling
    # ------------------------------------------------------------------
    @staticmethod
    def _as_floats(samples):
        """Validate *samples* and return a list of finite floats."""
        if samples is None or isinstance(samples, (str, bytes, bytearray)):
            raise TypeError("samples must be a sequence of numbers")
        try:
            xs = list(map(float, samples))
        except (TypeError, ValueError) as exc:
            raise TypeError("samples must contain only real numbers") from exc
        for value in xs:
            if not math.isfinite(value):
                raise LofiSampleError(
                    "samples must be finite (NaN/inf not allowed)"
                )
        return xs

    # ------------------------------------------------------------------
    # processing
    # ------------------------------------------------------------------
    def _hold(self, xs):
        hold = self.hold
        if hold == 1:
            return xs[:]
        n = len(xs)
        out = []
        extend = out.extend
        for start in range(0, n, hold):
            block = xs[start:start + hold]
            extend([block[0]] * len(block))
        return out

    def _run(self, xs):
        """Process an already validated list of floats."""
        held = self._hold(xs)
        if not self._quantize:
            return held

        q = self._q
        inv = self._step
        if self.dither:
            rng = random.Random(self.seed)
            rnd = rng.random
            step = self._step
            out = []
            append = out.append
            for value in held:
                dithered = value + (rnd() - rnd()) * step
                append(round(dithered * q) * inv)
        else:
            out = [round(value * q) * inv for value in held]

        # A quantizer output must stay in full scale: that is the case for
        # in-range input by construction, but dither can push a value sitting
        # exactly at +/-1.0 one step past it, so clamp when needed.
        if out and (max(out) > 1.0 or min(out) < -1.0):
            out = [
                1.0 if value > 1.0
                else (-1.0 if value < -1.0 else value)
                for value in out
            ]
        return out

    def process(self, samples):
        """Return the processed signal as a new list of floats."""
        return self._run(self._as_floats(samples))

    # ------------------------------------------------------------------
    # measurement
    # ------------------------------------------------------------------
    def snr(self, samples):
        """Signal-to-noise ratio, in dB, of the chain output vs the input.

        ``10 * log10(sum(x^2) / sum((y - x)^2))``.  Bypassed configurations
        are noise free and report ``inf``.  Empty input reports ``0.0``.
        """
        xs = self._as_floats(samples)
        if not xs:
            return 0.0
        ys = self._run(xs)
        signal = 0.0
        noise = 0.0
        for src, dst in zip(xs, ys):
            signal += src * src
            diff = dst - src
            noise += diff * diff
        if signal <= 0.0:
            return 0.0
        if noise <= 0.0:
            return float("inf")
        return 10.0 * math.log10(signal / noise)
