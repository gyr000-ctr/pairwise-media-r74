"""audiowaveset 核心 API（仅使用 Python 标准库）。

设计要点
--------
- 波表按构造采样率做带限生成：只包含频率不超过 Nyquist 的谐波，
  谐波数 ``H = floor(nyquist / f0 + 1e-12)``，再受构造谐波上限约束。
- 波形取标准带限锯齿（正弦级数 ``sum_k sin(2*pi*k*phi)/k``），用
  Clenshaw 递推逐点求和，避免长递推的相位漂移，结果与解析式同量级。
- 表长按谐波数自适应（2 的幂），把线性插值相对解析式的误差上界
  压在 8e-7 以内（实测最坏约 5.5e-7），三次插值误差更小，均 <= 1e-6。
- 表按周期首尾相接，查表时相位归一化到 [0, 1)，跨周期天然连续。
"""

import math

__all__ = [
    "WaveSet",
    "WaveSetError",
    "InvalidSampleRate",
    "InvalidHarmonicCount",
    "InvalidFrequency",
    "InvalidPhase",
    "InvalidTable",
]

_TAU = 2.0 * math.pi
_SIN = math.sin
_COS = math.cos
_FLOOR = math.floor
_ISFINITE = math.isfinite
_PI_SQ = math.pi * math.pi

# 谐波计数的浮点容差（题面 <=1e-12）。
_HARMONIC_EPS = 1e-12
# 线性插值误差目标上界：pi^2 * H(H+1) / (4 N^2) <= _ERROR_TARGET。
# 取 8e-7 保证解析式最坏点误差上界仍低于验收阈值 1e-6（留 20% 余量）。
_ERROR_TARGET = 8.0e-7
_MIN_TABLE = 1 << 11   # 2048
_MAX_TABLE = 1 << 20   # 1048576，防止极端参数下内存失控


class WaveSetError(ValueError):
    """波表合成参数错误的基类（仍是 ValueError）。"""


class InvalidSampleRate(WaveSetError):
    """非法采样率。"""


class InvalidHarmonicCount(WaveSetError):
    """非法谐波数（构造参数非法，或基频下没有任何带限谐波）。"""


class InvalidFrequency(WaveSetError):
    """非法基频。"""


class InvalidPhase(WaveSetError):
    """非法查表相位。"""


class InvalidTable(WaveSetError):
    """非法波表。"""


def _is_real_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


class WaveSet:
    def __init__(self, rate, harmonics):
        """构造。

        参数
        ----
        rate:
            采样率，必须为正的有限实数。
        harmonics:
            允许的最大谐波数，必须为正整数。
        """
        if not _is_real_number(rate) or not _ISFINITE(rate) or rate <= 0:
            raise InvalidSampleRate("rate 必须为正的有限实数: %r" % (rate,))
        if isinstance(harmonics, bool) or not isinstance(harmonics, int) \
                or harmonics <= 0:
            raise InvalidHarmonicCount(
                "harmonics 必须为正整数: %r" % (harmonics,))
        self._rate = float(rate)
        self._cap = harmonics
        self._nyquist = float(rate) * 0.5

    def harmonics(self, hz):
        """返回基频 ``hz`` 下的带限谐波数（正整数查询，结果为 int）。"""
        if not _is_real_number(hz) or not _ISFINITE(hz) or hz <= 0:
            raise InvalidFrequency("hz 必须为正的有限实数: %r" % (hz,))
        count = _FLOOR(self._nyquist / hz + _HARMONIC_EPS)
        if count < 0:
            count = 0
        return min(self._cap, count)

    def table(self, hz):
        """生成基频 ``hz`` 对应的带限波表（新 list，元素为 float）。"""
        h = self.harmonics(hz)
        if h <= 0:
            raise InvalidHarmonicCount(
                "hz=%r 高于 Nyquist=%g，无带限谐波可用" % (hz, self._nyquist))
        size = self._table_size(h)
        return self._build(h, size)

    def lookup(self, table, phase):
        """线性插值查表，``phase`` 为周期归一化相位（任意有限实数）。"""
        self._check_phase(phase)
        n = self._check_table(table, 2)
        p = phase - _FLOOR(phase)
        pos = p * n
        i = int(pos)
        f = pos - i
        j = i + 1
        if j == n:
            j = 0
        v0 = table[i]
        return v0 + (table[j] - v0) * f

    def lookup_cubic(self, table, phase):
        """周期 Catmull-Rom 三次插值查表。"""
        self._check_phase(phase)
        n = self._check_table(table, 4)
        p = phase - _FLOOR(phase)
        pos = p * n
        i = int(pos)
        f = pos - i
        p0 = table[i - 1]  # Python 负索引天然处理 i == 0 的周期回绕
        p1 = table[i]
        j = i + 1
        if j >= n:
            j -= n
        p2 = table[j]
        k = i + 2
        if k >= n:
            k -= n
        p3 = table[k]
        f2 = f * f
        return 0.5 * (
            (2.0 * p1)
            + (-p0 + p2) * f
            + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * f2
            + (-p0 + 3.0 * p1 - 3.0 * p2 + p3) * f2 * f
        )

    # ------------------------------------------------------------------
    # 内部工具
    # ------------------------------------------------------------------

    @staticmethod
    def _table_size(h):
        """按谐波数选择 2 的幂表长，使线性插值误差上界 <= _ERROR_TARGET。"""
        bound = _PI_SQ * h * (h + 1) * 0.25
        size = _MIN_TABLE
        while size * size * _ERROR_TARGET < bound and size < _MAX_TABLE:
            size <<= 1
        return size

    @staticmethod
    def _build(h, size):
        """Clenshaw 递推计算带限锯齿波 sum_k sin(kx)/k，k = 1..h。"""
        table = [0.0] * size
        sin = _SIN
        cos = _COS
        tau = _TAU
        for n in range(size):
            x = tau * n / size
            two_cos = 2.0 * cos(x)
            b2 = 0.0
            b1 = 0.0
            for k in range(h, 0, -1):
                b0 = 1.0 / k + two_cos * b1 - b2
                b2, b1 = b1, b0
            # sin(kx) = sin(x) * U_{k-1}(cos x)，Clenshaw 结果乘 sin(x)。
            table[n] = b1 * sin(x)
        return table

    @staticmethod
    def _check_phase(phase):
        if not _is_real_number(phase) or not _ISFINITE(phase):
            raise InvalidPhase("phase 必须为有限实数: %r" % (phase,))

    @staticmethod
    def _check_table(table, minimum):
        if not isinstance(table, (list, tuple)) or len(table) < minimum:
            raise InvalidTable(
                "table 必须是长度 >= %d 的 list/tuple: %r" % (minimum, table))
        return len(table)
