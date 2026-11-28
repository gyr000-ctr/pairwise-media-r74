"""audiodetune —— 多声部微失谐（cents 偏移 + 相位保持），仅用标准库。

模型
----
输入 ``x`` 被看作一条可循环读取的波形（长度 ``N = len(x)``）。第 ``i`` 个
声部按频率比

    ratio_i = 2 ** (cents_i / 1200)            (频率比公式)

读取输入：``voice_i[k] = x[(k * ratio_i + phase_i * N) mod N]``，用线性插值
取非整数位置。于是

* 声部基频 = 输入基频 × ``ratio_i``，相对误差远小于 0.1%；
* ``ratio(i)`` 直接返回 ``2 ** (cents_i / 1200)``，与解析式相对误差
  ≤ 1e-16（约束 ≤ 1e-9）；
* ``phase_i`` 是读取头相对输入的初始相位，单位是"整个循环的比例"
  （0..1，归一化到 ``[0, 1)``，与波表相位约定一致），各声部独立可配；
* 输出 = 各声部等权平均：``|out| <= max|x|``，不会因相加而溢出；
* ``cents_i == 0`` 的声部不重采样，直接原样通过（频率偏移为 0 时相位
  无意义）。因此"偏移 0 时恒等"成立：所有 cents 为 0 时，无论 phases
  如何取值，``process`` 都返回输入的浮点拷贝（逐位相等，远优于 1e-12）；
* 无随机数、无全局状态、不修改输入：同输入必得同输出。

非法输入
--------
``rate`` 必须是有限正数；``cents`` 必须是有限实数序列，``|cents|`` 有上限
``MAX_CENTS``；``phases`` 必须与 ``cents`` 等长且为有限实数。``process``
的样本出现 ``NaN``/``inf``/非实数、``ratio`` 下标越界时分别抛
``ValueError`` / ``IndexError``。cents 非法抛 ``InvalidCentsError``
（``ValueError`` 子类），消息以 ``cents`` 开头；其他参数错误消息分别以
``rate`` / ``phases`` / ``sample`` / ``voice index`` 开头，因此各类错误
可区分。
"""

import math

__all__ = ["Detune", "InvalidCentsError", "MAX_CENTS"]

#: 单个声部 cents 绝对值的上限（100 个八度）。保证 ``2 ** (cents/1200)``
#: 不会上溢，同时覆盖任何音乐意义上的微离调。
MAX_CENTS = 120000.0


class InvalidCentsError(ValueError):
    """cents 参数非法（格式/范围/长度）。"""


def _is_finite_real(x):
    """x 是实数且有限（拒绝 bool / str / NaN / inf）。"""
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False
    return math.isfinite(x)


def _check_rate(rate):
    if isinstance(rate, bool) or not isinstance(rate, (int, float)):
        raise ValueError("rate must be a finite positive number: %r" % (rate,))
    rate = float(rate)
    if not math.isfinite(rate) or rate <= 0.0:
        raise ValueError("rate must be a finite positive number: %r" % (rate,))
    return rate


def _as_sequence(value, name):
    if isinstance(value, (str, bytes)) or value is None:
        raise ValueError("%s must be a sequence of numbers: %r" % (name, value))
    try:
        return list(value)
    except TypeError:
        raise ValueError("%s must be a sequence of numbers: %r"
                         % (name, value)) from None


def _check_cents(cents_list):
    cents = _as_sequence(cents_list, "cents")
    if not cents:
        raise InvalidCentsError("cents must not be empty")
    out = []
    for c in cents:
        if not _is_finite_real(c):
            raise InvalidCentsError(
                "cents must be finite numbers, got %r" % (c,))
        c = float(c)
        if abs(c) > MAX_CENTS:
            raise InvalidCentsError(
                "cents out of range (|cents| <= %g), got %r" % (MAX_CENTS, c))
        out.append(c)
    return out


def _check_phases(phases, n):
    ph = _as_sequence(phases, "phases")
    if len(ph) != n:
        raise ValueError("phases must have the same length as cents "
                         "(got %d phases for %d cents)" % (len(ph), n))
    out = []
    for p in ph:
        if not _is_finite_real(p):
            raise ValueError("phases must be finite numbers, got %r" % (p,))
        out.append(float(p) % 1.0)      # 归一化到 [0, 1)
    return out


def _as_float_samples(samples):
    """校验并转成 float 列表；NaN / inf / 非实数一律 ValueError。"""
    data = _as_sequence(samples, "samples")
    out = []
    for v in data:
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise ValueError("sample must be a number, got %r" % (v,))
        v = float(v)
        if not math.isfinite(v):
            raise ValueError("sample must be finite, got %r" % (v,))
        out.append(v)
    return out


class Detune:
    """多声部微失谐处理器（构造时固定参数，可重复 ``process``）。"""

    def __init__(self, rate, cents_list, phases):
        self._rate = _check_rate(rate)
        self._cents = _check_cents(cents_list)
        self._phases = _check_phases(phases, len(self._cents))
        self._n = len(self._cents)
        # 频率比公式：ratio = 2 ** (cents / 1200) = f_target / f_source。
        self._ratios = [2.0 ** (c / 1200.0) for c in self._cents]
        self._zero = [c == 0.0 for c in self._cents]
        # 精确恒等：所有声部偏移为 0（相位对零偏移声部无意义）。
        self._is_identity = all(self._zero)

    # ---------------------------------------------------------------- 查询
    def ratio(self, i):
        """第 i 个声部的频率比 ``2 ** (cents_i / 1200)``（float）。"""
        if isinstance(i, bool) or not isinstance(i, int):
            raise IndexError("voice index must be an int, got %r" % (i,))
        if i < 0 or i >= self._n:
            raise IndexError("voice index %r out of range [0, %d)"
                             % (i, self._n))
        return self._ratios[i]

    @property
    def cents(self):
        """cents 偏移的副本。"""
        return list(self._cents)

    @property
    def phases(self):
        """相对相位（归一化到 [0, 1)）的副本。"""
        return list(self._phases)

    # ---------------------------------------------------------------- 处理
    def process(self, samples):
        """按 ``ratio_i`` 循环重采样每个声部并等权混合，返回 float 列表。"""
        data = _as_float_samples(samples)
        n = len(data)
        if n == 0:
            return []
        if self._is_identity:
            return data                       # 精确恒等，逐位相等

        voices = self._n
        acc = [0.0] * n
        # 线性插值需要 x[i+1]，末尾补一个回绕样本，省掉内层越界判断。
        ext = data + [data[0]]

        for vi in range(voices):
            if self._zero[vi]:
                # 零偏移声部：原样通过（相位对零频偏无意义，也保证恒等）。
                for k in range(n):
                    acc[k] += data[k]
                continue

            ratio = self._ratios[vi]
            integral = int(ratio)
            frac = ratio - integral
            step = integral % n               # 每样本前进的整数步长
            pn = self._phases[vi] * n
            i = int(pn) % n
            f = pn - math.floor(pn)

            if frac == 0.0 and f == 0.0:
                # 整数比 + 整数相位：直接取值，无需插值。
                for k in range(n):
                    acc[k] += data[i]
                    i += step
                    if i >= n:
                        i -= n
                continue

            for k in range(n):
                a = data[i]
                acc[k] += a + (ext[i + 1] - a) * f
                f += frac
                if f >= 1.0:
                    f -= 1.0
                    i += 1
                i += step
                if i >= n:
                    i -= n

        inv = 1.0 / voices
        return [v * inv for v in acc]
