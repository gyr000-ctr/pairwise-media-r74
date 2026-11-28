"""audiopulsar 核心 API（仅标准库）。

脉冲振荡器（可变宽度 + 抗混叠）。

抗混叠原理
----------
对理想硬脉冲做 ``O = oversample`` 倍过采样、O 点盒式平均再抽取，等价于
让每个输出样本等于长度 **O 个采样间隔**（相位长度 ``win = O*inc``，
``inc = freq/rate``）的滑动时间窗内硬脉冲所占的时间比例。这里直接对该
时间窗做精确面积积分（无限过采样极限），无需真正运行 O 倍内层循环，
频域上等价于 sinc 形抗镜像滤波器，且计算量与 O 无关。

    * O = 1 时窗长为 1 个采样间隔（零阶保持基线，近似无过采样硬采样）；
    * 窗长上限 0.5 个周期，防止频率接近 Nyquist 时窗覆盖整个周期。

输出取值 [0, 1]，在整数个周期上的均值严格等于占空比 ``width``
（面积积分的恒等性质，误差仅来自浮点舍入，~1e-15）。

无跳变保证
----------
* 固定宽度时相邻样本差满足 ``|x[i+1]-x[i]| <= inc/win = 1/O``；
* 改变宽度时，下降边沿以每样本至多 ``inc`` 的相位速率向目标位置滑动
  （与相位推进同速，整个宽度迁移约在一个周期内完成）。计入窗口自身
  滑动后，**任何情况下**相邻差都有上界 ``2/O``（O=1 时输出本身限于
  [0,1]，上界为 1），不会产生全幅跳变。
"""

import math
from fractions import Fraction

__all__ = ["Pulsar"]

# 与硬电平 0/1 的浮点接近阈值：窗完全包含/避开高电平时输出钳为精确
# 0.0/1.0，使占空比可直接由 count(1.0) 观测；对直流的偏差远小于 1e-9。
_LEVEL_TOL = 1e-12


def _finite_real(value, name, exc=TypeError):
    """校验有限实数（排除 bool、非数值、NaN、inf）。"""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} 必须是实数，收到 {type(value).__name__}")
    if not math.isfinite(value):
        raise exc(f"{name} 必须是有限值，收到 {value!r}")
    return float(value)


def _check_count(n):
    """校验样本数：正整数。"""
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError(f"n 必须是 int，收到 {type(n).__name__}")
    if n <= 0:
        raise ValueError(f"n 必须为正整数，收到 {n}")
    return n


class Pulsar:
    """相位连续、占空比可变的抗混叠脉冲振荡器。

    参数
    ----
    rate: 采样率（Hz），正有限实数。
    freq: 振荡频率（Hz），正有限实数。
    width: 占空比，开区间 (0, 1) 内的有限实数；0/1/越界报 ValueError，
        类型错误报 TypeError（可区分）。
    oversample: 过采样倍数，2 的幂的正整数（1 为无过采样基线）。
    """

    __slots__ = (
        "_rate", "_freq", "_width", "_eff_width",
        "_oversample", "_phase", "_inc", "_win",
    )

    def __init__(self, rate, freq, width, oversample):
        r = _finite_real(rate, "rate")
        if r <= 0.0:
            raise ValueError(f"rate 必须为正，收到 {rate!r}")
        f = _finite_real(freq, "freq")
        if f <= 0.0:
            raise ValueError(f"freq 必须为正，收到 {freq!r}")
        if f >= r:
            raise ValueError(
                f"freq 必须小于采样率 rate（{r}），收到 {freq!r}"
            )
        w = self._validate_width(width)
        if isinstance(oversample, bool) or not isinstance(oversample, int):
            raise TypeError(
                f"oversample 必须是 int，收到 {type(oversample).__name__}"
            )
        if oversample <= 0 or (oversample & (oversample - 1)) != 0:
            raise ValueError(
                f"oversample 必须是 2 的幂的正整数，收到 {oversample}"
            )

        self._rate = r
        self._freq = f
        self._width = w
        self._eff_width = w
        self._oversample = oversample
        self._phase = 0.0
        inc = f / r
        self._inc = inc
        # 积分窗 = O 个采样间隔；封顶半个周期避免近 Nyquist 处退化
        self._win = min(oversample * inc, 0.5)

    # ------------------------------------------------------------------ #
    # 参数校验 / 属性
    # ------------------------------------------------------------------ #
    @staticmethod
    def _validate_width(width):
        w = _finite_real(width, "width", exc=ValueError)
        if not (0.0 < w < 1.0):
            raise ValueError(
                f"width（占空比）必须位于开区间 (0, 1)，收到 {width!r}"
            )
        return w

    @property
    def rate(self):
        return self._rate

    @property
    def freq(self):
        return self._freq

    @property
    def width(self):
        """目标占空比（有效值以有界摆率向其靠拢）。"""
        return self._width

    @width.setter
    def width(self, value):
        self._width = self._validate_width(value)

    @property
    def oversample(self):
        return self._oversample

    def set_width(self, width):
        """更新目标占空比（带校验）；输出按有界摆率平滑过渡。"""
        self._width = self._validate_width(width)
        return self._width

    # ------------------------------------------------------------------ #
    # 核心生成
    # ------------------------------------------------------------------ #
    def _generate(self, n, mutate):
        """生成 n 个样本。

        每个样本 = 长度 ``_win`` 的滑动窗内高电平弧所占时间比例，
        即 O 倍过采样 + 盒式滤波 + 抽取的连续极限。
        """
        inc = self._inc
        win = self._win
        target = self._width
        eff = self._eff_width
        phase = self._phase
        out = [0.0] * n

        for i in range(n):
            # 有效宽度以每样本至多 inc 的速率滑动（与相位推进同速），
            # 叠加窗口自身滑动后相邻差上界为 2/O（见模块文档）
            if eff != target:
                delta = target - eff
                if delta > inc:
                    eff += inc
                elif delta < -inc:
                    eff -= inc
                else:
                    eff = target

            phase += inc
            if phase >= 1.0:
                phase -= 1.0

            # 窗在周期圆上的起点（窗终点即当前相位）
            start = phase - win
            if start < 0.0:
                start += 1.0
            end = start + win
            w = eff
            if end <= 1.0:
                # 不跨 0：窗 [start, end) 与高电平弧 [0, w) 的交长
                lo = start if start > 0.0 else 0.0
                hi = end if end < w else w
                overlap = hi - lo if hi > lo else 0.0
            else:
                # 跨 0：弧 [start, 1) 与 [0, end-1) 两段
                part1 = w - start if w > start else 0.0
                tail = end - 1.0
                part2 = tail if tail < w else w
                overlap = part1 + part2

            v = overlap / win
            if v >= 1.0 - _LEVEL_TOL:
                v = 1.0
            elif v <= _LEVEL_TOL:
                v = 0.0
            out[i] = v

        if mutate:
            self._phase = phase
            self._eff_width = eff
        return out

    def process(self, n, width=None):
        """生成 n 个输出样本（list[float]，取值 [0, 1]）。

        相位与有效宽度在多次调用间连续；可选 ``width`` 在流中平滑改变
        占空比（等价于先给 :pyattr:`width` 赋值）。
        """
        n = _check_count(n)
        if width is not None:
            self._width = self._validate_width(width)
        return self._generate(n, mutate=True)

    # ------------------------------------------------------------------ #
    # 混叠分析
    # ------------------------------------------------------------------ #
    @staticmethod
    def _goertzel(x, k):
        """实数序列 x 在整数 bin k 处的 |X[k]|（两级 Goertzel）。"""
        n = len(x)
        w = 2.0 * math.pi * k / n
        cw = math.cos(w)
        sw = math.sin(w)
        coef = 2.0 * cw
        s1 = 0.0
        s2 = 0.0
        for v in x:
            s0 = v + coef * s1 - s2
            s2 = s1
            s1 = s0
        return math.hypot(s1 - cw * s2, sw * s2)

    def aliasing(self, n):
        """返回混叠能量比（线性 float，∈ [0, 1)）。

        取覆盖**整数个周期**的样本块（消除频谱泄漏），用 Goertzel 求出
        全部基带谐波 bin 的实测能量；总交流能量减去谐波能量即为折叠进
        基带的混叠能量，再除以总交流能量。不改变振荡器的流状态。
        """
        n = _check_count(n)
        rate = self._rate
        freq = self._freq

        # 选取覆盖**整数个周期**的块长以彻底消除频谱泄漏：
        # freq/rate 可有理近似且分母不太大时，块长 N 取周期分母的倍数
        # （n 仅为规模提示，允许分析块略大于 n）；分母异常巨大时退化为
        # 最近似整周期块（长块下相位误差仅一个 ULP，泄漏可忽略）。
        cap = min(max(n, 8), 32768)
        ratio = Fraction(freq / rate).limit_denominator(1_000_000)
        num, den = ratio.numerator, ratio.denominator
        if den <= 65536:
            k = max(1, (cap + den - 1) // den)
            N = k * den
            periods = k * num
        else:
            periods = max(1, int(round(cap * freq / rate)))
            N = max(8, int(round(periods * rate / freq)))

        saved_phase = self._phase
        saved_eff = self._eff_width
        self._eff_width = self._width  # 稳态分析，不受摆率过渡影响
        try:
            x = self._generate(N, mutate=False)
        finally:
            self._phase = saved_phase
            self._eff_width = saved_eff

        total = math.fsum(v * v for v in x) / N
        dc = math.fsum(x) / N
        ac_energy = total - dc * dc
        if ac_energy <= 1e-30:
            return 0.0

        harmonics = (N // 2) // periods
        harm_energy = 0.0
        for m in range(1, harmonics + 1):
            mag = 2.0 * self._goertzel(x, m * periods) / N
            harm_energy += mag * mag * 0.5

        alias = ac_energy - harm_energy
        if alias < 0.0:
            alias = 0.0
        ratio = alias / ac_energy
        if ratio < 0.0:
            ratio = 0.0
        elif ratio >= 1.0:
            ratio = 1.0 - 1e-16
        return float(ratio)
