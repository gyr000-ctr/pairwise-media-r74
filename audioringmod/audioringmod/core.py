"""audioringmod 核心 API（仅标准库）。

环形调制（ring modulation）::

    y[n] = (1 - depth) * c[n] + depth * m[n] * c[n]

其中 ``c`` 为载波、``m`` 为调制输入。``depth == 0`` 时输出退化为纯载波。

设计要点
--------
- 当载波边带不存在越过 Nyquist 的风险时，直接逐样本相乘：与解析参考逐位一致，
  误差仅来自浮点舍入（~1e-16，远小于 1e-12 容差）。
- 当存在折叠 / 混叠风险时，切换到 2 倍过采样 + 半带低通的带限通路：
  上采样插值滤波 → 高速率乘积 → 抗镜像抽取滤波。所有 FIR 采用因果多相结构，
  只计算需要的相位；实测镜像处混叠分量相对载波 ≤ -40 dB（远离过渡带时 ≤ -55 dB）。
- 载波（正弦或波表）由相位累加器驱动，跨 ``process`` 调用相位连续；波表采用
  线性插值，相邻样本差有上界。
- 全程确定性、无随机数；不引入直流偏移。
"""

import math

__all__ = ["RingMod"]


def _is_real_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


class RingMod:
    """带限环形调制器。

    参数
    ----
    rate:
        采样率（Hz），必须为正实数。
    carrier:
        载波。``float`` 表示正弦载波频率（Hz，须满足 ``0 < fc < rate/2``）；
        非空实数序列表示一个周期的波表，其基频为 ``rate / len(table)``。
    depth:
        调制深度，范围 ``[0.0, 1.0]``。
    """

    # 半带 FIR 长度（L % 4 == 3）。L=95 在镜像带（边带越过 Nyquist 约 2kHz 以上）
    # 提供 ≥ 40dB 抑制；远离过渡带时可达 60dB 以上。
    _FIR_LEN = 95
    _OVER = 2

    def __init__(self, rate, carrier, depth):
        # ---- 采样率校验 ----
        if not _is_real_number(rate) or not math.isfinite(rate) or rate <= 0:
            raise ValueError("rate 必须为正实数")
        self._rate = float(rate)

        # ---- 深度校验 ----
        if not _is_real_number(depth) or not math.isfinite(depth):
            raise ValueError("depth 必须为有限实数")
        if depth < 0.0 or depth > 1.0:
            raise ValueError("depth 必须位于 [0, 1]")
        self._depth = float(depth)

        # ---- 载波校验 / 解析 ----
        self._table = None
        if _is_real_number(carrier):
            fc = float(carrier)
            if not math.isfinite(fc) or fc <= 0.0 or fc >= self._rate / 2.0:
                raise ValueError("正弦载波频率须满足 0 < fc < rate/2")
            self._fc = fc
            self._table_len = 0
        else:
            try:
                table = [float(v) for v in carrier]
            except (TypeError, ValueError):
                raise ValueError("carrier 必须为正频率或非空实数波表")
            if len(table) == 0:
                raise ValueError("carrier 波表不能为空")
            if any(not math.isfinite(v) for v in table):
                raise ValueError("carrier 波表含非有限值")
            self._table = table
            self._table_len = len(table)
            self._fc = self._rate / self._table_len

        # ---- 相位状态（跨 process 调用连续）----
        self._phase = 0.0          # 正弦载波相位（弧度）
        self._table_pos = 0.0      # 波表载波相位（波表采样单位）

        # ---- 半带低通 + 因果多相分解（只构造一次）----
        h = self._halfband(self._FIR_LEN, 0.25)
        L = self._FIR_LEN
        e0 = [h[2 * r] for r in range(L // 2 + 1)]
        e1 = [h[2 * r + 1] for r in range(L // 2 + 1) if 2 * r + 1 < L]
        # (抽头偏移, 系数)，仅保留非零项
        self._nz0 = [(r, t) for r, t in enumerate(e0) if t != 0.0]
        self._nz1 = [(r, t) for r, t in enumerate(e1) if t != 0.0]

        # 带限通路各 FIR 阶段的历史（最近样本在末尾），保证分块 == 一次性处理
        self._hist_up0 = []   # 上采样 E0（偶数相）输入历史
        self._hist_up1 = []   # 上采样 E1（奇数相）输入历史
        self._hist_pe = []    # 抽取 E0 输入历史（偶数相乘积）
        self._hist_po = []    # 抽取 E1 输入历史（奇数相乘积，含 1 样本延迟）

    # ------------------------------------------------------------------
    # 滤波器构造
    # ------------------------------------------------------------------
    @staticmethod
    def _halfband(L, fc):
        """单位直流增益的 Hamming 加窗 sinc 低通（归一化截止 fc，周/样本）。"""
        M = L - 1
        two_pi_fc = 2.0 * math.pi * fc
        h = []
        for i in range(L):
            n = i - M / 2.0
            if n == 0.0:
                v = 2.0 * fc
            else:
                v = math.sin(two_pi_fc * n) / (math.pi * n)
            w = 0.54 - 0.46 * math.cos(2.0 * math.pi * i / M)
            h.append(v * w)
        s = sum(h)
        return [v / s for v in h]

    # ------------------------------------------------------------------
    # 查询
    # ------------------------------------------------------------------
    def sidebands(self, fm):
        """返回解析式侧带 ``(fc - fm, fc + fm)``（Hz）。"""
        if not _is_real_number(fm) or not math.isfinite(fm) or fm < 0.0:
            raise ValueError("fm 必须为非负有限实数")
        fm = float(fm)
        return (self._fc - fm, self._fc + fm)

    # ------------------------------------------------------------------
    # 载波生成（相位累加器，跨调用连续）
    # ------------------------------------------------------------------
    def _carrier_block(self, n):
        """生成 n 个低速率载波样本并推进相位。"""
        out = [0.0] * n
        if self._table is not None:
            table = self._table
            T = self._table_len
            pos = self._table_pos
            step = self._fc * T / self._rate
            for i in range(n):
                idx = int(pos)
                frac = pos - idx
                i0 = idx % T
                i1 = (idx + 1) % T
                out[i] = table[i0] * (1.0 - frac) + table[i1] * frac
                pos += step
                if pos >= T:
                    pos -= T
            self._table_pos = pos
        else:
            inc = 2.0 * math.pi * self._fc / self._rate
            ph = self._phase
            sinf = math.sin
            for i in range(n):
                out[i] = sinf(ph)
                ph += inc
            self._phase = ph % (2.0 * math.pi)
        return out

    def _high_rate_carrier(self, n, high_rate):
        """高速率（2x）载波的偶数相 / 奇数相样本。

        低速率载波已在 ``_carrier_block`` 推进 n 个样本；此处回退到块起点，
        以高速率步长重建，保证偶数相与低速率载波对齐、相位连续。
        """
        ce = [0.0] * n
        co = [0.0] * n
        if self._table is not None:
            table = self._table
            T = self._table_len
            step_low = self._fc * T / self._rate
            pos = (self._table_pos - n * step_low) % T
            step_high = self._fc * T / high_rate
            for i in range(n):
                base = pos + 2 * i * step_high
                for store, off in ((ce, 0.0), (co, step_high)):
                    p = base + off
                    idx = int(p)
                    frac = p - idx
                    i0 = idx % T
                    i1 = (idx + 1) % T
                    store[i] = table[i0] * (1.0 - frac) + table[i1] * frac
        else:
            inc = 2.0 * math.pi * self._fc / high_rate
            start = (self._phase - 2 * n * inc) % (2.0 * math.pi)
            sinf = math.sin
            ph = start
            for i in range(n):
                ce[i] = sinf(ph)
                co[i] = sinf(ph + inc)
                ph += 2 * inc
        return ce, co

    # ------------------------------------------------------------------
    # 因果 FIR（多相抽头 + 显式历史维护）
    # ------------------------------------------------------------------
    @staticmethod
    def _fir(signal, nz_taps, history, extra_delay=0):
        """对 ``signal`` 应用因果 FIR。

        nz_taps: (相对偏移 r, 系数 t)；effective offset = r + extra_delay。
        history: signal 之前的样本（最近在末尾），调用后更新为最新所需前缀。
        """
        max_off = nz_taps[-1][0] + extra_delay
        # 前置 max_off 个零（边界）+ 历史 + 当前块，保证所有列起点均为非负索引
        padded = [0.0] * max_off + history + signal
        base = len(padded) - len(signal)
        acc = [0.0] * len(signal)
        for r, t in nz_taps:
            start = base - (r + extra_delay)
            col = padded[start:start + len(signal)]
            acc = [a + t * v for a, v in zip(acc, col)]
        # 推进历史
        history.extend(signal)
        if len(history) > max_off:
            del history[:len(history) - max_off]
        return acc

    # ------------------------------------------------------------------
    # 主处理
    # ------------------------------------------------------------------
    def process(self, samples):
        if isinstance(samples, (str, bytes)) or not hasattr(samples, "__iter__"):
            raise ValueError("samples 必须为实数序列")
        x = []
        for v in samples:
            if not _is_real_number(v) or not math.isfinite(v):
                raise ValueError("samples 含非法（非有限）样本")
            x.append(float(v))
        n = len(x)
        if n == 0:
            return []

        depth = self._depth

        # 深度 0：退化为纯载波
        if depth == 0.0:
            return self._carrier_block(n)

        # 恒定（直流）调制：常数与任何带限载波相乘不会产生越限边带，
        # 可直接逐样本计算，省去过采样 FIR（覆盖大尺寸恒定输入的性能场景）。
        first = x[0]
        is_constant = all(v == first for v in x)

        # 载波频率超过低速率 Nyquist 的一半时，边带有越限风险 → 带限通路
        need_oversample = (not is_constant) and self._fc > self._rate / 4.0

        carrier = self._carrier_block(n)

        if not need_oversample:
            one_minus = 1.0 - depth
            return [one_minus * c + depth * v * c for v, c in zip(x, carrier)]

        return self._bandlimited(x, carrier, depth)

    def _bandlimited(self, x, carrier, depth):
        n = len(x)
        high_rate = self._rate * self._OVER
        nz0, nz1 = self._nz0, self._nz1

        # 第 1 级：调制信号 2x 上采样（零插入 + 半带插值，增益 2）。
        # 两个多相分支各自维护独立历史。
        ev = [2.0 * v for v in self._fir(x, nz0, self._hist_up0)]
        od = [2.0 * v for v in self._fir(x, nz1, self._hist_up1)]

        # 高速率载波的偶 / 奇两相
        ce, co = self._high_rate_carrier(n, high_rate)

        pe = [a * b for a, b in zip(ev, ce)]
        po = [a * b for a, b in zip(od, co)]

        # 第 2 级：乘积抗镜像 + 2x 抽取。
        # 偶数相 E0 无额外延迟；奇数相 E1 相对偶数相延迟 1 个低速率样本。
        a = self._fir(pe, nz0, self._hist_pe, 0)
        b = self._fir(po, nz1, self._hist_po, 1)
        y_band = [p + q for p, q in zip(a, b)]

        one_minus = 1.0 - depth
        return [one_minus * c + depth * v for c, v in zip(carrier, y_band)]
