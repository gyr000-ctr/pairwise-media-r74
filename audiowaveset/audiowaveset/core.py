"""audiowaveset 核心 API（初始未实现，仅标准库）。"""


class WaveSet:
    def __init__(self, rate, harmonics):
        """构造"""
        raise NotImplementedError

    def table(self, hz):
        """波表"""
        raise NotImplementedError

    def lookup(self, table, phase):
        """插值采样"""
        raise NotImplementedError
