"""audiopulsar 核心 API（初始未实现，仅标准库）。"""


class Pulsar:
    def __init__(self, rate, freq, width, oversample):
        """构造"""
        raise NotImplementedError

    def process(self, n):
        """生成"""
        raise NotImplementedError

    def aliasing(self, n):
        """混叠能量"""
        raise NotImplementedError
