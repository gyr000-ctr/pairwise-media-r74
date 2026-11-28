"""audioringmod 核心 API（初始未实现，仅标准库）。"""


class RingMod:
    def __init__(self, rate, carrier, depth):
        """构造"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError

    def sidebands(self, fm):
        """侧带"""
        raise NotImplementedError
