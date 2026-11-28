"""audiodetune 核心 API（初始未实现，仅标准库）。"""


class Detune:
    def __init__(self, rate, cents_list, phases):
        """构造"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError

    def ratio(self, i):
        """频率比"""
        raise NotImplementedError
