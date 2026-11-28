"""audiolofi 核心 API（初始未实现，仅标准库）。"""


class Lofi:
    def __init__(self, hold, bits, dither, seed):
        """构造"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError

    def snr(self, samples):
        """估算 SNR"""
        raise NotImplementedError
