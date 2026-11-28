# audiolofi

## 题面（可直接粘贴）

低保真链路（降采样 + 位深 + 抖动）。约束：降采样保持与逐样本参考 ≤1e-12；位深量化与解析式 ≤1e-12 且抖动可选；链路总 SNR 与各级 SNR 的解析合成 ≤0.5 dB；旁路时恒等（≤1e-12）；100 万样本不超过 600 ms；非法参数可区分报错。 工作目录为仓库内的 audiolofi/。 验收：cd audiolofi && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiolofi && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
