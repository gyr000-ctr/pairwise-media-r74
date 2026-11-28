# audiopulsar

## 题面（可直接粘贴）

脉冲振荡器（可变宽度 + 抗混叠）。约束：占空比 0-1 可配且宽度变化时无跳变（相邻差有上界）；必须做过采样抗混叠且混叠能量比无过采样下降 ≥6 dB；直流随占空比线性（≤1e-9）；宽度 0.5 时频谱奇次谐波对称；100 万样本不超过 700 ms；非法占空比可区分报错。 工作目录为仓库内的 audiopulsar/。 验收：cd audiopulsar && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiopulsar && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
