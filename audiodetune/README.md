# audiodetune

## 题面（可直接粘贴）

失谐（多声部微离调 + 相位保持）。约束：每个声部按 cents 偏移且与频率比公式 ≤1e-9；偏移后基频与目标比误差 ≤0.1%；声部相对相位可配且不产生抵消（相关 ≤0.9）；偏移 0 时恒等（≤1e-12）；100 万样本不超过 700 ms；非法 cents 可区分报错。 工作目录为仓库内的 audiodetune/。 验收：cd audiodetune && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiodetune && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
