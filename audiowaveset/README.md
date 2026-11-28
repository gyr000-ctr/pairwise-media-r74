# audiowaveset

## 题面（可直接粘贴）

波表合成（插值 + 带限）。约束：波表按采样率带限生成，且谐波数 = floor(nyquist/f0)（≤1e-12）；线性/三次插值两种方式与解析式 ≤1e-6；跨周期相位连续（相邻差有上界）；同相位同波表结果一致；100 万样本不超过 800 ms；非法谐波数可区分报错。 工作目录为仓库内的 audiowaveset/。 验收：cd audiowaveset && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiowaveset && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
