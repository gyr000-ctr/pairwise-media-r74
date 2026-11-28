# audioringmod

## 题面（可直接粘贴）

环形调制（带限侧带 + 任意波形）。约束：输出为两路乘积，与逐样本参考 ≤1e-12；必须过采样并带限，混叠分量 ≤-40 dB（相对载波，可测）；侧带频率与解析式（fc±fm）≤1e-6；载波与调制可来自波表且跨周期相位连续（相邻差有上界）；深度 0 时退化为载波（≤1e-9）；输出无直流且无 Nyquist 分量（≤1e-9）；100 万样本不超过 600 ms；非法载波可区分报错。 工作目录为仓库内的 audioringmod/。 验收：cd audioringmod && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audioringmod && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
