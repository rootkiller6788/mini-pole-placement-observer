# Mini Pole Placement & Observer（迷你极点配置与观测器）

**从零开始、零依赖的 C 语言实现**，涵盖线性控制系统中的极点配置（特征值指派）与状态观测器设计理论。每个子模块对应 MIT（及其他顶尖大学）的一门或多门课程，将教科书中的公式转化为可运行的 C 代码，揭示能控性与能观性之间的对偶关系、分离原理以及现代基于观测器的控制综合方法。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-duality-theory](mini-duality-theory/) | 能控性–能观性对偶理论、Gramian 矩阵的对偶关系、控制与估计之间的结构对应 | MIT 6.241J, MIT 16.30 |
| [mini-full-order-observer](mini-full-order-observer/) | 全阶 Luenberger 观测器、误差动力学、Lyapunov 收敛性分析、对建模误差的鲁棒性 | MIT 6.241J, Stanford AA 203 |
| [mini-luenberger-observer](mini-luenberger-observer/) | Luenberger 状态观测器（连续时间）、离散时间观测器、采样数据数字实现、典型应用案例 | MIT 6.241J, MIT 16.31 |
| [mini-observer-based-control](mini-observer-based-control/) | 基于观测器的输出反馈控制、等效反馈补偿器、回路传递恢复 (LTR)、积分作用观测器 | MIT 6.241J, Stanford ENGR 205 |
| [mini-pole-placement-mimo](mini-pole-placement-mimo/) | MIMO 极点配置、特征结构指派、Lyapunov 方程方法、多输入特征值指派算法 | MIT 6.241J, MIT 16.31 |
| [mini-pole-placement-siso](mini-pole-placement-siso/) | SISO 极点配置（特征值指派）、Ackermann 公式、Bass–Gura 方法、能控标准型 | MIT 6.241J, MIT 16.30 |
| [mini-reduced-order-observer](mini-reduced-order-observer/) | 降阶 Luenberger 观测器、观测器增益设计、误差动力学分析、最小阶状态估计 | MIT 6.241J, Stanford AA 203 |
| [mini-separation-principle](mini-separation-principle/) | 分离原理的证明与验证、动态补偿器分析、特征值分解、补偿器传递函数 | MIT 6.241J, MIT 16.31 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个子模块包含 `docs/` 目录，内有课程对齐说明与公式推导
- **从对偶到综合** — 渐进式布局：从理论基础（对偶性、分离原理）到工程综合（极点配置、基于观测器的控制）

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-duality-theory
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-pole-placement-observer/
├── mini-duality-theory/         # 能控性–能观性对偶理论
├── mini-full-order-observer/    # 全阶 Luenberger 观测器与误差动力学
├── mini-luenberger-observer/    # 连续与离散时间 Luenberger 观测器
├── mini-observer-based-control/ # 基于观测器的输出反馈控制综合
├── mini-pole-placement-mimo/    # MIMO 特征值指派算法
├── mini-pole-placement-siso/    # SISO 极点配置（Ackermann、Bass–Gura）
├── mini-reduced-order-observer/ # 降阶状态观测器设计
└── mini-separation-principle/   # 分离原理与补偿器分析
```

## 许可证

MIT
