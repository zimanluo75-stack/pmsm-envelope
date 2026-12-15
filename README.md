# PMSM-Envelope

用 Python 标准库计算稳态永磁同步电机的 **dq 可行域与转矩—转速包络**。每个转速下，同时考虑相电流上限、定子电阻压降和逆变器可用电压，输出最小/最大电磁转矩及对应的 dq 工作点。示例参数是虚构的，不对应在用设备。

## 快速运行

需要 Python 3.10 或更高版本，无需安装依赖。从本目录执行：

```bash
python -m pmsm_envelope --config examples/teaching_motor.json --csv envelope.csv
python -m unittest discover -v
```

Windows 也可以把 `python` 换成 `py -3`。省略 `--csv` 或指定 `--csv -` 会将 CSV 写到标准输出。为避免覆盖，输出文件必须尚不存在。[示例输入](examples/teaching_motor.json)与[已生成的示例 CSV](examples/teaching_envelope.csv)可直接对照。

也可以从同一目录调用 Python API：

```python
from pmsm_envelope import DriveLimits, Motor, solve

motor = Motor(pole_pairs=3, rs_ohm=0.37, ld_h=0.009, lq_h=0.013, pm_flux_wb=0.105)
limits = DriveLimits(current_peak_a=8.0, dc_bus_v=84.0, voltage_utilization=0.95)
row = solve(motor, limits, mechanical_rpm=2500)
if row.maximum is not None:
    print(row.maximum.torque_nm, row.maximum.active_limits)
```

### 先读三个转速点

| 机械转速（rpm） | 最大电磁转矩（N·m） | 限制 |
| ---: | ---: | --- |
| 0 | 3.939 | 电流 |
| 2500 | 1.843 | 电流和电压 |
| 4500 | 无可行点 | 电流圆与电压可行域无交集 |

把 `mechanical_rpm` 设为横轴，`max_torque_nm` 和 `min_torque_nm` 作两条线即可看到包络。请在 `status=infeasible` 处保留空白，不要连到零。示例保留了电阻压降，电压开始约束后，正、负转矩的幅值通常不同。这些转速是采样点，不是精确的工况分界。

## 单位与模型

| JSON 字段 | 约定 |
| --- | --- |
| `pole_pairs` | 极对数，不是磁极数 |
| `rs_ohm` | 每相定子电阻（Ω），不是线间电阻 |
| `ld_h`、`lq_h` | d、q 轴电感（H，例如 9 mH 填 0.009） |
| `pm_flux_wb` | 永磁体 d 轴磁链（Wb，幅值不变约定） |
| `current_peak_a` | 相电流峰值（A），不是 RMS |
| `dc_bus_v` | 直流母线电压（V） |
| `voltage_utilization` | 电压利用系数，范围 (0, 1]，缺省为 1 |
| `start_rpm`、`stop_rpm` | 非负机械转速（rpm），两端包含在扫描中 |
| `points`、`id_samples` | 扫描转速点数；每个速度用于搜索的 d 轴采样数 |

dq 使用**幅值不变 Park 变换**，d 轴与永磁磁链同向；平衡正弦时 dq 电流模长等于相电流峰值，电压模长按基波相电压峰值计。若给定的是相电流 RMS，先乘 √2。输入的母线电压不是线间基波电压，代码不从铭牌自动换算接法或电压定义。

```text
ωe = p × 2π × n / 60
vd = Rs × id − ωe × Lq × iq
vq = Rs × iq + ωe × (Ld × id + ψm)
Te = 3/2 × p × iq × [ψm + (Ld − Lq) × id]

hypot(id, iq) ≤ Imax
hypot(vd, vq) ≤ Umax
Umax = voltage_utilization × Vdc / √3
```

这里用理想两电平逆变器的线性 SVPWM 电压上限；利用系数可显式描述保留的电压余量。电阻项已经计入 `vd`、`vq`，不另从 `Vdc / √3` 中扣一遍 `Rs × Imax`。

### 求解方法

1. 在给定转速和 `id` 后，电流圆和电压约束各给出一个 `iq` 区间。电压区间由电压矢量的正交投影求得，无需二维扫网格。
2. 对每个 `id`，把最省电压的 `iq` 裁入电流区间。由此得到的最小电压是 `id` 的凸函数。先寻它的最小值，再用二分法找可行 `id` 的两端。这一步能找到很窄的交集，而不仅依赖粗网格碰运气。
3. 固定 `id` 时，转矩对 `iq` 是一次函数，比较的最优点在可行区间端点。扫描整个可行 `id` 区间，对采样发现的局部极值再作黄金分割细化，同时比较区间端点。

包络是数值近似，不提供全局误差证书。遇到窄区间或比较精度时，可把 `id_samples` 从 257 加到 1025，比较输出的转矩与约束余量。只声明标准双精度、正常工程数量级下的教学结果。`current+voltage` 表示该工作点的电流与电压都接近上限，不是按转速硬切出的控制区。单独限电压的解析例子放在测试里。

### 输出与限制

- `min_*`、`max_*` 各表示一个**转矩端点**及对应 `id`、`iq`、电流模长、电压模长和贴近的约束，并非在该速度下分别对每个物理量求最大或最小。
- `status=infeasible` 时两个端点均为空，速度和限值仍保留。可行时也可能只有负转矩，程序不会人为把包络补到零。
- 忽略磁饱和、交叉耦合、转矩脉动、动态、温升、逆变器开关损耗和机械损耗。结果是电磁转矩，不能用它独立判断轴端输出、母线回馈或任何设备的安全运行。

## 参考

- MathWorks：[PMSM Constraint Curves and Their Application](https://www.mathworks.com/help/mcb/gs/pmsm-constraint-curves-and-their-application.html)，电流圆、转矩约束与线性 SVPWM 上限。
- MathWorks：[LUT Based PMSM Control Reference](https://www.mathworks.com/help/mcb/ref/lutbasedpmsmcontrolreference.html)，含定子电阻的 dq 电压约束。
- MathWorks：[PMSM Torque Estimator](https://www.mathworks.com/help/mcb/ref/pmsmtorqueestimator.html)，常参数 dq 转矩式。

维护与下一步见 [MAINTAINING.md](MAINTAINING.md)。
