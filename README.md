# Framework-bond orientation ACF

从 VASP XDATCAR 计算 M–O、M–Cl 键的一阶取向自相关函数。每帧采用周期性边界下从中心指向配体的最短向量，归一化后对同一条键在两个时刻的向量做点积。脚本用零填充 FFT 计算各时间差的相关和，按有效时间原点数归一化，再对入选键等权平均。

## 安装与单组计算

建议使用 Python 3.11。绘图环境需要 Arial 字体。输入为含元素名和 Direct 分数坐标的等时间间隔 XDATCAR，也可使用 gzip 压缩文件。

```bash
python -m pip install -r requirements.txt
python framework_bond_acf.py XDATCAR --center Ta --ligand O --time-step 2 --step-skip 100
```

输出在 `Ct_Ta-O/` 中。`mapping.csv` 每行依次为中心和配体在轨迹中的原子编号，从 0 开始。`Ct.csv` 记录滞后帧数、时间（fs 和 ps）、C(t)、有效时间原点数及键数。用 `--out-dir` 为不同轨迹指定不同输出目录。

### 时间参数

- `--time-step` 是 MD 积分步长（fs），`--step-skip` 是相邻保存帧之间的 MD 步数。以上示例帧间隔为 2 × 100 = 200 fs。
- `--origin-stride` 决定时间原点之间相隔多少个保存帧。默认 100，从第 0、100、200… 帧选起点。设为 1 可使用全部有效起点。
- 默认利用整条轨迹，输出大于 0 且小于 20 ps 的滞后时间。示例中共有 99 个点，范围为 0.2–19.8 ps。用 `--lag-stop-ps` 调整上限，或用 `--all-lags --include-zero` 输出全部滞后点。最大滞后时间只有一个有效起点。

### 配位筛选

默认用 CrystalNN 分别识别首末帧配位。只有某中心的全部初始目标配体在末帧仍与该中心配位，才保留这一行初始键。末帧可以增加配体。首末帧筛选可能保留中途断开后又重连的键。

- `--endpoint-filter pair-intersection` 逐键取首末帧交集。
- `--mapping mapping.csv` 直接使用已筛选的无表头配位表，跳过 CrystalNN。
- `--max-bond-length-angstrom` 可另外指定距离阈值（Å），任一保存帧中超出阈值的键都会被剔除。

## 复现 NTP 3:1 的 600 K 计算与绘图

以下批处理对应 10,001 帧、200 fs 帧间隔、总时长 2 ns 的轨迹。自行提供 `XDATCAR_600K`。其他轨迹可用上面的单组命令自定义参数。

```bash
python run_600K.py XDATCAR_600K --out-dir NTP_3_1_600K
python plot_ct_600K.py NTP_3_1_600K
```

批处理对 Ta–Cl、Ta–O、P–O 各筛选一次，复用配位表计算两种时间原点间隔。计算与画图可在不同机器运行，复制整个输出目录即可。

| 汇总文件 | 时间原点 | 滞后范围 |
| --- | --- | --- |
| `Ct_stride1.csv` | 每帧 | 0–2,000 ps |
| `Ct_stride100.csv` | 每 100 帧 | 0–2,000 ps |
| `Ct_Wuzhen_0.2-19.8ps.csv` | 每 100 帧 | 0.2–19.8 ps |

绘图脚本生成全时间范围、前 20 ps 和乌镇参数三张 PNG。绘图区为 4.5 cm × 4.5 cm，字体为 Arial 6 pt，线宽为 0.5 pt，分辨率为 600 dpi。每张 PNG 内嵌对应的完整 Ct 表、实际绘制的滞后帧、配位表和计算参数。

## 回读 PNG 或 PPTX

将原始 PNG 作为图片插入 PPTX，保留 PNG 元数据。下列命令只依赖 Python 标准库。

```bash
python plot_utils.py image NTP_3_1_600K/Ct_600K_Wuzhen.png -o curve.json
python plot_utils.py ppt slides.pptx -o extracted_data
```

PPTX 回读结果中的 `manifest.json` 记录图片所在页和对应 JSON 文件。打开 JSON 的 `data` 字段可获取曲线数据，`metadata` 字段列出绘图和计算参数。
