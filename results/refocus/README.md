# 同冻结模型对的增量价值审计

[科学裁决](../../SCIENTIFIC_GO_NO_GO.md) · [假说](../../SCIENTIFIC_HYPOTHESIS.md) · [完整协议](../../PRIMARY_EXPERIMENT_PROTOCOL.md)

远端协议版本 8b1212d915d8bbd2c8cf4cc3939dfbcd70fc3466，模型与单位输出 2bd123d80044e01bd9aa1a58a8ef262abf4c6e9e。signs.csv 是随裁决提交的事后汇总。逐折影响和符号汇总均未触发重拟合。使用 Python 3.12.16，在独立检出目录的仓库根目录运行。使用者须自行取得原始文件，入参按 BOF、Hall、Zenodo 排列。重新运行会在该检出目录生成缓存和同名结果。

```bash
python -m pip install -r scripts/requirements-refocus.txt
bash scripts/reproduce_refocus.sh "$BOF_ZIP" "$HALL_CSV" "$ZENODO_ZIP"
```

本轮直接复用相同 BOF 原始压缩包产生的十炉缓存。源代码与归档 prepare.py、run.py 哈希相符，重新读取原始光谱并逐元素核对气体值。缓存中历史离线平滑和时滞估计不作特征。脚本从头重建缓存。没有原始数据时可以用以下命令在新检出中重算汇总，不重新训练。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
python scripts/refocus_summary.py
python scripts/refocus_patterns.py
python -m pytest -q scripts/test_refocus.py scripts/test_revision.py
```

## 读取顺序

1. manifest.json 记录原始文件、协议、拟合代码和依赖哈希以及运行环境。分折和重采样种子为 20261208，XGBoost 为 320。实验方案已知历史结果，属于回顾性检验。
2. units.csv.gz 是 14,392 行计分记录。每行对应冻结对、测试单位、气体与阶段。stage=-1 为整炉或整工况，0/1/2 为氧耗分段，不能重复累加。train 为训练炉列表。Zenodo 的 unit 是按三元工况排序后的零基索引，同折外四组 SET1 训练，SET2 不参与拟合。单一工况的 R² 无定义，留空。未复制原始传感器序列。
3. summary.csv 是 176 组 BOF 加 4 组复测。BC 为 6B→6C，CB 为反向。full 保留所有炉，omit57 先剔除 6C02057 再执行整个流程。loho 是源域逐炉留出，hold 固定前半训练，group 为完整工况分折。BOF 的 raw 仍经过公共网格，grid 额外掩码，SNV/MSC/SG 基于掩码网格。Zenodo 的 raw 不插值。两数据集不合并损失。
4. rb/rf 是基础及增强 MSE，rmseb/rmsef 和 r2b/r2f 是对应 RMSE、R²。后缀 S/T 为源与目标。D 为增益，G 为相对增益，half 为半幅增益，A、Q、cos、scale 见假说。T=DT−DS，align=2(AT−AS)，energy=QS−QT。driver 只比较两个加数，opposing 指相互抵消。pattern 属样本描述。rho 空白表示不满足协议门槛。lo/hi 为固定已拟合模型、重采样独立单位所得的 95% 百分位端点，不能当作训练总体置信保证。gates.csv 单列四个正式比较，上下界裁回物理范围，后续假说未过前置条件也记为 False。
5. stage_mix.csv 的 equal 为三个阶段的等权敏感性。influence.csv 中 S、T 为每个留出折的两域得分，otherS、otherT 仅从折均值中去掉这一折。signs.csv 的 cells 是模型折与目标炉的组合数，不能充当样本量。这两项均为事后诊断。
6. metrology.csv 中 saturated、frac 对应完整通道读数，rows_clipped 是计分所用发布行中存在饱和的比例。repeat.csv 按工况记录谱形相关和平均强度比。Hall 见 hall.json、hall_groups.csv 和 hall_days.csv。重复编号、同一节点多通道以及缺少独立校准限制了证据资格。
7. prefix.csv 记录 1,496 次特征与预测中点截断比较，最大绝对偏差 1.4211e−14。这里对已生成的工艺特征取前缀，逐行光谱变换按前缀重算。原始氧耗在线处理另由 prepare.py 做前缀断言。不能据此保证传感器真实物理同步。

## 运行核验

首次测试时 pandas 的 align 方法与列同名，记账断言访问方法导致 TypeError。测试改为按列名索引，拟合和计分值未改变。五项新增测试和四项旧修订测试合计 9 项通过。覆盖文件与分组、同一基准、单位权重、两种损失恒等式、门控及旧数值回归。该记录不涵盖全部历史研究分支的环境检查。
