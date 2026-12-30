# MCNT — 托卡马克边界中性粒子蒙特卡洛输运程序

> English documentation: [README.md](README.md)

**MCNT**（Monte Carlo Neutral Transport）是由**大连理工大学PSI&APD研究团队**（物理学院等离子体与器壁相互作用及大气压放电研究团队）**边于（Yu Bian）**开发的二维空间/三维速度（2D3V）动理学中性粒子蒙特卡洛输运求解器，面向磁约束聚变装置偏滤器、刮削层及主室真空区中性粒子输运与第一壁侵蚀模拟。

本版本在团队前期二维蒙特卡洛中性粒子输运程序（[Bian et al., *Contrib. Plasma Phys.* **64** (2024) e202300148](https://doi.org/10.1002/ctpp.202300148)）基础上升级发展，主要特性包括：

- **非结构三角形网格（`MeshMode 3`）上的自由程光学厚度输运**：支持经典结构化 SOLPS-ITER（B2 + `fort.33/34/35`）以及宽网格（`GridType wide`）；
- **全粒子历史谱系与多代 CX 追踪**：从靶板再循环、径向边界（`FNIY`）再循环、体复合等原初源完整追踪至物理第一壁撞击；
- **壁面能量–入射角二维统计与钨物理溅射诊断**：通过压缩 HDF5（`D_W_stats.h5`）与 CSV 输出逐壁段通量、能谱/角谱、钨溅射率及分层方差/置信区间；
- **自适应 Neyman 最优分层抽样（`MCMode 1`）**：围绕物理第一壁钨溅射等稀有目标量自动分配各源层粒子历史数。

## 算例准备与运行

本开源仓库**仅包含纯净源码、构建系统、配置模板与完整文档，不附带装置算例与第三方数据库文件**。请按以下四步自行准备数据库与算例：

1. **准备外部数据库（`Inputfile/database/`）**：放入 `amjuel.txt`、`hydhel.txt`、`D_on_W`、`D_W_sputtered.data`（纯 D-on-W 算例可将 `K_Reflect` 设为 `1`，无需旧版 12 个 `Rn_*/RE_*` 表）。详见 [`docs/DATABASE_SETUP.md`](docs/DATABASE_SETUP.md)。
2. **搭建算例目录（`case_input/<你的算例名>/`）**：按经典网格或宽网格要求放置几何、三角形网格、2D 背景场及靶板/边界通量文件。每个文件的**精确路径、表头关键字、列序、单位及网格索引约定**均详见 [`docs/CASE_SETUP_GUIDE.md`](docs/CASE_SETUP_GUIDE.md)。
3. **编写配置文件**：复制 [`config/setting_classical_template.log`](config/setting_classical_template.log)（经典网格）或 [`config/setting_wide_template.log`](config/setting_wide_template.log)（宽网格）并修改路径与网格尺寸。全部参数说明见 [`docs/SETTINGS_REFERENCE.md`](docs/SETTINGS_REFERENCE.md)。
4. **编译与运行（Linux / WSL2 Ubuntu）**：

```bash
sudo apt update && sudo apt install build-essential libhdf5-dev pkg-config
make -j4                                  # 经典网格（默认容量 98x38）
# 或 make WIDE=1 -j4                      # 宽网格版本

./bin/mcnt --version                      # 验证版本
./bin/mcnt --self-test-last-cx-lineage    # 运行内置谱系自检（无需算例）

mkdir -p Outputfile/my_run
export NT_DATABASE_PATH="$(pwd)/Inputfile/database"
OMP_NUM_THREADS=1 ./bin/mcnt config/my_setting.log Outputfile/my_run/
```

输出数据结构与 HDF5 字段说明见 [`docs/OUTPUT_SCHEMA.md`](docs/OUTPUT_SCHEMA.md)。

## 引用

若在科研工作中使用本程序，请引用前置方法论文（亦已写入 [`CITATION.cff`](CITATION.cff)）：

- Y. Bian, Y. Wang, C. Sang, Y. Wu, M. Zhang, and Y. Wang, *Development of Monte Carlo neutral transport code and the application to methane seeding plasma detachment*, Contributions to Plasma Physics **64** (7–8), e202300148 (2024). DOI: [10.1002/ctpp.202300148](https://doi.org/10.1002/ctpp.202300148)

## 作者与许可

- **作者**：Yu Bian（边于），大连理工大学PSI&APD研究团队
- **开源许可**：[MIT License](LICENSE)
