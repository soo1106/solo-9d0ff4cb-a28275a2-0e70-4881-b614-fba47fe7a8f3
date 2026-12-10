# 砂箱双井试算 API（Sandbox Two-Well Darcy Trial API）

按试验员“单井结果设泵、两井同抽可能达不到设定流量”的场景，实现一个
**单位方形砂箱双井稳态二维达西渗流**试算服务：输入两井中心、每边格数
（32 / 64 / 128）与 1～32 组泵设定，逐组返回各井水头、实抽量与四壁各自补水量，
进出总量差 ≤ 1e-4。

核心求解器是零第三方依赖的 **C++17 库**（`cpp/`，提供 C++ API、`extern "C"` ABI
与命令行），HTTP 服务（`service/server.py`，仅用 Python 标准库）通过 ctypes
直接调用该库；服务可用 Docker Compose 一键启动。

---

## 1. 物理与数值模型

- 砂箱为单位正方形 Ω = (0,1)²，渗透系数 K = 1，**四壁水头恒为 1**。
- 两口方井边长 **1/8**（半边长 1/16），井内等水头，井心位于 **1/16 格点**；
  对 N∈{32,64,128}，井块边界与 N×N 网格线严格对齐（井块为 (N/8)×(N/8) 个单元）。
- 控制方程：稳态二维达西渗流 ∇·(K∇h)=0，即 ∇²h=0（K=1）。
- 离散：**单元中心有限体积法（TPFA 五点格式）**。砂-砂面导纳 T=1；
  外墙与井周界面为 Dirichlet 面，相邻单元中心到面距离 Δ/2，面导纳 T=2。
  井边界水头 H_k 为单一未知量（井内等水头）。
- 求解：砂体矩阵为对称正定 M-矩阵，用**几何多重网格预条件 CG（MG-PCG）**求基准场与
  两个单位井头基场，得到 2×2 降深-流量响应矩阵 `Q = C·d`（d = 1−H 为井降深，C 对称正定）。
  多层网格（128→64→32→16→8）按同一有限体积规则逐层重新离散，层间用注入式延拓/求和限制，
  每层阻尼 Jacobi（ω=0.8）V(2,2) 平滑；三个右端（基准场 + 两个井头基场）以**分块 CG**
  一次求解，共享全部网格遍历。128 格约 40～70 次外迭代即收敛到相对残差 1e-13
  （原版逐场 Jacobi-CG 约 345 次/场）。
- 泵控制规则（每组、每井）：
  - H > 停泵水头 S（d < D=1−S）：**足额抽** Q = T（目标流量）；
  - H < S（d > D）：**停抽** Q = 0（井仍为等水头水体，净交换为零，水位由渗流平衡决定）；
  - H = S（d = D）：**临界节流**，Q ∈ [0, T]。
  - 实现上对 2 口井枚举全部 3²=9 种模式（足额/停抽/临界），求解混合线性方程并
    校验不等式，取第一个自洽解；随后由重构场在井周与四壁面直接积分通量。
- 守恒：四壁补水与井抽量使用同一套面通量，离散意义下严格抵消；
  实测官方算例 `balance_error ≈ -8.5e-12`（要求 ≤ 1e-4）。

### 官方算例实测（N=128，井心 (3/8,1/2)、(5/8,1/2)，目标均 3，停泵水头 0.95 与 0.5）

| 井 | 中心 | 停泵水头 | 模式 | 计算水头 | 实抽量 |
|---|---|---|---|---|---|
| 前井（井1） | (0.375, 0.5) | 0.95 | `stopped` 停抽 | **0.783661**（题给区间 0.77～0.81 ✅） | 0 |
| 后井（井2） | (0.625, 0.5) | 0.50 | `threshold` 临界 | 0.500000 | **1.682105**（题给区间 1.57～1.75 ✅） |

四壁补水量（西 x=0 / 东 x=1 / 南 y=0 / 北 y=1）：

```
west=0.306814  east=0.609222  south=0.383034  north=0.383034
合计补水 1.682105 = 两井实抽合计 1.682105，balance = -8.5e-12
```

N=64 / N=32 同算例结果分别为 H₁=0.7847/0.7872、Q₂=1.6734/1.6513，均落在题给区间，
显示良好的网格收敛性。

---

## 2. 目录结构

```
/workspace
├── Dockerfile                  # 多阶段构建：编译 C++ 库 + Python 标准库服务
├── docker-compose.yml          # 一键启动服务（默认宿主 8000 端口）
├── Makefile                    # make / make test / make demo / make example
├── README.md
├── cpp/
│   ├── include/sandbox/
│   │   ├── sandbox.h           # C++ 直接调用 API（sandbox::solve）
│   │   └── c_api.h             # extern "C" ABI（sb_solve_json / sb_solve）
│   ├── src/
│   │   ├── solver.cpp          # 几何校验、有限体积组装、CG、互补枚举、通量
│   │   ├── json_bridge.cpp     # JSON 请求解析（字段别名）与响应序列化
│   │   ├── json_min.hpp        # 零依赖 JSON 解析器
│   │   ├── c_api.cpp           # C ABI 实现
│   │   └── cli.cpp             # sandbox-cli：stdin/文件 -> stdout JSON
│   └── tests/test_solver.cpp  # C++ 回归测试（make test）
├── service/
│   └── server.py               # HTTP API（stdlib http.server + ctypes）
├── tests/
│   └── verify.py               # 端到端验收（CLI + HTTP，纯标准库）
└── examples/
    ├── example_request.json    # 官方算例请求
    ├── multi_groups.json       # 多组/别名字段示例
    └── cpp_demo.cpp            # C++ 库直接调用示例（make demo）
```

---

## 3. 快速开始

### 方式 A：Docker Compose（试验台推荐）

```bash
docker compose up --build
# 服务监听 http://localhost:8000
curl -s http://localhost:8000/healthz
curl -s http://localhost:8000/example
```

如需改宿主端口：`SANDBOX_PORT=18000 docker compose up --build`。

### 方式 B：本机直接运行（需 g++/make 与 python3，无需 pip 安装任何包）

```bash
make                 # 生成 build/libsandbox.so、build/sandbox-cli、build/test_solver
make test            # C++ 回归测试
python3 service/server.py        # 监听 0.0.0.0:8000（可用 PORT/HOST/SB_LIB 覆盖）
python3 tests/verify.py          # 端到端验收（CLI + 起 HTTP 服务打接口）
```

### 方式 C：命令行 / C++ 库直接调用

```bash
# CLI：请求文件或 stdin -> 响应 JSON；退出码 0 成功 / 2 校验错误 / 3 内部错误
./build/sandbox-cli examples/example_request.json
cat examples/example_request.json | ./build/sandbox-cli

# C++ 试验台直接链接静态库：
make demo && ./build/cpp_demo
# 编译自己的驱动：
g++ -std=c++17 -Icpp/include your_driver.cpp build/libsandbox.a -o your_driver
```

C ABI（供 Python ctypes / 其他语言）见 `cpp/include/sandbox/c_api.h`：
`sb_solve_json()`（JSON 进 JSON 出）与结构化的 `sb_solve()`。

---

## 4. HTTP API 契约

### `POST /solve`

> 任意 POST 路径（`/api/solve`、`/api/v1/solve`、`/sandbox/solve` 等）均按同一
> 处理逻辑响应，方便试验台按既有约定调用。`Content-Type: application/json`。

#### 请求体（规范 schema）

```json
{
  "n": 128,
  "wells": [
    { "center": [0.375, 0.5] },
    { "center": [0.625, 0.5] }
  ],
  "groups": [
    { "target": [3.0, 3.0], "stop_head": [0.95, 0.5] }
  ]
}
```

字段说明与兼容别名（解析层全部接受）：

| 规范字段 | 含义 | 接受的别名 |
|---|---|---|
| `n` | 每边格数，仅 32/64/128 | `N`、`grid_cells`、`cells_per_side`、`cells`、`grid_size`、`grid`（可为数字或含 `n/cells` 的对象） |
| `wells` | 恰 2 口井；每项为 `[x,y]` 或 `{"center":[x,y]}` / `{"x":..,"y":..}` | `well_centers`、`centers`、`wells_center`、`two_wells`；坐标键 `center/centre/xy/at/position`、`x/cx`+`y/cy` |
| `groups` | 1～32 组泵设定 | `pump_groups`、`pump_settings`、`group_settings`、`settings`、`cases`、`schedule` |
| `groups[].target` | 两井目标流量，各在 0～5 | `targets`、`target_flow(s)`、`target_rate(s)`、`rates`、`q_target`；也可用 `groups[].wells[2]` 内的 `target/flow/rate` |
| `groups[].stop_head` | 两井停泵水头，各在 0～1 | `stop_heads`、`stop`、`shutoff_head`、`cutoff_head`、`cutoff`、`stop_level`；或逐井 `stop_head/stop/cutoff` |

请求体也允许被 `{"request": {...}}` / `{"payload": {...}}` 包裹。

#### 成功响应（HTTP 200，节选）

```json
{
  "ok": true,
  "schema": "sandbox-solve/v1",
  "n": 128,
  "dx": 0.0078125,
  "wells": [
    {"index": 0, "center": [0.375, 0.5], "center_grid": [48, 64],
     "cell_block": {"i0": 40, "i1": 56, "j0": 56, "j1": 72, "width_cells": 16, "height_cells": 16}},
    {"index": 1, "center": [0.625, 0.5], "center_grid": [80, 64],
     "cell_block": {"i0": 72, "i1": 88, "j0": 56, "j1": 72, "width_cells": 16, "height_cells": 16}}
  ],
  "groups": [
    {
      "index": 0,
      "wells": [
        {"index": 0, "head": 0.783660712599045, "actual_flow": 0.0, "target": 3.0,
         "stop_head": 0.95, "mode_code": 1, "mode": "stopped"},
        {"index": 1, "head": 0.5, "actual_flow": 1.6821047128242, "target": 3.0,
         "stop_head": 0.5, "mode_code": 2, "mode": "threshold"}
      ],
      "heads": [0.783660712599045, 0.5],
      "actual_flows": [0.0, 1.6821047128242],
      "flows": [0.0, 1.6821047128242],
      "wall_recharge": {"west": 0.306814274538539, "east": 0.609221504934388,
                        "south": 0.383034466671357, "north": 0.38303446667139},
      "wall_flows": [0.306814274538539, 0.609221504934388, 0.383034466671357, 0.38303446667139],
      "walls": [0.306814274538539, 0.609221504934388, 0.383034466671357, 0.38303446667139],
      "total_recharge": 1.68210471281567,
      "total_pumped": 1.6821047128242,
      "balance_error": -8.528e-12,
      "balance_abs": 8.528e-12
    }
  ],
  "results": [ /* 与 groups 相同的别名数组 */ ]
}
```

- 四壁数组顺序固定为 **`[west(x=0), east(x=1), south(y=0), north(y=1)]`**
  （即左、右、下、上四壁的补水量，正值表示由墙外流入砂箱）。
- `mode`：`full`（水头高于停泵值，足额抽目标流量）、`stopped`（水头低于停泵值，停抽）、
  `threshold`（水头恰等于停泵值，实抽量在 0～目标之间节流）。`mode_code` 依次为 0/1/2。
- 每组同时给出 `heads`、`actual_flows/flows`、`wall_flows/walls` 等扁平别名，
  便于不同试验台脚本取值；顶层 `results` 是 `groups` 的同义数组。

### 错误响应（整单拒绝，HTTP 400；库内部错误为 500）

```json
{ "ok": false, "error_code": "WELLS_COLLIDING", "code": 15,
  "error": "两口方井相碰或相切（中心距 dx=0.062500, dy=0.000000，方井边长 1/8），整单拒绝" }
```

| `error_code` | 触发条件 |
|---|---|
| `INVALID_JSON` | 请求体不是合法 JSON / 结构无法解析 |
| `INVALID_GRID` | `n` 不是 32、64、128 |
| `INVALID_WELL_CENTER` | 井心坐标缺失或非有限数 |
| `WELL_OUT_OF_BOUNDS` | 方井（含 1/16 半边长）越出 [0,1]² |
| `WELL_TOUCHING_WALL` | 方井任一边与砂箱四壁接触（距离容差 1e-9） |
| `WELLS_COLLIDING` | 两口方井矩形相交或相切（两方向中心距均 ≤ 1/8） |
| `INVALID_GROUPS` | 组数不在 1～32，或组结构非法 |
| `INVALID_TARGET` | 目标流量不在 [0,5] |
| `INVALID_STOP_HEAD` | 停泵水头不在 [0,1] |
| `LIBRARY_NOT_LOADED` / `INTERNAL` | 服务端库加载/求解异常（HTTP 500） |

所有校验在**任何一组求解之前**完成；任一输入非法即整单报错，不返回部分结果。

### curl 示例

```bash
curl -s -X POST http://localhost:8000/solve \
  -H 'Content-Type: application/json' \
  --data @examples/example_request.json | python3 -m json.tool
```

### 其他端点

- `GET /healthz` → `{"ok":true,"service":"sandbox-trial-api","version":"1.0.0","library_loaded":true,...}`
- `GET /` → 接口与 schema 自描述
- `GET /example` → 官方算例请求 JSON

---

## 5. 供试验台直接调用 C++ 求解库

- C++ 头文件：`cpp/include/sandbox/sandbox.h`，入口
  `bool sandbox::solve(const sandbox::Request&, sandbox::Result&, sandbox::Error&)`；
  完整可编译示例见 `examples/cpp_demo.cpp`（`make demo`）。
- C ABI：`cpp/include/sandbox/c_api.h`
  - `int sb_solve_json(const char* json, size_t len, char** out)`：JSON 进/出，
    返回 0/1/2，输出字符串用 `sb_free_string` 释放；
  - `int sb_solve(const sb_request*, sb_result*)`：结构化数组接口。
- 构建产物：`build/libsandbox.so`（含 C ABI）、`build/libsandbox.a`（静态库）、
  `build/sandbox-cli`。HTTP 服务默认按 `SB_LIB` 环境变量 →
  `<repo>/build/libsandbox.so` → `/app/build/libsandbox.so` 顺序加载。

---

## 6. 自检

```bash
make test          # C++ 回归：官方算例区间（N=32/64/128）、守恒、全部报错类、32 组批量
python3 tests/verify.py   # 端到端：CLI 与 HTTP 两条链路、50+ 断言
```

另有 300 个随机请求 / 1268 组设定的参数扫描（随机 N、井位、目标与停泵水头，
含非 1/16 格点中心的对齐回退），全部满足泵规则与 1e-4 守恒。

## 7. 性能、缓存与并发

### 7.1 几何缓存（改泵设定 / 互换井序不再重算网格）

- 求解结果只依赖**对齐后的离散几何**（`n` 与两口井的网格格心）与泵设定。库内维护一个
  进程内 **LRU 几何缓存**（容量 32，线程安全）：首次见到某几何时构建多重网格层次并做
  分块 MG-PCG，随后只保留逐组求解所需的紧凑标量系数（2×2 响应矩阵 `C`、井周/四壁面的
  线性组合系数），场向量与 MG 层次随即释放。
- 因此**只改泵设定**（目标流量/停泵水头）或**互换两口井的输入顺序**（离散几何相同）时
  直接命中缓存，单组仅做 2×2 互补枚举与标量运算，毫秒级返回；新井位才触发网格重建。
- 井序与中心坐标始终按**当次输入**返回；互换井序只交换两个井槽，物理量随井走、数值不变。

### 7.2 并发与内存

- 库内**无可变全局求解状态**：每次调用的 MG 层次、工作向量均为线程局部对象；几何缓存
  自带互斥，可被多线程/多请求安全共享，结果互不串扰。HTTP 服务不再在库外加锁，
  `ThreadingHTTPServer` 的并发请求会真正并行进入求解库。
- 几何构建（含 MG 层次与场向量，单个 N=128 约 3 MiB 瞬态）由计数信号量串行化，
  缓存命中不占许可、仍完全并发；服务启动时通过 `mallopt(M_ARENA_MAX, 1)`（等价
  `MALLOC_ARENA_MAX=1`）限制 glibc 每线程 arena。256 对不同 128 格井位、重复井位与
  非法输入 8 线程混跑下，服务峰值 RSS 约 **27 MiB（≤32 MiB）**，稳态约 22 MiB。

### 7.3 实测性能（同机、相同输入，相对原版）

| 场景 | 原版 | 本版 | 提升 |
|---|---|---|---|
| 新进程连续 16 对不同 128 格井位（CPU 总时） | ≈4.1 s | ≈1.0 s | **≈4×（≤1/4）** |
| 同几何连发 32 次不同泵设定（单组 /solve，CPU 时） | ≈8 s | ≈0.08 s | **≈100×（≤1/20）** |
| 4 路各 4 对新井位并发时，另一路 32 次泵设定 HTTP 耗时 | ≈10.3 s | ≈0.04～0.06 s | **≈165×（≤1/20）** |

- 三档网格（32/64/128）的合法请求，各组水头、实抽量、四壁补水与原版**绝对差 ≤ 5e-11**
  （要求 ≤1e-7），泵状态一致，进出总量差 ≤1e-4；120 个随机请求/78 成功单与多组批量、
  非 1/16 格点对齐、互换井序等场景均逐项比对通过。
- 构建使用 `-O3 -march=native`；数值口径（容差 1e-13、互补枚举优先级与容差、面通量积分）
  与原版保持一致，仅替换线性求解器与增加缓存/并发控制。

## 8. 备注

- 计算为线性 Darcy 模型；32 组共享同一几何的响应矩阵，逐组仅做 2×2 枚举。
- 井心若给在非 1/16 格点上，库按最近 N×N 网格线对齐井块（井边仍与网格面重合），
  几何三查仍按名义边长 1/8 判定；题面算例与常规试验输入均为 1/16 格点。
