// test_solver.cpp — 核心库回归测试：官方算例区间、水量守恒、整单校验、多组批量
#include "sandbox/sandbox.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>

using namespace sandbox;

static int g_failures = 0;

#define CHECK(cond, msg)                                                                          \
  do {                                                                                           \
    if (!(cond)) {                                                                               \
      std::cerr << "  FAIL: " << msg << "  (" << __FILE__ << ":" << __LINE__ << ")\n";           \
      ++g_failures;                                                                              \
    }                                                                                            \
  } while (0)

static Request official_request(int n) {
  Request req;
  req.n = n;
  req.wells[0] = WellInput{3.0 / 8.0, 0.5};
  req.wells[1] = WellInput{5.0 / 8.0, 0.5};
  GroupInput g;
  g.target = {3.0, 3.0};
  g.stop_head = {0.95, 0.5};
  req.groups.push_back(g);
  return req;
}

static void check_official_case(int n) {
  std::cout << "[case] official example N=" << n << "\n";
  Request req = official_request(n);
  Result res;
  Error err;
  bool ok = solve(req, res, err);
  CHECK(ok, ("solve failed: " + err.message).c_str());
  if (!ok) return;
  CHECK(res.groups.size() == 1, "one group result");
  const GroupResult &g = res.groups[0];

  std::printf("  H1=%.6f H2=%.6f Q1=%.6f Q2=%.6f\n", g.head[0], g.head[1], g.flow[0],
              g.flow[1]);
  std::printf("  walls W=%.6f E=%.6f S=%.6f N=%.6f bal=%.3e\n", g.wall[0], g.wall[1],
              g.wall[2], g.wall[3], g.balance_error);
  std::printf("  modes=%d,%d\n", g.mode[0], g.mode[1]);

  // 题面给定的 128 格验收区间（我们的离散在 32/64 也应落在其中）
  CHECK(g.head[0] >= 0.77 - 1e-9 && g.head[0] <= 0.81 + 1e-9,
        "front well head in [0.77,0.81], got " + std::to_string(g.head[0]));
  CHECK(g.flow[1] >= 1.57 - 1e-9 && g.flow[1] <= 1.75 + 1e-9,
        "rear well flow in [1.57,1.75], got " + std::to_string(g.flow[1]));
  CHECK(std::fabs(g.flow[0]) < 1e-6, "front well stopped (Q1~0)");
  CHECK(g.mode[0] == static_cast<int>(PumpMode::Stopped), "front mode=stopped");
  CHECK(std::fabs(g.head[1] - 0.5) < 1e-6, "rear head at stop head 0.5");
  CHECK(g.mode[1] == static_cast<int>(PumpMode::Threshold), "rear mode=threshold");
  CHECK(std::fabs(g.balance_error) <= 1e-4,
        "balance |err|<=1e-4, got " + std::to_string(g.balance_error));
  CHECK(std::fabs(g.wall[2] - g.wall[3]) < 1e-8, "south==north by symmetry");
  const double wall_sum = g.wall[0] + g.wall[1] + g.wall[2] + g.wall[3];
  const double q_sum = g.flow[0] + g.flow[1];
  CHECK(std::fabs(wall_sum - q_sum) <= 1e-4, "wall sum == pump sum");
  for (double w : g.wall) CHECK(w >= -1e-10, "wall recharge non-negative");
}

static void check_validation() {
  std::cout << "[case] validation errors (whole order rejected)\n";
  auto expect_error = [](Request req, ErrorCode expected, const std::string &label) {
    Result res;
    Error err;
    bool ok = solve(req, res, err);
    CHECK(!ok, label + ": should be rejected");
    CHECK(err.code == expected,
          label + ": expected code " + std::string(error_code_name(expected)) + ", got " +
              error_code_name(err.code) + " (" + err.message + ")");
  };

  // 越界：井心太靠外
  {
    Request r = official_request(128);
    r.wells[0] = WellInput{0.02, 0.5}; // 左缘 0.02-1/16 < 0
    expect_error(r, ErrorCode::WellOutOfBounds, "out-of-bounds x");
  }
  {
    Request r = official_request(128);
    r.wells[1] = WellInput{0.5, 0.99}; // 上缘 >1
    expect_error(r, ErrorCode::WellOutOfBounds, "out-of-bounds y");
  }
  // 贴壁：井心在 1/16 格点 => 井边恰好落在墙线上
  {
    Request r = official_request(128);
    r.wells[0] = WellInput{1.0 / 16.0, 0.5};
    expect_error(r, ErrorCode::WellTouchingWall, "touching west wall");
  }
  {
    Request r = official_request(64);
    r.wells[1] = WellInput{0.5, 15.0 / 16.0};
    expect_error(r, ErrorCode::WellTouchingWall, "touching north wall");
  }
  // 相碰：两井 x 间距 1/16 < 边长 1/8（矩形重叠）
  {
    Request r = official_request(128);
    r.wells[0] = WellInput{3.0 / 8.0, 0.5};
    r.wells[1] = WellInput{3.0 / 8.0 + 1.0 / 16.0, 0.5};
    expect_error(r, ErrorCode::WellsColliding, "overlapping wells");
  }
  // 相切也算相碰：中心距恰为 1/8
  {
    Request r = official_request(128);
    r.wells[1] = WellInput{3.0 / 8.0 + 1.0 / 8.0, 0.5};
    expect_error(r, ErrorCode::WellsColliding, "touching wells");
  }
  // 非法格数
  {
    Request r = official_request(48);
    expect_error(r, ErrorCode::InvalidGrid, "bad N=48");
  }
  {
    Request r = official_request(0);
    expect_error(r, ErrorCode::InvalidGrid, "bad N=0");
  }
  // 组数越界
  {
    Request r = official_request(128);
    r.groups.clear();
    expect_error(r, ErrorCode::InvalidGroups, "zero groups");
  }
  {
    Request r = official_request(128);
    r.groups.resize(33);
    expect_error(r, ErrorCode::InvalidGroups, "33 groups");
  }
  // 目标流量 / 停泵水头越界
  {
    Request r = official_request(128);
    r.groups[0].target[0] = 5.01;
    expect_error(r, ErrorCode::InvalidTarget, "target >5");
  }
  {
    Request r = official_request(128);
    r.groups[0].target[1] = -0.1;
    expect_error(r, ErrorCode::InvalidTarget, "target <0");
  }
  {
    Request r = official_request(128);
    r.groups[0].stop_head[0] = 1.01;
    expect_error(r, ErrorCode::InvalidStopHead, "stop >1");
  }
  {
    Request r = official_request(128);
    r.groups[0].stop_head[1] = -0.01;
    expect_error(r, ErrorCode::InvalidStopHead, "stop <0");
  }
  // 非有限坐标
  {
    Request r = official_request(128);
    r.wells[0].x = std::nan("");
    expect_error(r, ErrorCode::InvalidWellCenter, "NaN center");
  }
}

static void check_multi_groups_and_zero() {
  std::cout << "[case] 32 groups batch + zero targets\n";
  Request req;
  req.n = 64;
  req.wells[0] = WellInput{0.25, 0.5};
  req.wells[1] = WellInput{0.75, 0.5};
  for (int i = 0; i < 32; ++i) {
    GroupInput g;
    g.target = {static_cast<double>(i % 6), static_cast<double>((i + 2) % 6)};
    g.stop_head = {0.05 + 0.03 * (i % 10), 0.1 + 0.02 * (i % 5)};
    req.groups.push_back(g);
  }
  Result res;
  Error err;
  bool ok = solve(req, res, err);
  CHECK(ok, ("32 groups solve failed: " + err.message).c_str());
  if (!ok) return;
  CHECK(res.groups.size() == 32, "32 results");
  for (size_t i = 0; i < res.groups.size(); ++i) {
    const GroupResult &g = res.groups[i];
    CHECK(std::fabs(g.balance_error) <= 1e-4,
          "group " + std::to_string(i) + " balance " + std::to_string(g.balance_error));
    for (double h : g.head) CHECK(h >= -1e-6 && h <= 1.0 + 1e-6, "head in [0,1]");
    for (double q : g.flow) CHECK(q >= -1e-8 && q <= 5.0 + 1e-6, "flow in [0,5]");
  }

  // 目标全 0：不应抽水，全场水头 1，四壁补水 0
  Request z = official_request(128);
  z.groups[0].target = {0.0, 0.0};
  z.groups[0].stop_head = {0.0, 0.0};
  Result zr;
  Error ze;
  CHECK(solve(z, zr, ze), "zero-target solve");
  if (zr.groups.size()) {
    const GroupResult &g = zr.groups[0];
    CHECK(std::fabs(g.flow[0]) < 1e-8 && std::fabs(g.flow[1]) < 1e-8, "zero flows");
    CHECK(std::fabs(g.head[0] - 1.0) < 1e-6 && std::fabs(g.head[1] - 1.0) < 1e-6,
          "heads = 1");
    CHECK(std::fabs(g.wall[0]) < 1e-6 && std::fabs(g.wall[1]) < 1e-6 &&
              std::fabs(g.wall[2]) < 1e-6 && std::fabs(g.wall[3]) < 1e-6,
          "walls zero");
  }
}

int main() {
  check_official_case(128);
  check_official_case(64);
  check_official_case(32);
  check_validation();
  check_multi_groups_and_zero();
  if (g_failures == 0) {
    std::cout << "\nALL C++ TESTS PASSED\n";
    return 0;
  }
  std::cerr << "\n" << g_failures << " CHECK(S) FAILED\n";
  return 1;
}
