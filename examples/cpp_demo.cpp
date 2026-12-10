// cpp_demo.cpp — 试验台直接链接 C++ 求解库的最小示例。
// 构建： make demo && ./build/cpp_demo
#include "sandbox/sandbox.h"

#include <cstdio>

int main() {
  sandbox::Request req;
  req.n = 128; // 每边格数：32 / 64 / 128
  req.wells[0] = sandbox::WellInput{3.0 / 8.0, 0.5}; // 前井 (3/8, 1/2)
  req.wells[1] = sandbox::WellInput{5.0 / 8.0, 0.5}; // 后井 (5/8, 1/2)

  sandbox::GroupInput g;
  g.target = {3.0, 3.0};       // 两井目标流量
  g.stop_head = {0.95, 0.5};   // 两井停泵水头
  req.groups.push_back(g);

  sandbox::Result res;
  sandbox::Error err;
  if (!sandbox::solve(req, res, err)) {
    std::printf("REJECTED [%s]: %s\n", sandbox::error_code_name(err.code),
                err.message.c_str());
    return 1; // 整单报错：越界 / 贴壁 / 相碰 / 参数非法
  }

  const sandbox::GroupResult &r = res.groups[0];
  std::printf("well1: head=%.6f flow=%.6f mode=%s\n", r.head[0], r.flow[0],
              sandbox::pump_mode_name(r.mode[0]));
  std::printf("well2: head=%.6f flow=%.6f mode=%s\n", r.head[1], r.flow[1],
              sandbox::pump_mode_name(r.mode[1]));
  std::printf("walls west/east/south/north = %.6f %.6f %.6f %.6f\n", r.wall[0],
              r.wall[1], r.wall[2], r.wall[3]);
  std::printf("balance error = %.3e (|err| <= 1e-4)\n", r.balance_error);
  return 0;
}
