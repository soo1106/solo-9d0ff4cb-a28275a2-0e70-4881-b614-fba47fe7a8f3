// c_api.cpp — extern "C" ABI 实现
#include "sandbox/c_api.h"
#include "sandbox/sandbox.h"

#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <string>

extern "C" {

const char *sb_version(void) { return SB_API_VERSION; }

void sb_free_string(char *p) { std::free(static_cast<void *>(p)); }

int sb_solve_json(const char *request_json, size_t request_len, char **out_json) {
  if (out_json == nullptr) return 2;
  *out_json = nullptr;
  if (request_json == nullptr && request_len != 0) return 2;

  std::string input;
  if (request_json != nullptr) input.assign(request_json, request_len);

  sandbox::JsonReply reply = sandbox::solve_json_reply(input);
  const std::string &body = reply.body;
  char *buf = static_cast<char *>(std::malloc(body.size() + 1));
  if (buf == nullptr) return 2;
  std::memcpy(buf, body.data(), body.size());
  buf[body.size()] = '\0';
  *out_json = buf;
  return reply.status;
}

int sb_solve(const sb_request *request, sb_result *out) {
  if (request == nullptr || out == nullptr || request->groups == nullptr ||
      out->groups == nullptr) {
    return 2;
  }
  out->error[0] = '\0';

  sandbox::Request req;
  req.n = request->n;
  for (int k = 0; k < 2; ++k) {
    req.wells[k].x = request->wells[k].x;
    req.wells[k].y = request->wells[k].y;
  }
  const int ng = request->ngroups;
  if (ng < 1 || ng > sandbox::kMaxGroups) {
    std::snprintf(out->error, sizeof(out->error), "泵设定组数必须在 1..32 之间");
    return 1;
  }
  req.groups.resize(ng);
  for (int g = 0; g < ng; ++g) {
    for (int k = 0; k < 2; ++k) {
      req.groups[g].target[k] = request->groups[g].target[k];
      req.groups[g].stop_head[k] = request->groups[g].stop_head[k];
    }
  }

  sandbox::Result result;
  sandbox::Error error;
  if (!sandbox::solve(req, result, error)) {
    std::snprintf(out->error, sizeof(out->error), "%s", error.message.c_str());
    return error.code == sandbox::ErrorCode::Internal ? 2 : 1;
  }

  out->n = result.n;
  out->dx = result.dx;
  for (int k = 0; k < 2; ++k) {
    out->center_grid[k][0] = result.center_grid[k][0];
    out->center_grid[k][1] = result.center_grid[k][1];
    for (int q = 0; q < 4; ++q) out->block[k][q] = result.block[k][q];
  }
  out->ngroups = static_cast<int>(result.groups.size());
  for (int g = 0; g < out->ngroups; ++g) {
    const sandbox::GroupResult &src = result.groups[g];
    sb_group_result &dst = out->groups[g];
    for (int k = 0; k < 2; ++k) {
      dst.head[k] = src.head[k];
      dst.flow[k] = src.flow[k];
      dst.mode[k] = src.mode[k];
    }
    for (int w = 0; w < 4; ++w) dst.wall[w] = src.wall[w];
    dst.total_recharge = src.total_recharge;
    dst.total_pumped = src.total_pumped;
    dst.balance_error = src.balance_error;
  }
  return 0;
}

} // extern "C"
