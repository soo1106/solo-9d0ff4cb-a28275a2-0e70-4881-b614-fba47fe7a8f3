// json_bridge.cpp — 请求 JSON -> Request（兼容多种常见字段命名）-> 求解 -> 响应 JSON
#include "sandbox/sandbox.h"

#include "json_min.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace sandbox {

namespace {

std::string jnum(double v) {
  if (!std::isfinite(v)) return "null";
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.15g", v);
  return std::string(buf);
}

std::string jstr(const std::string &s) {
  std::string out;
  jsonmin::append_escaped(out, s);
  return out;
}

const jsonmin::Value *find_key(const jsonmin::Value *obj,
                               const std::vector<const char *> &keys) {
  if (!obj || obj->type != jsonmin::Value::Object) return nullptr;
  for (const char *k : keys) {
    const jsonmin::Value *v = obj->find(k);
    if (v) return v;
  }
  return nullptr;
}

bool as_number(const jsonmin::Value *v, double &out) {
  if (!v) return false;
  if (v->type == jsonmin::Value::Number && std::isfinite(v->number)) {
    out = v->number;
    return true;
  }
  // 兼容 "128" / "3.0" 这类字符串数字
  if (v->type == jsonmin::Value::String && !v->string.empty()) {
    const char *s = v->string.c_str();
    char *end = nullptr;
    double x = std::strtod(s, &end);
    while (end && *end != '\0' && (*end == ' ' || *end == '\t' || *end == '\n' ||
                                   *end == '\r'))
      ++end;
    if (end != s && end && *end == '\0' && std::isfinite(x)) {
      out = x;
      return true;
    }
  }
  return false;
}

bool read_pair(const jsonmin::Value *v, double &a, double &b) {
  if (!v) return false;
  if (v->type == jsonmin::Value::Array && v->array.size() >= 2)
    return as_number(v->at(0), a) && as_number(v->at(1), b);
  if (v->type == jsonmin::Value::Object) {
    if (as_number(v->find("0"), a) && as_number(v->find("1"), b)) return true;
    const char *ka[] = {"x", "cx", "center_x", "x0", "first"};
    const char *kb[] = {"y", "cy", "center_y", "y0", "second"};
    for (const char *ka_ : ka)
      for (const char *kb_ : kb) {
        double aa, bb;
        if (as_number(v->find(ka_), aa) && as_number(v->find(kb_), bb)) {
          a = aa; b = bb; return true;
        }
      }
  }
  return false;
}

// 解析两个一组的数值（数组或 {"a":..,"b":..} 对象）
bool read_pair_keys(const jsonmin::Value *obj,
                    const std::vector<const char *> &keys, double &a, double &b) {
  const jsonmin::Value *v = find_key(obj, keys);
  return read_pair(v, a, b);
}

bool parse_request(const jsonmin::Value &root, Request &req,
                   ErrorCode &ec, std::string &message) {
  const jsonmin::Value *r = &root;
  // 允许 {"request": {...}} / {"payload": {...}} 包裹
  if (root.type == jsonmin::Value::Object &&
      find_key(&root, {"n", "grid_cells", "cells_per_side", "wells", "well_centers",
                       "groups", "pump_groups"}) == nullptr) {
    const jsonmin::Value *wrap = find_key(&root, {"request", "payload", "body", "input"});
    if (wrap && wrap->type == jsonmin::Value::Object) r = wrap;
  }

  // ---- 每边格数 ----
  const jsonmin::Value *nv =
      find_key(r, {"n", "N", "grid_cells", "cells_per_side", "cells", "grid_size", "grid"});
  if (nv) {
    double nval = 0.0;
    if (nv->type == jsonmin::Value::Object) {
      const jsonmin::Value *inner =
          find_key(nv, {"n", "cells_per_side", "cells", "grid_cells", "size"});
      if (inner && as_number(inner, nval)) req.n = static_cast<int>(std::llround(nval));
    } else if (as_number(nv, nval)) {
      req.n = static_cast<int>(std::llround(nval));
    }
  }

  // ---- 两井中心 ----
  const jsonmin::Value *wv =
      find_key(r, {"wells", "well_centers", "centers", "wells_center", "two_wells", "well"});
  if (!wv || wv->type != jsonmin::Value::Array || wv->array.size() < 2) {
    ec = ErrorCode::InvalidJson;
    message = "请求缺少两井中心：需要 \"wells\": [[x1,y1],[x2,y2]] 或 [{\"center\":[x,y]}, ...]";
    return false;
  }
  for (int k = 0; k < 2; ++k) {
    double x = 0.0, y = 0.0;
    const jsonmin::Value *elem = wv->at(static_cast<size_t>(k));
    if (!read_pair(elem, x, y)) {
      // 对象形式且坐标在 x/y 键上
      if (elem->type == jsonmin::Value::Object) {
        if (!read_pair_keys(elem, {"center", "centre", "xy", "at", "position", "pos"}, x, y) &&
            !(as_number(find_key(elem, {"x", "cx"}), x) &&
              as_number(find_key(elem, {"y", "cy"}), y))) {
          ec = ErrorCode::InvalidWellCenter;
          message = "第 " + std::to_string(k + 1) + " 井中心无法解析为 [x,y] 数值对";
          return false;
        }
      } else {
        ec = ErrorCode::InvalidWellCenter;
        message = "第 " + std::to_string(k + 1) + " 井中心无法解析为 [x,y] 数值对";
        return false;
      }
    }
    req.wells[k].x = x;
    req.wells[k].y = y;
  }

  // ---- 泵设定组 ----
  const jsonmin::Value *gv = find_key(
      r, {"groups", "pump_groups", "pump_settings", "group_settings", "settings", "cases",
          "pump_sets", "pump_configs", "schedule", "pumps", "trials", "scenarios"});
  if (!gv || gv->type != jsonmin::Value::Array || gv->array.empty()) {
    ec = ErrorCode::InvalidGroups;
    message = "请求缺少泵设定组 \"groups\"（1..32 组）";
    return false;
  }
  if (gv->array.size() > kMaxGroups) {
    ec = ErrorCode::InvalidGroups;
    message = "泵设定组数最多 32，收到 " + std::to_string(gv->array.size());
    return false;
  }
  req.groups.clear();
  for (size_t gi = 0; gi < gv->array.size(); ++gi) {
    const jsonmin::Value *g = gv->at(gi);
    if (!g || g->type != jsonmin::Value::Object) {
      ec = ErrorCode::InvalidGroups;
      message = "第 " + std::to_string(gi + 1) + " 组泵设定必须是对象";
      return false;
    }
    GroupInput grp;
    bool got_target = read_pair_keys(
        g, {"target", "targets", "target_flow", "target_flows", "target_rate", "target_rates",
            "rates", "q_target", "target_flow_rates", "pump_targets", "target_q", "q",
            "pump_rates", "flows"},
        grp.target[0], grp.target[1]);
    bool got_stop = read_pair_keys(
        g, {"stop_head", "stop_heads", "stop", "shutoff_head", "shutoff", "cutoff_head",
            "cutoff", "stop_head_values", "pump_stop_head", "stop_water_head", "stop_level",
            "cutoff_level"},
        grp.stop_head[0], grp.stop_head[1]);

    // 兼容 {"wells":[{"target":..,"stop_head":..}, ...]} 的逐井写法
    const jsonmin::Value *gw = g->find("wells");
    if (gw && gw->type == jsonmin::Value::Array && gw->array.size() >= 2) {
      for (int k = 0; k < 2; ++k) {
        const jsonmin::Value *wo = gw->at(static_cast<size_t>(k));
        if (wo && wo->type == jsonmin::Value::Object) {
          if (!got_target) {
            double tv = 0.0;
            if (as_number(find_key(wo, {"target", "target_flow", "flow", "rate", "q", "q_target"}),
                          tv))
              grp.target[k] = tv;
          }
          if (!got_stop) {
            double sv = 0.0;
            if (as_number(find_key(wo, {"stop_head", "stop", "cutoff", "shutoff_head", "stop_level"}),
                          sv))
              grp.stop_head[k] = sv;
          }
        }
      }
      got_target = true;
      got_stop = true;
    }
    if (!got_target) {
      ec = ErrorCode::InvalidTarget;
      message = "第 " + std::to_string(gi + 1) + " 组缺少各井目标流量（长度 2 的数值数组，范围 0..5）";
      return false;
    }
    if (!got_stop) {
      ec = ErrorCode::InvalidStopHead;
      message = "第 " + std::to_string(gi + 1) + " 组缺少各井停泵水头（长度 2 的数值数组，范围 0..1）";
      return false;
    }
    req.groups.push_back(grp);
  }
  return true;
}

std::string error_body(ErrorCode code, const std::string &message) {
  std::string b;
  b += "{\"ok\":false,\"status\":\"error\",\"error_code\":\"";
  b += error_code_name(code);
  b += "\",\"code\":" + std::to_string(static_cast<int>(code));
  b += ",\"error\":" + jstr(message) + "}";
  return b;
}

std::string success_body(const Request &req, const Result &res) {
  std::string b;
  b += "{\"ok\":true,\"status\":\"ok\",\"service\":\"sandbox-trial-api\",\"schema\":\"sandbox-solve/v1\",";
  b += "\"n\":" + std::to_string(res.n) + ",\"cells_per_side\":" + std::to_string(res.n) +
       ",\"dx\":" + jnum(res.dx) + ",";
  b += "\"constants\":{\"box_size\":1.0,\"wall_head\":1.0,\"conductivity\":1.0,"
       "\"well_side\":0.125,\"well_half_side\":0.0625},";
  b += "\"walls_order\":[\"west(x=0)\",\"east(x=1)\",\"south(y=0)\",\"north(y=1)\"],";

  b += "\"wells\":[";
  for (int k = 0; k < kWellCount; ++k) {
    if (k) b += ",";
    const auto &cg = res.center_grid[k];
    const auto &blk = res.block[k];
    b += "{\"index\":" + std::to_string(k) +
         ",\"center\":[" + jnum(req.wells[k].x) + "," + jnum(req.wells[k].y) + "]"
         ",\"center_grid\":[" + std::to_string(cg[0]) + "," + std::to_string(cg[1]) + "]"
         ",\"cell_block\":{\"i0\":" + std::to_string(blk[0]) +
         ",\"i1\":" + std::to_string(blk[1]) + ",\"j0\":" + std::to_string(blk[2]) +
         ",\"j1\":" + std::to_string(blk[3]) +
         ",\"width_cells\":" + std::to_string(blk[1] - blk[0]) +
         ",\"height_cells\":" + std::to_string(blk[3] - blk[2]) + "}}";
  }
  b += "],";

  auto group_json = [&](size_t gi) -> std::string {
    const GroupResult &g = res.groups[gi];
    const GroupInput &gin = req.groups[gi];
    std::string s;
    s += "{\"index\":" + std::to_string(gi) + ",\"wells\":[";
    for (int k = 0; k < kWellCount; ++k) {
      if (k) s += ",";
      s += "{\"index\":" + std::to_string(k) +
           ",\"head\":" + jnum(g.head[k]) +
           ",\"actual_flow\":" + jnum(g.flow[k]) +
           ",\"flow\":" + jnum(g.flow[k]) +
           ",\"target\":" + jnum(gin.target[k]) +
           ",\"stop_head\":" + jnum(gin.stop_head[k]) +
           ",\"mode_code\":" + std::to_string(g.mode[k]) +
           ",\"mode\":" + jstr(pump_mode_name(g.mode[k])) + "}";
    }
    s += "],";
    s += "\"heads\":[" + jnum(g.head[0]) + "," + jnum(g.head[1]) + "],";
    s += "\"actual_flows\":[" + jnum(g.flow[0]) + "," + jnum(g.flow[1]) + "],";
    s += "\"flows\":[" + jnum(g.flow[0]) + "," + jnum(g.flow[1]) + "],";
    s += "\"wall_recharge\":{\"west\":" + jnum(g.wall[0]) +
         ",\"east\":" + jnum(g.wall[1]) +
         ",\"south\":" + jnum(g.wall[2]) +
         ",\"north\":" + jnum(g.wall[3]) + "},";
    s += "\"wall_flows\":[" + jnum(g.wall[0]) + "," + jnum(g.wall[1]) + "," +
         jnum(g.wall[2]) + "," + jnum(g.wall[3]) + "],";
    s += "\"walls\":[" + jnum(g.wall[0]) + "," + jnum(g.wall[1]) + "," +
         jnum(g.wall[2]) + "," + jnum(g.wall[3]) + "],";
    s += "\"total_recharge\":" + jnum(g.total_recharge) +
         ",\"total_pumped\":" + jnum(g.total_pumped) +
         ",\"balance_error\":" + jnum(g.balance_error) +
         ",\"balance_abs\":" + jnum(std::fabs(g.balance_error)) + "}";
    return s;
  };

  b += "\"groups\":[";
  for (size_t gi = 0; gi < res.groups.size(); ++gi) {
    if (gi) b += ",";
    b += group_json(gi);
  }
  b += "],\"results\":[";
  for (size_t gi = 0; gi < res.groups.size(); ++gi) {
    if (gi) b += ",";
    b += group_json(gi);
  }
  b += "]}";
  return b;
}

} // namespace

JsonReply solve_json_reply(const std::string &request_json) {
  jsonmin::Value root;
  std::string parse_err;
  if (!jsonmin::parse(request_json, root, parse_err))
    return {1, error_body(ErrorCode::InvalidJson, "请求 JSON 解析失败：" + parse_err)};

  Request req;
  ErrorCode ec = ErrorCode::Ok;
  std::string msg;
  if (!parse_request(root, req, ec, msg)) return {1, error_body(ec, msg)};

  Result res;
  Error err;
  if (!solve(req, res, err)) {
    const int status = (err.code == ErrorCode::Internal) ? 2 : 1;
    return {status, error_body(err.code, err.message)};
  }
  return {0, success_body(req, res)};
}

std::string solve_json(const std::string &request_json) {
  return solve_json_reply(request_json).body;
}

} // namespace sandbox
