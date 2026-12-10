// sandbox/c_api.h — 稳定的 extern "C" ABI，供 Python ctypes / 其他 C/C++ 试验台直接调用
#ifndef SANDBOX_C_API_H
#define SANDBOX_C_API_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define SB_API_VERSION "1.0.0"

/*
 * JSON 接口（推荐）：
 *   request_json  : 请求体 UTF-8 JSON（schema 见 README / examples/example_request.json）
 *   request_len   : 请求体字节数
 *   out_json      : 输出，返回 malloc 分配的 NUL 结尾 JSON 字符串，
 *                   调用方必须用 sb_free_string 释放
 * 返回值 status：0 = 求解成功（JSON 中 "ok":true）；
 *                1 = 请求/校验错误（JSON 中 "ok":false，HTTP 映射 400）；
 *                2 = 库内部错误（HTTP 映射 500）。
 * 无论何种返回值，只要 out_json 被写入就需要 sb_free_string。
 */
int sb_solve_json(const char *request_json, size_t request_len, char **out_json);
void sb_free_string(char *p);
const char *sb_version(void);

/*
 * 结构化接口（供 C++ 试验台直接链接 libsandbox）：
 * 调用方负责分配 out->groups 数组（容量至少 req->ngroups）。
 * 返回 0 成功；非 0 失败且 out->error 填中文原因。
 */
typedef struct {
  double x;
  double y;
} sb_point;

typedef struct {
  double target[2];    /* 各井目标流量 0..5 */
  double stop_head[2]; /* 各井停泵水头 0..1 */
} sb_group;

typedef struct {
  int n;                 /* 32 / 64 / 128 */
  sb_point wells[2];     /* 两井中心 */
  int ngroups;           /* 1..32 */
  const sb_group *groups;
} sb_request;

typedef struct {
  double head[2];           /* 各井水头 */
  double flow[2];           /* 各井实抽量 */
  double wall[4];           /* 西/东/南/北 四壁补水量 */
  double total_recharge;
  double total_pumped;
  double balance_error;     /* total_recharge - total_pumped */
  int mode[2];              /* 0=足额 full, 1=停抽 stopped, 2=临界 threshold */
} sb_group_result;

typedef struct {
  int n;
  double dx;
  int center_grid[2][2];
  int block[2][4]; /* i0,i1,j0,j1 */
  int ngroups;
  sb_group_result *groups; /* 调用方分配，容量 >= ngroups */
  char error[256];
} sb_result;

int sb_solve(const sb_request *request, sb_result *out);

#ifdef __cplusplus
}
#endif

#endif /* SANDBOX_C_API_H */
