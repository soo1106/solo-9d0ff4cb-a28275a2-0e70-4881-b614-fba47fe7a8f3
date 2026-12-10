// cli.cpp — 命令行入口：从文件参数或 stdin 读取请求 JSON，向 stdout 输出响应 JSON。
// 退出码：0 成功；2 请求/校验错误；3 内部错误；64 用法/读文件错误。
#include "sandbox/c_api.h"

#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

int main(int argc, char **argv) {
  std::string input;
  if (argc >= 2) {
    std::ifstream in(argv[1], std::ios::binary);
    if (!in) {
      std::fprintf(stderr, "无法打开请求文件: %s\n", argv[1]);
      return 64;
    }
    std::ostringstream ss;
    ss << in.rdbuf();
    input = ss.str();
  } else {
    std::ostringstream ss;
    ss << std::cin.rdbuf();
    input = ss.str();
  }

  char *out = nullptr;
  int status = sb_solve_json(input.c_str(), input.size(), &out);
  if (out != nullptr) {
    std::fwrite(out, 1, std::strlen(out), stdout);
    std::fputc('\n', stdout);
    sb_free_string(out);
  } else {
    std::fprintf(stderr, "求解库未返回结果（status=%d）\n", status);
    return 3;
  }
  if (status == 0) return 0;
  return status == 1 ? 2 : 3;
}
