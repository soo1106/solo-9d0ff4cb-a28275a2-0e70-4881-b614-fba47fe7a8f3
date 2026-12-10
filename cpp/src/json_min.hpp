// json_min.hpp — 最小 JSON DOM 解析/序列化工具（C++17，无第三方依赖）
// 仅覆盖本服务请求/响应所需的 JSON 子集：对象、数组、字符串、数字、true/false/null。
#ifndef SANDBOX_JSON_MIN_HPP
#define SANDBOX_JSON_MIN_HPP

#include <cstdint>
#include <cstdio>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace jsonmin {

struct Value {
  enum Type { Null, Bool, Number, String, Array, Object } type = Null;
  bool boolean = false;
  double number = 0.0;
  std::string string;
  std::vector<Value> array;
  std::vector<std::pair<std::string, Value>> object;

  const Value *find(const std::string &key) const {
    if (type != Object) return nullptr;
    for (const auto &kv : object)
      if (kv.first == key) return &kv.second;
    return nullptr;
  }
  Value *find(const std::string &key) {
    return const_cast<Value *>(static_cast<const Value *>(this)->find(key));
  }

  double number_or(double fallback) const { return type == Number ? number : fallback; }
  const Value *at(size_t idx) const {
    return (type == Array && idx < array.size()) ? &array[idx] : nullptr;
  }
};

class Parser {
public:
  explicit Parser(const std::string &text) : s_(text) {}

  bool parse(Value &out, std::string &err) {
    skip_ws();
    if (!parse_value(out)) {
      err = "JSON 解析失败，位置 " + std::to_string(pos_);
      return false;
    }
    skip_ws();
    if (pos_ != s_.size()) {
      err = "JSON 末尾有多余字符，位置 " + std::to_string(pos_);
      return false;
    }
    return true;
  }

private:
  const std::string &s_;
  size_t pos_ = 0;

  void skip_ws() {
    while (pos_ < s_.size()) {
      char c = s_[pos_];
      if (c == ' ' || c == '\t' || c == '\n' || c == '\r') ++pos_;
      else break;
    }
  }

  bool consume(char c) {
    skip_ws();
    if (pos_ < s_.size() && s_[pos_] == c) { ++pos_; return true; }
    return false;
  }

  bool parse_value(Value &v) {
    skip_ws();
    if (pos_ >= s_.size()) return false;
    char c = s_[pos_];
    if (c == '{') return parse_object(v);
    if (c == '[') return parse_array(v);
    if (c == '"') { v.type = Value::String; return parse_string(v.string); }
    if (c == 't' || c == 'f') return parse_bool(v);
    if (c == 'n') return parse_null(v);
    return parse_number(v);
  }

  bool parse_object(Value &v) {
    v.type = Value::Object;
    ++pos_; // {
    skip_ws();
    if (consume('}')) return true;
    while (true) {
      skip_ws();
      if (pos_ >= s_.size() || s_[pos_] != '"') return false;
      std::string key;
      if (!parse_string(key)) return false;
      if (!consume(':')) return false;
      Value child;
      if (!parse_value(child)) return false;
      v.object.emplace_back(std::move(key), std::move(child));
      skip_ws();
      if (consume(',')) continue;
      if (consume('}')) return true;
      return false;
    }
  }

  bool parse_array(Value &v) {
    v.type = Value::Array;
    ++pos_; // [
    skip_ws();
    if (consume(']')) return true;
    while (true) {
      Value child;
      if (!parse_value(child)) return false;
      v.array.push_back(std::move(child));
      skip_ws();
      if (consume(',')) continue;
      if (consume(']')) return true;
      return false;
    }
  }

  static void encode_utf8(unsigned cp, std::string &out) {
    if (cp <= 0x7F) out.push_back(static_cast<char>(cp));
    else if (cp <= 0x7FF) {
      out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
      out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
    } else if (cp <= 0xFFFF) {
      out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
      out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
      out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
    } else {
      out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
      out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
      out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
      out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
    }
  }

  bool parse_string(std::string &out) {
    if (pos_ >= s_.size() || s_[pos_] != '"') return false;
    ++pos_;
    while (pos_ < s_.size()) {
      char c = s_[pos_++];
      if (c == '"') return true;
      if (c == '\\') {
        if (pos_ >= s_.size()) return false;
        char e = s_[pos_++];
        switch (e) {
          case '"': out.push_back('"'); break;
          case '\\': out.push_back('\\'); break;
          case '/': out.push_back('/'); break;
          case 'b': out.push_back('\b'); break;
          case 'f': out.push_back('\f'); break;
          case 'n': out.push_back('\n'); break;
          case 'r': out.push_back('\r'); break;
          case 't': out.push_back('\t'); break;
          case 'u': {
            if (pos_ + 4 > s_.size()) return false;
            unsigned cp = 0;
            for (int i = 0; i < 4; ++i) {
              char h = s_[pos_++];
              cp <<= 4;
              if (h >= '0' && h <= '9') cp |= static_cast<unsigned>(h - '0');
              else if (h >= 'a' && h <= 'f') cp |= static_cast<unsigned>(h - 'a' + 10);
              else if (h >= 'A' && h <= 'F') cp |= static_cast<unsigned>(h - 'A' + 10);
              else return false;
            }
            // 代理对
            if (cp >= 0xD800 && cp <= 0xDBFF && pos_ + 6 <= s_.size() &&
                s_[pos_] == '\\' && s_[pos_ + 1] == 'u') {
              pos_ += 2;
              unsigned lo = 0;
              for (int i = 0; i < 4; ++i) {
                char h = s_[pos_++];
                lo <<= 4;
                if (h >= '0' && h <= '9') lo |= static_cast<unsigned>(h - '0');
                else if (h >= 'a' && h <= 'f') lo |= static_cast<unsigned>(h - 'a' + 10);
                else if (h >= 'A' && h <= 'F') lo |= static_cast<unsigned>(h - 'A' + 10);
                else return false;
              }
              if (lo >= 0xDC00 && lo <= 0xDFFF)
                cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
              else return false;
            }
            encode_utf8(cp, out);
            break;
          }
          default: return false;
        }
      } else {
        out.push_back(c);
      }
    }
    return false;
  }

  bool parse_bool(Value &v) {
    if (s_.compare(pos_, 4, "true") == 0) { pos_ += 4; v.type = Value::Bool; v.boolean = true; return true; }
    if (s_.compare(pos_, 5, "false") == 0) { pos_ += 5; v.type = Value::Bool; v.boolean = false; return true; }
    return false;
  }

  bool parse_null(Value &v) {
    if (s_.compare(pos_, 4, "null") == 0) { pos_ += 4; v.type = Value::Null; return true; }
    return false;
  }

  bool parse_number(Value &v) {
    size_t start = pos_;
    if (pos_ < s_.size() && (s_[pos_] == '-' || s_[pos_] == '+')) ++pos_;
    bool any_digit = false;
    while (pos_ < s_.size() && s_[pos_] >= '0' && s_[pos_] <= '9') { ++pos_; any_digit = true; }
    if (pos_ < s_.size() && s_[pos_] == '.') {
      ++pos_;
      while (pos_ < s_.size() && s_[pos_] >= '0' && s_[pos_] <= '9') { ++pos_; any_digit = true; }
    }
    if (pos_ < s_.size() && (s_[pos_] == 'e' || s_[pos_] == 'E')) {
      ++pos_;
      if (pos_ < s_.size() && (s_[pos_] == '+' || s_[pos_] == '-')) ++pos_;
      while (pos_ < s_.size() && s_[pos_] >= '0' && s_[pos_] <= '9') ++pos_;
    }
    if (!any_digit) { pos_ = start; return false; }
    try {
      v.number = std::stod(s_.substr(start, pos_ - start));
    } catch (...) {
      return false;
    }
    v.type = Value::Number;
    return true;
  }
};

inline bool parse(const std::string &text, Value &out, std::string &err) {
  Parser p(text);
  return p.parse(out, err);
}

inline void append_escaped(std::string &out, const std::string &s) {
  out.push_back('"');
  for (char c : s) {
    unsigned char uc = static_cast<unsigned char>(c);
    switch (c) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\b': out += "\\b"; break;
      case '\f': out += "\\f"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default:
        if (uc < 0x20) {
          char buf[8];
          std::snprintf(buf, sizeof(buf), "\\u%04x", uc);
          out += buf;
        } else {
          out.push_back(c); // UTF-8 原样输出
        }
    }
  }
  out.push_back('"');
}

} // namespace jsonmin

#endif // SANDBOX_JSON_MIN_HPP
