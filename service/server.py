#!/usr/bin/env python3
"""砂箱双井试算 API —— 仅用 Python 标准库的 HTTP 服务，通过 ctypes 直接调用
C++ 求解库 libsandbox.so（同一套核心数值与校验逻辑）。

启动：
    make
    python3 service/server.py            # 默认 0.0.0.0:8000
    PORT=8080 SB_LIB=./build/libsandbox.so python3 service/server.py

接口：
    GET  /healthz   健康检查
    GET  /           接口说明
    GET  /example    官方算例请求 JSON
    POST /solve      试算（也兼容 /api/solve、/api/v1/solve 等任意 POST 路径）
请求/响应 schema 见 README.md 与 examples/example_request.json。
"""
from __future__ import annotations

import ctypes
import json
import os
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
MAX_BODY_BYTES = 4 * 1024 * 1024  # 32 组设定的请求远小于此


def _constrain_malloc_arenas() -> None:
    """高并发下 glibc 会为每个线程建立独立 malloc arena 并保留空闲堆页，推高峰值 RSS。
    这里把 arena 数限制为 1（等价于 MALLOC_ARENA_MAX=1），使并发内存占用有界。
    必须在大量分配之前调用；环境变量 MALLOC_ARENA_MAX 若已设置则以其为准。"""
    if os.environ.get("MALLOC_ARENA_MAX"):
        return
    try:
        libc = ctypes.CDLL("libc.so.6")
        # M_ARENA_MAX = -8（glibc mallopt 参数）
        libc.mallopt.argtypes = [ctypes.c_int, ctypes.c_int]
        libc.mallopt.restype = ctypes.c_int
        libc.mallopt(-8, 1)
    except (OSError, AttributeError):
        pass  # 非 glibc 平台无此接口，忽略


_constrain_malloc_arenas()


class SandboxLib:
    """libsandbox.so 的薄 ctypes 封装（JSON ABI）。"""

    def __init__(self) -> None:
        self.path: Path | None = None
        self.version: str = "unknown"
        self._lib: ctypes.CDLL | None = None
        self._load()

    def _candidate_paths(self) -> list[Path]:
        candidates: list[Path] = []
        for env_name in ("SB_LIB", "SANDBOX_LIB"):
            env_val = os.environ.get(env_name)
            if env_val:
                candidates.append(Path(env_val))
        candidates.extend(
            [
                ROOT / "build" / "libsandbox.so",
                ROOT / "cpp" / "build" / "libsandbox.so",
                Path("/app/build/libsandbox.so"),
                Path("/usr/local/lib/libsandbox.so"),
            ]
        )
        return candidates

    def _load(self) -> None:
        last_error: Exception | None = None
        for path in self._candidate_paths():
            if not path.exists():
                continue
            try:
                lib = ctypes.CDLL(str(path))
                lib.sb_solve_json.argtypes = [
                    ctypes.c_char_p,
                    ctypes.c_size_t,
                    ctypes.POINTER(ctypes.c_void_p),
                ]
                lib.sb_solve_json.restype = ctypes.c_int
                lib.sb_free_string.argtypes = [ctypes.c_void_p]
                lib.sb_free_string.restype = None
                lib.sb_version.argtypes = []
                lib.sb_version.restype = ctypes.c_char_p
                self._lib = lib
                self.path = path
                try:
                    self.version = lib.sb_version().decode("utf-8")
                except Exception:  # noqa: BLE001
                    self.version = "unknown"
                return
            except OSError as exc:  # pragma: no cover - 环境问题
                last_error = exc
        self._lib = None
        self.path = None
        if last_error is not None:
            print(f"[sandbox-api] 加载 libsandbox.so 失败: {last_error}", file=sys.stderr)
        else:
            print(
                "[sandbox-api] 未找到 libsandbox.so；请先在仓库根目录执行 `make`，"
                "或设置 SB_LIB 指向 build/libsandbox.so",
                file=sys.stderr,
            )

    @property
    def loaded(self) -> bool:
        return self._lib is not None

    def solve_json(self, body: bytes) -> tuple[int, bytes]:
        """返回 (C 状态码, 响应 JSON 字节)。C 状态：0 成功 / 1 校验错误 / 2 内部错误。"""
        if self._lib is None:
            return 2, json.dumps(
                {
                    "ok": False,
                    "error_code": "LIBRARY_NOT_LOADED",
                    "code": 2,
                    "error": "C++ 求解库 libsandbox.so 未加载，请先构建（make）",
                },
                ensure_ascii=False,
            ).encode("utf-8")
        out_ptr = ctypes.c_void_p()
        # C++ 库无可变全局求解状态（几何缓存内部自带互斥），多线程可并发直接调用，
        # 不在服务层加锁，避免并发请求在库外排队。
        status = self._lib.sb_solve_json(body, len(body), ctypes.byref(out_ptr))
        try:
            if not out_ptr.value:
                return 2, json.dumps(
                    {"ok": False, "error_code": "INTERNAL", "code": 2,
                     "error": "求解库未返回结果"},
                    ensure_ascii=False,
                ).encode("utf-8")
            data = ctypes.string_at(out_ptr.value)
        finally:
            self._lib.sb_free_string(ctypes.c_void_p(out_ptr.value))
        return int(status), data


LIB = SandboxLib()

USAGE: dict[str, Any] = {
    "service": "sandbox-trial-api",
    "schema": "sandbox-solve/v1",
    "description": "单位方形砂箱双井稳态达西渗流试算：N∈{32,64,128}，1..32 组泵设定；"
    "返回各井水头、实抽量与西/东/南/北四壁补水量，进出总量差≤1e-4。",
    "endpoints": {
        "POST /solve": "提交试算请求（兼容 /api/solve、/api/v1/solve 等任意 POST 路径）",
        "GET /healthz": "健康检查",
        "GET /example": "获取官方算例请求 JSON",
    },
    "request_schema": {
        "n": "32 | 64 | 128（或字段 cells_per_side / grid_cells）",
        "wells": "[[x1,y1],[x2,y2]]，井心在 1/16 格点，方井边长 1/8；"
        "也支持 [{\"center\":[x,y]}, ...] 或 well_centers 别名",
        "groups": [
            {
                "target": "[各井目标流量 0..5, 各井目标流量 0..5]",
                "stop_head": "[各井停泵水头 0..1, 各井停泵水头 0..1]",
            }
        ],
    },
    "response_walls_order": ["west(x=0)", "east(x=1)", "south(y=0)", "north(y=1)"],
    "official_example": {
        "n": 128,
        "wells": [[0.375, 0.5], [0.625, 0.5]],
        "groups": [{"target": [3.0, 3.0], "stop_head": [0.95, 0.5]}],
        "expected": {
            "front_well_head_range": [0.77, 0.81],
            "rear_well_flow_range": [1.57, 1.75],
            "note": "前井(0.375)停抽；后井(0.625)在停泵水头 0.5 处节流",
        },
    },
    "library": {"path": str(LIB.path) if LIB.path else None, "version": LIB.version,
                "loaded": LIB.loaded},
}


class Handler(BaseHTTPRequestHandler):
    server_version = "SandboxTrialAPI/1.0"

    def log_message(self, fmt: str, *args: Any) -> None:  # 简洁访问日志
        sys.stderr.write(
            f"[sandbox-api] {self.address_string()} - {fmt % args}\n"
        )

    def _send_json(self, status: int, payload: bytes | str | dict[str, Any],
                   extra_headers: dict[str, str] | None = None) -> None:
        if isinstance(payload, dict):
            body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        elif isinstance(payload, str):
            body = payload.encode("utf-8")
        else:
            body = payload
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        for key, value in (extra_headers or {}).items():
            self.send_header(key, value)
        self.end_headers()
        try:
            self.wfile.write(body)
        except BrokenPipeError:
            pass

    def do_GET(self) -> None:  # noqa: N802
        path = self.path.split("?", 1)[0].rstrip("/") or "/"
        if path in ("/healthz", "/health"):
            self._send_json(200, {
                "ok": True,
                "service": "sandbox-trial-api",
                "version": LIB.version,
                "library_loaded": LIB.loaded,
                "library_path": str(LIB.path) if LIB.path else None,
            })
            return
        if path in ("/", "/index", "/usage", "/docs"):
            self._send_json(200, USAGE)
            return
        if path in ("/example", "/example-request", "/examples/example_request.json"):
            example_path = ROOT / "examples" / "example_request.json"
            if example_path.exists():
                try:
                    self._send_json(200, example_path.read_bytes())
                except OSError as exc:
                    self._send_json(500, {"ok": False, "error": f"读取示例失败: {exc}"})
            else:
                self._send_json(404, {"ok": False, "error": "example_request.json 不存在"})
            return
        self._send_json(404, {"ok": False, "error": "未找到路径；请 POST /solve，或 GET / 查看用法"})

    def do_POST(self) -> None:  # noqa: N802
        path = self.path.split("?", 1)[0].rstrip("/")
        # 任何 POST 路径都按试算请求处理，方便试验台按任意约定路径调用
        length = int(self.headers.get("Content-Length") or 0)
        if length <= 0:
            self._send_json(400, {"ok": False, "error_code": "EMPTY_BODY",
                                  "code": 1, "error": "请求体为空，请发送 JSON 试算请求"})
            return
        if length > MAX_BODY_BYTES:
            self._send_json(413, {"ok": False, "error_code": "BODY_TOO_LARGE",
                                  "code": 1, "error": "请求体超过 4MB 限制"})
            return
        try:
            body = self.rfile.read(length)
        except OSError as exc:
            self._send_json(400, {"ok": False, "error": f"读取请求体失败: {exc}"})
            return

        status_code, data = LIB.solve_json(body)
        http_status = {0: 200, 1: 400, 2: 500}.get(status_code, 500)
        self._send_json(http_status, data)

    def do_OPTIONS(self) -> None:  # 便于浏览器/跨域试验台探测
        self.send_response(204)
        self.send_header("Allow", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.end_headers()


def main() -> int:
    host = os.environ.get("HOST", "0.0.0.0")
    port = int(os.environ.get("PORT", "8000"))
    server = ThreadingHTTPServer((host, port), Handler)
    server.daemon_threads = True
    print(f"[sandbox-api] C++ library: {LIB.path} (version {LIB.version}, loaded={LIB.loaded})",
          file=sys.stderr)
    print(f"[sandbox-api] listening on http://{host}:{port}  (POST /solve)", file=sys.stderr)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\n[sandbox-api] shutting down", file=sys.stderr)
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
