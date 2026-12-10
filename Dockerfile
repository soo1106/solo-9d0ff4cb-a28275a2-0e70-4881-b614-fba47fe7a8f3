# ---- 构建阶段：编译零依赖 C++17 求解库（libsandbox.so）与 CLI ----
FROM python:3.11-slim-bookworm AS builder

RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ make \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src

# 先拷贝构建脚本与源码（无第三方 C++ 依赖）
COPY Makefile ./
COPY cpp ./cpp

# 构建 libsandbox.so、sandbox-cli 与 test_solver
RUN make -j"$(nproc)"

# ---- 运行阶段：标准库 Python HTTP 服务 + C++ 共享库 ----
FROM python:3.11-slim-bookworm AS runtime

# libstdc++6 供 libsandbox.so / sandbox-cli 动态链接 C++ 运行时
RUN apt-get update \
    && apt-get install -y --no-install-recommends libstdc++6 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

ENV SB_LIB=/app/build/libsandbox.so \
    HOST=0.0.0.0 \
    PORT=8000 \
    MALLOC_ARENA_MAX=1 \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

COPY --from=builder /src/build/libsandbox.so  /app/build/libsandbox.so
COPY --from=builder /src/build/sandbox-cli     /app/build/sandbox-cli
COPY service ./service
COPY examples ./examples
COPY README.md ./README.md

EXPOSE 8000

HEALTHCHECK --interval=15s --timeout=5s --start-period=5s --retries=5 \
    CMD python3 -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/healthz', timeout=3)" || exit 1

# 服务仅依赖 Python 标准库，通过 ctypes 调用 /app/build/libsandbox.so
CMD ["python3", "service/server.py"]
