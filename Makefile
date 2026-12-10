# 砂箱试算 C++ 求解库构建文件（仅需 g++/make，无第三方依赖）
CXX ?= g++
CXXSTD ?= c++17
OPT ?= -O3
WARN ?= -Wall -Wextra -Wpedantic

CPPFLAGS += -std=$(CXXSTD) $(OPT) -march=native $(WARN) -Icpp/include
PICFLAGS := -fPIC

BUILD := build
OBJDIR := $(BUILD)/obj

CORE_SRCS := cpp/src/solver.cpp cpp/src/json_bridge.cpp cpp/src/c_api.cpp
CORE_OBJS := $(patsubst cpp/src/%.cpp,$(OBJDIR)/%.o,$(CORE_SRCS))

CLI_OBJ := $(OBJDIR)/cli.o
TEST_OBJ := $(OBJDIR)/test_solver.o

LIB_SO := $(BUILD)/libsandbox.so
LIB_A  := $(BUILD)/libsandbox.a
CLI    := $(BUILD)/sandbox-cli
TEST   := $(BUILD)/test_solver

.PHONY: all lib test example demo install clean

all: $(LIB_SO) $(CLI) $(TEST)

$(OBJDIR)/%.o: cpp/src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(PICFLAGS) -c $< -o $@

$(TEST_OBJ): cpp/tests/test_solver.cpp cpp/include/sandbox/sandbox.h
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) -c $< -o $@

DEMO_BIN := $(BUILD)/cpp_demo
DEMO_OBJ := $(OBJDIR)/cpp_demo.o

$(DEMO_OBJ): examples/cpp_demo.cpp cpp/include/sandbox/sandbox.h
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) -c $< -o $@

$(DEMO_BIN): $(DEMO_OBJ) $(LIB_A)
	$(CXX) $(CPPFLAGS) $< $(LIB_A) -o $@

demo: $(DEMO_BIN)
	./$(DEMO_BIN)

$(LIB_A): $(CORE_OBJS)
	ar rcs $@ $^

$(LIB_SO): $(CORE_OBJS)
	$(CXX) $(CPPFLAGS) -shared -Wl,-soname,libsandbox.so -o $@ $^

$(CLI): $(CLI_OBJ) $(LIB_A)
	$(CXX) $(CPPFLAGS) $< $(LIB_A) -o $@

$(TEST): $(TEST_OBJ) $(LIB_A)
	$(CXX) $(CPPFLAGS) $< $(LIB_A) -o $@

test: $(TEST)
	./$(TEST)

# 用官方算例跑一遍 CLI（输出 JSON）
example: $(CLI) examples/example_request.json
	@$(CLI) examples/example_request.json

# 安装头文件、共享库与 CLI 到 PREFIX（默认 /usr/local）
PREFIX ?= /usr/local
install: $(LIB_SO) $(CLI)
	install -d $(PREFIX)/include/sandbox
	install -m 644 cpp/include/sandbox/sandbox.h cpp/include/sandbox/c_api.h \
		$(PREFIX)/include/sandbox/
	install -d $(PREFIX)/lib
	install -m 755 $(LIB_SO) $(PREFIX)/lib/libsandbox.so
	install -d $(PREFIX)/bin
	install -m 755 $(CLI) $(PREFIX)/bin/sandbox-cli
	@echo "installed: headers -> $(PREFIX)/include/sandbox, lib -> $(PREFIX)/lib, cli -> $(PREFIX)/bin"

clean:
	rm -rf $(BUILD)
