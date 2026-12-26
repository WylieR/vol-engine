cmake_minimum_required(VERSION 3.20)
project(vol-engine LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(BUILD_PYTHON_BINDINGS "Build pybind11 _core extension" ON)
option(BUILD_TESTING "Build C++ GoogleTest suite" OFF)

# -------------------------------------------------------------------------
# 1. Pure C++20 Static Core Library (Zero Python dependency)
# -------------------------------------------------------------------------
add_library(vol_engine_core STATIC
  src/black_scholes.cpp
  src/market_objects.cpp
  src/pde_solver.cpp
  src/monte_carlo_solver.cpp
)

# -fPIC is REQUIRED so this static library can link into shared _core.so
set_target_properties(vol_engine_core PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(vol_engine_core PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# -------------------------------------------------------------------------
# 2. Thin pybind11 Private Extension (_core)
# -------------------------------------------------------------------------
if(BUILD_PYTHON_BINDINGS)
  find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
  find_package(pybind11 CONFIG REQUIRED)

  pybind11_add_module(_core src/bindings.cpp)
  target_link_libraries(_core PRIVATE vol_engine_core)

  # Installs _core.cpython-*.so inside the vol_engine Python package
  install(TARGETS _core DESTINATION vol_engine)
endif()

# -------------------------------------------------------------------------
# 3. Native C++ GoogleTest Suite (Run under debug-asan or release preset)
# -------------------------------------------------------------------------
if(BUILD_TESTING)
  include(FetchContent)
  FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.zip
  )
  set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)

  enable_testing()
  add_executable(test_black_scholes tests/cpp/test_black_scholes.cpp)
  target_link_libraries(test_black_scholes PRIVATE
    vol_engine_core
    GTest::gtest_main
  )
  add_executable(test_pde_solving tests/cpp/test_pde_solver.cpp)
  target_link_libraries(test_pde_solving PRIVATE
    vol_engine_core
    GTest::gtest_main
  )

  add_executable(test_monte_carlo_solver tests/cpp/test_monte_carlo_solver.cpp)
  target_link_libraries(test_monte_carlo_solver PRIVATE
    vol_engine_core
    GTest::gtest_main
  )

  include(GoogleTest)
  gtest_discover_tests(test_black_scholes)
  gtest_discover_tests(test_pde_solving)
  gtest_discover_tests(test_monte_carlo_solver)

endif()