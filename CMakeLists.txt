cmake_minimum_required(VERSION 3.18)
if(NOT DEFINED CMAKE_CXX_COMPILER AND "$ENV{CXX}" STREQUAL "")
  find_program(THERMAL_CLANG NAMES clang++ clang++-19 clang++-18 clang++-17 clang++-16 clang++-15 clang++-14 REQUIRED)
  set(CMAKE_CXX_COMPILER "${THERMAL_CLANG}" CACHE FILEPATH "C++ compiler")
endif()
project(coldplate LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
option(THERMAL_ASAN "Enable AddressSanitizer" OFF)
if(THERMAL_ASAN)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    message(FATAL_ERROR "The ASan build uses Clang")
  endif()
  add_compile_options(-fsanitize=address -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address)
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_compile_options(-fno-pie)
    add_link_options(-no-pie)
  endif()
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

add_library(thermal_core
  src/model/scenario.cpp
  src/model/mesh.cpp
  src/model/inspection.cpp
  src/advance/implicit.cpp
  src/advance/run.cpp
  src/runlog/monitor.cpp
  src/runlog/archive.cpp
  src/runlog/csv.cpp
  src/runlog/journal.cpp)
target_include_directories(thermal_core PUBLIC include)
add_executable(coldplate app/coldplate.cpp)
target_link_libraries(coldplate PRIVATE thermal_core)

include(CTest)
if(BUILD_TESTING)
  foreach(suite model reference operations journal)
    add_executable(test_${suite} tests/${suite}.cpp)
    target_link_libraries(test_${suite} PRIVATE thermal_core)
    add_test(NAME ${suite} COMMAND test_${suite})
  endforeach()
  add_test(NAME cli_scenario COMMAND ${CMAKE_COMMAND}
    -DTOOL=$<TARGET_FILE:coldplate>
    -DCASE_FILE=${CMAKE_CURRENT_SOURCE_DIR}/examples/commissioning.plate
    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/cli-fixture
    -DENFORCE_RSS=$<NOT:$<BOOL:${THERMAL_ASAN}>>
    -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli.cmake)
endif()
