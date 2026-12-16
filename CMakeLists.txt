cmake_minimum_required(VERSION 3.16)
project(ae550_airfoil LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)   # the marching solvers are ~10x slower unoptimized
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
add_executable(airfoil
    src/app/main.cpp
    src/numerics/interpolate.cpp
    src/airfoil/transition/cebeci_smith.cpp
    src/airfoil/transition/abu_ghannam_shaw.cpp
    src/airfoil/transition/separated.cpp
    src/airfoil/transition/horton.cpp
    src/airfoil/turbulent/head.cpp
    src/airfoil/drag/force.cpp
    src/airfoil/geometry/edge.cpp
    src/airfoil/geometry/thickness.cpp
    src/airfoil/laminar/thwaites.cpp
    src/airfoil/laminar/pohlhausen.cpp)
target_compile_options(airfoil PRIVATE -Wall -Wextra -Wpedantic)
add_executable(airfoil_drag src/app/drag.cpp src/airfoil/drag/force.cpp)
target_compile_options(airfoil_drag PRIVATE -Wall -Wextra -Wpedantic)
add_executable(wake_drag src/app/wake_drag.cpp)
target_compile_options(wake_drag PRIVATE -Wall -Wextra -Wpedantic)
add_executable(pipe_march src/app/pipe_main.cpp src/pipe/march.cpp)
target_compile_options(pipe_march PRIVATE -Wall -Wextra -Wpedantic)
add_executable(pipe_integral src/app/pipe_integral_main.cpp src/pipe/integral.cpp)
target_compile_options(pipe_integral PRIVATE -Wall -Wextra -Wpedantic)
add_executable(pipe_thermal src/app/pipe_thermal_main.cpp src/pipe/thermal.cpp)
target_compile_options(pipe_thermal PRIVATE -Wall -Wextra -Wpedantic)
add_executable(pipe_rect src/app/pipe_rect_main.cpp src/pipe/rect.cpp)
target_compile_options(pipe_rect PRIVATE -Wall -Wextra -Wpedantic)

# Verification: `ctest --test-dir <build>` runs the self-contained solver checks against THIS build tree's executables
# (PIPEFLOW_BUILD). They need numpy; the project's .venv is used when it exists, otherwise set Python3_EXECUTABLE.
enable_testing()
if(NOT Python3_EXECUTABLE AND EXISTS ${CMAKE_SOURCE_DIR}/.venv/bin/python)
    set(Python3_EXECUTABLE ${CMAKE_SOURCE_DIR}/.venv/bin/python)
endif()
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    foreach(check cli laminar falkner_skan blasius_profile pipe_march pipe_thermal pipe_rect)
        add_test(NAME ${check} COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/verification/check_${check}.py
                 WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
        set_tests_properties(${check} PROPERTIES ENVIRONMENT PIPEFLOW_BUILD=${CMAKE_BINARY_DIR} TIMEOUT 3600)
    endforeach()
    set_tests_properties(pipe_march pipe_thermal pipe_rect PROPERTIES LABELS pipe)
    set_tests_properties(cli laminar falkner_skan blasius_profile PROPERTIES LABELS airfoil)
endif()
