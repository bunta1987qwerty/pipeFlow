cmake_minimum_required(VERSION 3.16)
project(pipeflow LANGUAGES CXX)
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
add_executable(ibl_airfoil standalone/ibl_airfoil.cpp)   # the airfoil program of the first paper, complete in one file
target_compile_options(ibl_airfoil PRIVATE -Wall -Wextra -Wpedantic)
add_executable(pipeflow src/app/pipeflow_main.cpp)       # one command for all of them
target_compile_options(pipeflow PRIVATE -Wall -Wextra -Wpedantic)

# The 3D solver needs OpenMP and FFTW3 (https://www.fftw.org); without them the other programs are built all the same.
find_package(OpenMP COMPONENTS CXX)
find_path(FFTW3_INCLUDE fftw3.h)
find_library(FFTW3_LIBRARY fftw3)
if(OpenMP_CXX_FOUND AND FFTW3_INCLUDE AND FFTW3_LIBRARY)
    add_executable(pipe3d src/pipe3d/pipe3d.cpp)
    target_include_directories(pipe3d PRIVATE ${FFTW3_INCLUDE})
    target_compile_options(pipe3d PRIVATE -O3 -march=native -ffast-math -fno-finite-math-only -Wall -Wextra -Wno-misleading-indentation)
    target_compile_definitions(pipe3d PRIVATE BUILD="release")
    target_link_libraries(pipe3d PRIVATE OpenMP::OpenMP_CXX ${FFTW3_LIBRARY})
else()
    message(STATUS "pipe3d is not built: it needs OpenMP and FFTW3")
endif()

# Verification: `ctest --test-dir <build>` runs the self-contained solver checks against THIS build tree's executables
# (PIPEFLOW_BUILD). They need numpy; the project's .venv is used when it exists, otherwise set Python3_EXECUTABLE.
enable_testing()
if(NOT Python3_EXECUTABLE AND EXISTS ${CMAKE_SOURCE_DIR}/.venv/bin/python)
    set(Python3_EXECUTABLE ${CMAKE_SOURCE_DIR}/.venv/bin/python)
endif()
if(NOT Python3_EXECUTABLE)   # the python3 of the shell, not a newer one found elsewhere
    find_program(shell_python3 python3)
    if(shell_python3)
        set(Python3_EXECUTABLE ${shell_python3})
    endif()
endif()
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy" RESULT_VARIABLE no_numpy OUTPUT_QUIET ERROR_QUIET)
    if(no_numpy)
        message(WARNING "${Python3_EXECUTABLE} has no numpy: most checks of ctest will fail. Give another interpreter with -DPython3_EXECUTABLE=/path/to/python3")
    endif()
    foreach(check cli laminar falkner_skan blasius_profile pipe_march pipe_thermal pipe_rect)
        add_test(NAME ${check} COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/verification/check_${check}.py
                 WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
        set_tests_properties(${check} PROPERTIES ENVIRONMENT PIPEFLOW_BUILD=${CMAKE_BINARY_DIR} TIMEOUT 3600)
    endforeach()
    add_test(NAME standalone COMMAND ibl_airfoil --check)
    set_tests_properties(standalone PROPERTIES LABELS airfoil)
    if(TARGET pipe3d)
        add_test(NAME pipe3d COMMAND bash ${CMAKE_SOURCE_DIR}/src/pipe3d/test.sh $<TARGET_FILE:pipe3d>)
        set_tests_properties(pipe3d PROPERTIES LABELS dns TIMEOUT 3600)
    endif()
    set_tests_properties(pipe_march pipe_thermal pipe_rect PROPERTIES LABELS pipe)
    set_tests_properties(cli laminar falkner_skan blasius_profile PROPERTIES LABELS airfoil)
endif()
