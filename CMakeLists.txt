cmake_minimum_required(VERSION 3.16)
project(bl05_velocity_audit VERSION 3.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(bl05_velocity_audit bl05_velocity_audit.cpp)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(bl05_velocity_audit PRIVATE
        -O3 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Werror
        -fno-fast-math -ffp-contract=off
    )
    target_link_libraries(bl05_velocity_audit PRIVATE m)
elseif(MSVC)
    target_compile_options(bl05_velocity_audit PRIVATE /O2 /W4 /fp:precise)
endif()

enable_testing()

add_test(
    NAME cpp_golden_parity_27
    COMMAND bl05_velocity_audit
        --config ${CMAKE_CURRENT_SOURCE_DIR}/bl05_audit_config.ini
        --verify-golden ${CMAKE_CURRENT_SOURCE_DIR}/golden_bl05_fixture.json
)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(
        NAME py_golden_parity_27
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/verify_bl05_v3_golden.py
            --config ${CMAKE_CURRENT_SOURCE_DIR}/bl05_audit_config.ini
            --verify-golden ${CMAKE_CURRENT_SOURCE_DIR}/golden_bl05_fixture.json
    )
endif()
