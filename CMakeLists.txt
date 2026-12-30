cmake_minimum_required(VERSION 3.16)
project(MCNT LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ON)

option(MCNT_WIDE_GRID "Build with compile-time capacities for SOLPS-ITER wide-grid mode" OFF)

if(MCNT_WIDE_GRID)
    set(NT_POLOIDAL_GRID 20000 CACHE STRING "Compile-time poloidal/cell capacity")
    set(NT_RADIAL_GRID   1     CACHE STRING "Compile-time radial capacity")
    set(NT_MAX_TARGETS   2000  CACHE STRING "Compile-time max recycling target count")
else()
    set(NT_POLOIDAL_GRID 98    CACHE STRING "Compile-time poloidal grid capacity")
    set(NT_RADIAL_GRID   38    CACHE STRING "Compile-time radial grid capacity")
    set(NT_MAX_TARGETS   80    CACHE STRING "Compile-time max recycling target count")
endif()

find_package(OpenMP REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS CXX C)

execute_process(
    COMMAND git rev-parse --short HEAD
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    OUTPUT_VARIABLE NT_GIT_COMMIT
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
)
if(NOT NT_GIT_COMMIT)
    set(NT_GIT_COMMIT "release")
endif()

file(GLOB MCNT_SOURCES CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/src/*.cpp")

add_executable(mcnt ${MCNT_SOURCES})
target_include_directories(mcnt PRIVATE
    "${CMAKE_SOURCE_DIR}/include"
    ${HDF5_INCLUDE_DIRS}
)
target_compile_definitions(mcnt PRIVATE
    NT_POLOIDAL_GRID=${NT_POLOIDAL_GRID}
    NT_RADIAL_GRID=${NT_RADIAL_GRID}
    NT_MAX_TARGETS=${NT_MAX_TARGETS}
    NT_GIT_COMMIT="${NT_GIT_COMMIT}"
)
target_link_libraries(mcnt PRIVATE
    OpenMP::OpenMP_CXX
    ${HDF5_CXX_LIBRARIES}
    ${HDF5_LIBRARIES}
)

if(NOT CMAKE_BUILD_TYPE)
    target_compile_options(mcnt PRIVATE -O3)
endif()
