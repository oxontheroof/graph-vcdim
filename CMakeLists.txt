# cmake_minimum_required(VERSION 3.0)
cmake_minimum_required(VERSION 3.6)

project(partition_refinement CXX)

include(CMakeDetermineCXXCompiler)

# default to RelWithDebInfo
# to debug : cmake -DCMAKE_BUILD_TYPE:STRING=Debug ..
# to release : cmake -DCMAKE_BUILD_TYPE:STRING=Release ..
if("${CMAKE_BUILD_TYPE}" STREQUAL "")
	set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Choose the type of build, options are: None(CMAKE_CXX_FLAGS or CMAKE_C_FLAGS used) Debug Release RelWithDebInfo MinSizeRel." FORCE)
endif()

message(STATUS "  Build type ${CMAKE_BUILD_TYPE}")
message(STATUS "  Compiler ID : ${CMAKE_CXX_COMPILER_ID}")
message(STATUS "  Compiler : ${CMAKE_CXX_COMPILER}")

if("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "AppleClang" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
	set(EXTRA_CXX_FLAGS "-Wall -Wextra -Wno-unused-parameter -pedantic" CACHE STRING "Extra flags used by the compiler during all build types.")
        message(STATUS "  Extra flags : ${EXTRA_CXX_FLAGS}")
	set(EXTRA_EXE_LINKER_FLAGS "" CACHE STRING "Extra flags used by the linker.")
	set(EXTRA_EXE_LINKER_FLAGS_RELEASE "-flto" CACHE STRING "Extra flags used by the linker for the Release build type.")
	set(EXTRA_EXE_LINKER_FLAGS_RELWITHDEBINFO "-flto" CACHE STRING "Extra flags used by the linker for the RelWithDebInfo build type.")
endif()

# 
# set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-g -O3") # -DNDEBUG
set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-g -O0") # -DNDEBUG
message(STATUS "  Flags Debug: ${CMAKE_CXX_FLAGS_DEBUG}")
message(STATUS "  Flags RelWithDebInfo: ${CMAKE_CXX_FLAGS_RELWITHDEBINFO}")
message(STATUS "  Flags Release: ${CMAKE_CXX_FLAGS_RELEASE}")

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${EXTRA_CXX_FLAGS} -g -O0 -std=c++17 -Wall -Wno-deprecated-copy")  # removed -Wno-deprecated-copy
# add some options for debugging : -g, -O0
# set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${EXTRA_EXE_LINKER_FLAGS} -pthread")

message(STATUS "  CXX Flags: ${CMAKE_CXX_FLAGS}")


add_library(common OBJECT
         src/integers.cc
         src/distrib.cc
         src/index.cc
         src/set_system.cc
         src/graph.cc
         src/partition.cc
         src/vcdim.cc


        # for mod_decomp now
        src/md/readwrite/edge_list.cpp
        src/md/util/profiler.cpp
        src/md/util/Random.cpp
        src/md/util/util.cpp

        src/md/Bitmap.cpp
        src/md/FastSet.cpp
        src/md/MDComputeNode.cpp
        src/md/MDSolver.cpp
        src/md/MDTree.cpp
        src/md/assembly.cpp
        src/md/misc.cpp
        src/md/pivot.cpp
        src/md/promotion.cpp
        src/md/refinement.cpp

        # no need of this (redefines main)
        # src/md/modular-bench.cpp
)

# add_library(mod_decomp OBJECT

# )
# add -Wno-deprecated-copy if this is enabled

# target_link_libraries (CH LINK_PUBLIC common)

# to add include directories (??)
# include_directories(
#   modular-decomposition
# )

add_executable(main
        src/main.cc
        $<TARGET_OBJECTS:common>
)

add_executable(unit
        src/unit.cc
        $<TARGET_OBJECTS:common>
)



