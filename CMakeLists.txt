cmake_minimum_required(VERSION 3.8)
project(ikeTama)

set(CMAKE_CXX_FLAGS_Release "${CMAKE_CXX_FLAGS_RELEASE} -Wall -g1 -DNDEBUG -O3 ")
set(CMAKE_CXX_STANDARD 17)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -m64 -mtune=native -pthread -ffast-math -fopenmp -I${CMAKE_CURRENT_SOURCE_DIR}/src/thirdparty")
MESSAGE("** SYSTEM : ${CMAKE_SYSTEM_NAME}")

set(CMAKE_VERBOSE_MAKEFILE ON )
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/build")

# SASTOOLS is installed in home directory
SET(SASTOOLS_INCLUDE_DIRS $ENV{HOME}/usr/local/include)
SET(SASTOOLS_LIB_DIR $ENV{HOME}/usr/local/lib)
# set location of QHULL libs (same, installed in home directory but build directory)
set(QHULL_LOCALE "$ENV{HOME}/libs/qhull-master")
SET(QHULL_INCLUDE_DIRS ${QHULL_LOCALE}/src ${QHULL_LOCALE}/src/libqhull ${QHULL_LOCALE}/src/libqhullcpp)

# No Boost: standard C++17 only (command line: src/CommandLine.h; regex/filesystem: std)

include_directories(${SASTOOLS_INCLUDE_DIRS})
include_directories(${QHULL_INCLUDE_DIRS})

# download and compile QHULL as static lib http://www.qhull.org
# use the same compiler for all programs
# change paths below to point to static libs

find_library(QHULL_LIB libqhullstatic.a PATHS ${QHULL_LOCALE}/lib)
find_library(QHULLCPP_LIB libqhullcpp.a PATHS ${QHULL_LOCALE}/lib)

# download and compile SASTools as a static library
find_library(SASTools_LIB libSASTools.a PATHS ${SASTOOLS_LIB_DIR})

set(SOURCE_FILES main.cpp)

include(src/CMakeLists.txt)
include(src/utils/CMakeLists.txt)
include(src/EulerTour/CMakeLists.txt)
include(src/Annealer/CMakeLists.txt)

MESSAGE("** SOURCE FILES => ${SOURCE_FILES}")

add_executable(ikeTama ${SOURCE_FILES})

target_link_libraries(ikeTama
        PUBLIC
        ${QHULL_LIB} ${QHULLCPP_LIB} ${SASTools_LIB}
        )



# on install, create distribution directory and bin and lib subdirectores
# copy dylib to lib and link binaries to it using rpath
enable_testing()
add_subdirectory("${PROJECT_SOURCE_DIR}/lib")