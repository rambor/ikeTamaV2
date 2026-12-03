project(Google_tests)
cmake_minimum_required(VERSION 3.14)
macro(addToIt name)

    if(EXISTS "${TEST_DIR}/${name}.cpp")
        list(APPEND CPP_FILES "${TEST_DIR}/${name}.cpp")
    elseif(EXISTS "${TEST_DIR}/${name}.h")
        list(APPEND CPP_FILES "${TEST_DIR}/${name}.h")
    endif()

endmacro(addToIt)

set(TEST_DIR "${CMAKE_SOURCE_DIR}/tests")
MESSAGE("** TEST DIR ${TEST_DIR}")
include("${TEST_DIR}/CMakeLists.txt") # this will run configure to make the supprt.hpp file

MESSAGE("MODULES PATH ${CMAKE_MODULE_PATH}")

add_subdirectory(google-tests)
add_subdirectory("${TEST_DIR}" "${CMAKE_BINARY_DIR}/tests")

MESSAGE("GOOGLE TESTS DIR : ${gtest_SOURCE_DIR}")
include_directories(${gtest_SOURCE_DIR}/include ${gtest_SOURCE_DIR})
MESSAGE("CMAKE_BINARY_DIR : ${CMAKE_BINARY_DIR}/tests")
include_directories("${CMAKE_BINARY_DIR}/tests")

MESSAGE("** CURRENT SOURCE INCLUDE DIRECTORY: ${CMAKE_CURRENT_SOURCE_DIR}")

set(CPP_FILES)

addToIt(main)
addToIt(Example)
addToIt(Node)
addToIt(SubUnit)
addToIt(Model)
addToIt(Anneal)
addToIt(Objective)
addToIt(DensityMapper)
addToIt(LatticePoint)
# data input (SCATTER P(r)/I(q) -> PofRData/IofQData -> densrefine), MRC output, regression runs
addToIt(DataInputPofR)
addToIt(DataInputIofQ)
addToIt(DataToDensrefine)
addToIt(MRCWriter)
addToIt(RegressionDataInput)
addToIt(RegressionDensrefine)
addToIt(CommandLine)
addToIt(GasPhase)
addToIt(ParticleGas)
addToIt(GasMD)
addToIt(Staged)

set(TEST_OBJ ${CMAKE_PROJECT_NAME}_test) # picked up in CLION
list(APPEND CPP_FILES "${CMAKE_SOURCE_DIR}/src/DensityRefiner.cpp")
list(APPEND CPP_FILES "${CMAKE_SOURCE_DIR}/src/Annealer/GasPhase.cpp")
list(APPEND CPP_FILES "${CMAKE_SOURCE_DIR}/src/Annealer/Staged.cpp")
list(APPEND CPP_FILES "${CMAKE_SOURCE_DIR}/src/ParticleGas.cpp")
list(APPEND CPP_FILES "${CMAKE_SOURCE_DIR}/src/GasMD.cpp")

MESSAGE("** TEST FILES => ${CPP_FILES}")
add_executable(${TEST_OBJ} ${CPP_FILES})

target_link_libraries(${TEST_OBJ}
        ${QHULL_LIB} ${QHULLCPP_LIB} ${SASTools_LIB} gtest gtest_main)

# ctest: fast unit tests (seconds) and the regression runs (about a minute, densrefine on BSA_b)
#   ctest -L unit        ctest -L regression        or run ikeTama_test --gtest_filter=-*Regression*
add_test(NAME unit COMMAND ${TEST_OBJ} --gtest_filter=-*Regression*)
add_test(NAME regression COMMAND ${TEST_OBJ} --gtest_filter=*Regression*)
set_tests_properties(unit PROPERTIES LABELS unit)
set_tests_properties(regression PROPERTIES LABELS regression TIMEOUT 900)
