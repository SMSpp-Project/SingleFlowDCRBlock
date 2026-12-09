# --------------------------------------------------------------------------- #
#    CMake file for SingleFlowDCRBlock/test                                   #
#                                                                             #
#    In this file we define the unit tests for this library.                  #
#    Tests that should be supported by ctest executable must be added         #
#    with the add_test() command.                                             #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #

# The classes of the modules register themselves in the factories from
# static objects, which nothing here names: a shared library is kept by
# what its module asks of the linker, while an archive has to be taken
# whole [see SMSppModule.cmake of SMS++].
smspp_keep_modules()

# ----- SingleFlowDCRBlock_unit_test ---------------------------------------- #
add_executable(${modName}_unit_test test.cpp)
target_link_libraries(${modName}_unit_test PRIVATE SMS++::SingleFlowDCRBlock)

smspp_copy_runtime(${modName}_unit_test)

# The tester builds its instances in memory and needs no data; it writes its
# netCDF file in the build directory and removes it.
add_test(NAME ${modName}_unit_test
         COMMAND ${modName}_unit_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# ----- DCRSolution_combination_test --------------------------------------- #

add_executable(DCRSolution_combination_test solution_combination.cpp)
target_link_libraries(DCRSolution_combination_test PRIVATE SMS++::SingleFlowDCRBlock)
smspp_copy_runtime(DCRSolution_combination_test)
add_test(NAME DCRSolution_combination_test COMMAND DCRSolution_combination_test)

# ----- the label of this module's tests ------------------------------------ #

# The label lets the module CI select exactly the tests exercising this module
# with `ctest -L <module>` (see tests/cmake/TestLabels.cmake in the umbrella
# for the system-tests counterpart): without it these tests are built and
# never run.
get_property(_tests DIRECTORY PROPERTY TESTS)
if (_tests)
    set_tests_properties(${_tests} PROPERTIES LABELS "${modName}")
endif ()

# --------------------------------------------------------------------------- #

add_executable(SingleFlowDCRBlock_numeric_regression numeric_regression.cpp)
target_link_libraries(SingleFlowDCRBlock_numeric_regression PRIVATE SMS++::SingleFlowDCRBlock)
add_test(NAME SingleFlowDCRBlock_numeric_regression
 COMMAND SingleFlowDCRBlock_numeric_regression ${CMAKE_CURRENT_SOURCE_DIR}/data/43-27-negative.txt)
set_tests_properties(SingleFlowDCRBlock_numeric_regression PROPERTIES TIMEOUT 20 LABELS SingleFlowDCRBlock)
