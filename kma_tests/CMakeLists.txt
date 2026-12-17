# kma_tests/CMakeLists.txt

add_executable(observer_test observer_test.cpp)
add_executable(extents_observer_test extents_observer_test.cpp)

target_link_libraries(observer_test PRIVATE qpp)
target_link_libraries(extents_observer_test PRIVATE qpp)

target_link_libraries(observer_test PRIVATE pybind11::headers Python::Python)
target_link_libraries(extents_observer_test PRIVATE pybind11::headers Python::Python)

if(NOT MSVC)
  target_link_libraries(observer_test PRIVATE m)
  target_link_libraries(extents_observer_test PRIVATE m)
endif()

add_test(NAME observer_test COMMAND observer_test)
add_test(NAME extents_observer_test COMMAND extents_observer_test)

set_tests_properties(observer_test PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED")
set_tests_properties(extents_observer_test PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED")
