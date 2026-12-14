# kma_tests/CMakeLists.txt

add_executable(observer_test observer_test.cpp)

target_link_libraries(observer_test PRIVATE qpp)

target_link_libraries(observer_test PRIVATE pybind11::headers Python::Python)

if(NOT MSVC)
  target_link_libraries(observer_test PRIVATE m)
endif()

add_test(NAME observer_test COMMAND observer_test)

 set_tests_properties(observer_test PROPERTIES
     FAIL_REGULAR_EXPRESSION "FAILED")
