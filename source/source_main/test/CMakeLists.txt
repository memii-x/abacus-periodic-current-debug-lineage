add_executable(
  test_response_worker_request
  test_response_worker_request.cpp
  ../response_worker_request.cpp)
target_compile_features(test_response_worker_request PRIVATE cxx_std_11)
add_test(
  NAME MODULE_MAIN_response_worker_request
  COMMAND test_response_worker_request
          ${CMAKE_CURRENT_BINARY_DIR}/response-worker-request-test.txt)
