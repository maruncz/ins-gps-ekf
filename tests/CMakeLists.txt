add_executable(test_ekf_ins
        test_gps_per_call_r.cpp
        test_latitude_initial_covariance.cpp
)
target_link_libraries(test_ekf_ins PRIVATE EKF-INS GTest::gtest_main)
include(GoogleTest)
gtest_discover_tests(test_ekf_ins)
