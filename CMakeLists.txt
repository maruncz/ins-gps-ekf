cmake_minimum_required(VERSION 3.25)
project(EKF-INS)

set(CMAKE_CXX_STANDARD 17)

find_package(Eigen3 3.3 REQUIRED)
find_package(spdlog CONFIG REQUIRED)

file(GLOB EKF_INCLUDE
        "include/*.h")

file(GLOB EKF_SRC
        "src/*.cpp")

add_library(EKF-INS STATIC ${EKF_SRC} ${EKF_INCLUDE})
target_include_directories(EKF-INS PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(EKF-INS spdlog::spdlog Eigen3::Eigen)

# Unit tests: ON when this repo is the top-level project, OFF when it is
# consumed (FetchContent/add_subdirectory) — a consuming build must see
# exactly the library target, never extra test executables or ctest cases.
option(EKF_BUILD_TESTS "Build the ins-gps-ekf unit tests" ${PROJECT_IS_TOP_LEVEL})
if(EKF_BUILD_TESTS)
    enable_testing()
    find_package(GTest REQUIRED)
    add_subdirectory(tests)
endif()