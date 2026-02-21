cmake_minimum_required(VERSION 3.10)
project(FFT LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(PkgConfig REQUIRED)
pkg_check_modules(FFTW REQUIRED fftw3)

add_executable(FFTtest
    src/C++/ffttest.cc
    src/C++/main.cc
)

target_include_directories(FFTtest PRIVATE
    ${FFTW_INCLUDE_DIRS}
)

target_link_libraries(FFTtest
    ${FFTW_LIBRARIES}
)

target_compile_options(FFTtest PRIVATE -Wall -Wextra -O3)