cmake_minimum_required(VERSION 3.15)
project(MatrixInverse CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)



set(SOURCES
    src/main.cpp
    src/matrix.cpp
    src/gauss_inverse.cpp
)

set(HEADERS
    include/matrix.hpp
    include/gauss_inverse.hpp
)

add_executable(matrix_inverse ${SOURCES} ${HEADERS})

target_include_directories(matrix_inverse PRIVATE include)