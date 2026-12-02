cmake_minimum_required(VERSION 3.10)
project(TrabalhoCalculoNumerico)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories(include)

add_executable(trabalho
    src/main.cpp
    src/gauss.cpp
    src/lu.cpp
    src/jacobi.cpp
    src/seidel.cpp
    src/operations.cpp
    src/io.cpp
)

add_executable(teste_interpolacao tests/teste_interpolacao.cpp src/gauss.cpp src/operations.cpp)
add_executable(problemas tests/problemas.cpp src/gauss.cpp src/operations.cpp)

enable_testing()
add_executable(teste_sistemas tests/teste_sistemas.cpp src/gauss.cpp src/lu.cpp
    src/jacobi.cpp src/seidel.cpp src/operations.cpp)
add_test(NAME sistemas_lineares COMMAND teste_sistemas)
add_test(NAME interpolacao COMMAND teste_interpolacao)
