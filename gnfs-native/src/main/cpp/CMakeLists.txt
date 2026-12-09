cmake_minimum_required(VERSION 3.22.1)
project(gnfs LANGUAGES CXX)

add_library(gnfs SHARED gnfs_jni.cpp)
target_compile_features(gnfs PRIVATE cxx_std_20)
