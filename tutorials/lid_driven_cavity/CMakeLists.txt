CMAKE_MINIMUM_REQUIRED(VERSION 2.8)

SET(USE_MPI ON CACHE BOOL "build with MPI support" FORCE)
ADD_SUBDIRECTORY(../../src ../../src-build)
ADD_SUBDIRECTORY(./user_src ./bin)

