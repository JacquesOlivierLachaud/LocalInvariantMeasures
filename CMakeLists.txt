cmake_minimum_required(VERSION 3.20)
project(LocalInvariantMeasures)

list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/recipes)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Hack mon macbook pro. Cherche boost
set(MY_BOOST_DIR "/opt/homebrew/Cellar/boost/1.92.0_1/include")

if(EXISTS ${MY_BOOST_DIR})
    message(STATUS "Using boost in ${MY_BOOST_DIR}")
    include_directories( ${MY_BOOST_DIR} )
endif()

include(boost)
include_directories( Boost::headers )

#include(eigen)
#include(libigl)
include(polyscope)
include(dgtal)
#include(cgal)

option(WITH_OPENMP "With OpenMP (compiler multithread programming) features." OFF)

if(WITH_OPENMP)
  message(STATUS "      WITH_OPENMP              true    (OpenMP multithread features)")
else()
  message(STATUS "      WITH_OPENMP              false   (OpenMP multithread features)")
endif()

# Source files use a different case than the target names (matters on Linux)
SET( SRCs
     volDimAnalysis
)

if (WITH_OPENMP)
  include(openmp)
  FOREACH(FILE ${SRCs})
    if(NOT DEFINED SRC_${FILE})
      set(SRC_${FILE} ${FILE})
    endif()
    add_executable(${FILE} ${SRC_${FILE}}.cpp)
    target_compile_definitions( ${FILE} PUBLIC -DWITH_OPENMP)
    target_link_libraries( ${FILE} PRIVATE polyscope OpenMP::OpenMP_CXX DGtal::DGtal ${DGTAL_LIBRARIES} )
  ENDFOREACH(FILE)
else()
  FOREACH(FILE ${SRCs})
    if(NOT DEFINED SRC_${FILE})
      set(SRC_${FILE} ${FILE})
    endif()
    add_executable(${FILE} ${SRC_${FILE}}.cpp)
    target_link_libraries( ${FILE} PRIVATE polyscope DGtal::DGtal ${DGTAL_LIBRARIES} )
  ENDFOREACH(FILE)
endif()

