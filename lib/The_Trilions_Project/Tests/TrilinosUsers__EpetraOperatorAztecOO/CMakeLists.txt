CMAKE_MINIMUM_REQUIRED(VERSION 2.8)



# SET( Trilinos_DIR "/usr/local/trilinos-10.6.1__Install_mpi_02" )
# SET( Trilinos_DIR /usr/local/trilinos-10.6.1__Install_mpi_03/ )

FIND_PACKAGE( Trilinos REQUIRED )

IF(NOT Trilinos_FOUND)
   MESSAGE(FATAL_ERROR "Could not Find Trilinos")
ENDIF()

SET( CMAKE_C_COMPILER ${Trilinos_C_COMPILER} )
SET( CMAKE_CXX_COMPILER ${Trilinos_CXX_COMPILER} )
SET( CMAKE_Fortran_COMPILER ${Trilinos_Fortran_COMPILER} )

SET(CMAKE_BUILD_TYPE DEBUG)

# SET(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -g  -traceback -fno-eliminate-unused-debug-types ")
# SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -fno-eliminate-unused-debug-types ")
# SET(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -g -O0 -traceback")
# SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O0 -traceback")
SET(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -g -O0")
SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O0")
# SET(CMAKE_CXX_FLAGS "-Wall -O2")
# -D CMAKE_CXX_FLAGS:STRING="-g -traceback"

INCLUDE_DIRECTORIES ( ${Trilinos_INCLUDE_DIRS}
                      ${Trilinos_TPL_INCLUDE_DIRS} )
LINK_DIRECTORIES( ${Trilinos_LIBRARY_DIRS}
                  ${Trilinos_TPL_LIBRARY_DIRS} )

SET( MY_EXECUTABLE
     "main.exe" )
SET ( MY_SOURCES
      AztecOO__LinearSolversTrilinos.cpp )
ADD_EXECUTABLE( ${MY_EXECUTABLE}
                ${MY_SOURCES} )

TARGET_LINK_LIBRARIES( ${MY_EXECUTABLE}
                       ${Trilinos_LIBRARIES}
                       ${Trilinos_TPL_LIBRARIES} )
