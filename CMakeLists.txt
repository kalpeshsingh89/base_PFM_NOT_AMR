CMAKE_MINIMUM_REQUIRED(VERSION 3.5)

FIND_PACKAGE(deal.II 9.5.0 QUIET
  HINTS ${deal.II_DIR} ${DEAL_II_DIR} ../ ../../ $ENV{DEAL_II_DIR}
  )
IF(NOT ${deal.II_FOUND})
  MESSAGE(FATAL_ERROR "\n"
    "*** Could not locate a (sufficiently recent) version of deal.II. ***\n\n"
    "You may want to either pass a flag -DDEAL_II_DIR=/path/to/deal.II to cmake\n"
    "or set an environment variable \"DEAL_II_DIR\" that contains this path."
    )
ENDIF()

# Set the variable SOURCE_DIR as ./source, which can be used in the ADD_LIBRARY command
SET(SOURCE_DIR "./source/")
# Specify the directory from where it should get the header files (.h files)
INCLUDE_DIRECTORIES(include)

#Set a variable OUTPUT_DIR and use it to create a new directory in the file command below
SET(OUTPUT_DIR "./output")
#In the source code ./source/output_results.cc we use this folder to write the output
# This will create the directory
file(MAKE_DIRECTORY ${OUTPUT_DIR})

DEAL_II_INITIALIZE_CACHED_VARIABLES()
PROJECT(project)

# Add all source files
ADD_LIBRARY(lib
        ${SOURCE_DIR}Constructor.cc #constructor 
        ${SOURCE_DIR}make_grid.cc
        ${SOURCE_DIR}setup_system.cc #setup_system
        ${SOURCE_DIR}set_up_qph.cc
        ${SOURCE_DIR}update_qph.cc
        ${SOURCE_DIR}u_assemble_system.cc
        ${SOURCE_DIR}phi_assemble_system.cc
        ${SOURCE_DIR}phi_solve.cc
        ${SOURCE_DIR}H_plus.cc
        #${SOURCE_DIR}constraints.cc
        ${SOURCE_DIR}output_results.cc
        ${SOURCE_DIR}u_solve.cc
        ${SOURCE_DIR}calculate_force.cc	
        ${SOURCE_DIR}run.cc
        ${SOURCE_DIR}sed_data_post_processor.cc
        ${SOURCE_DIR}stress_post_processor.cc
        ${SOURCE_DIR}strain_post_processor.cc
        ${SOURCE_DIR}vector_post_processor.cc
    
        )
#Set up the Target for this library (You can call lib as anything)
DEAL_II_SETUP_TARGET(lib)

ADD_EXECUTABLE(elasticity Elasticity.cc)
DEAL_II_SETUP_TARGET(elasticity)
#Here the main executable and the lib are linked
TARGET_LINK_LIBRARIES(elasticity lib)

#=======JUST LEAVE THIS LIKE THIS--------
ADD_CUSTOM_TARGET(debug
  COMMAND ${CMAKE_COMMAND} -DCMAKE_BUILD_TYPE=Debug ${CMAKE_SOURCE_DIR}
  COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target all
  COMMENT "Switch CMAKE_BUILD_TYPE to Debug"
  )

ADD_CUSTOM_TARGET(release
  COMMAND ${CMAKE_COMMAND} -DCMAKE_BUILD_TYPE=Release ${CMAKE_SOURCE_DIR}
  COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target all
  COMMENT "Switch CMAKE_BUILD_TYPE to Release"
  )

# To make "make run" run the executable file plane_stress, use this
ADD_CUSTOM_TARGET (run COMMAND elasticity COMMENT "Run with ${COMMAND_BUILD_TYPE} configuration")

