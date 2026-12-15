#----------------------------------------------------------------------------
# Setup the project
cmake_minimum_required(VERSION 3.16...3.21)
project(geant4halfspace)

#----------------------------------------------------------------------------
# Find Geant4 package, activating all available Vis drivers by default
# You can set WITH_GEANT4_VIS to OFF via the command line or ccmake/cmake-gui
# to build a batch mode only executable
#
option(WITH_GEANT4_VIS "Build example with Geant4 Vis drivers" ON)
if(WITH_GEANT4_VIS)
    find_package(Geant4 REQUIRED gdml vis_all)
else()
    find_package(Geant4 REQUIRED gdml)
endif()

#----------------------------------------------------------------------------
# Add external 3rd party libraries
#

#----------------------------------------------------------------------------
# Setup Geant4 include directories and compile definitions
#
include(${Geant4_USE_FILE})

#----------------------------------------------------------------------------
# Setup Geant4 include directories and compile definitions
find_package(CGAL 5 REQUIRED)
find_package(OpenCASCADE REQUIRED)
#find_package(Catch2 REQUIRED)
#find_package(Eigen3 REQUIRED NO_MODULE)
#----------------------------------------------------------------------------
# Locate sources and headers for this project
#
include_directories(${PROJECT_SOURCE_DIR}/include
        ${Geant4_INCLUDE_DIR})

file(GLOB HalfSpaceSources ${PROJECT_SOURCE_DIR}/src/*cc)
file(GLOB HalfSpaceHeaders ${PROJECT_SOURCE_DIR}/include/*.hh)
add_library(g4halfspace SHARED ${HalfSpaceSources} ${HalfSpaceHeaders})
target_compile_options(g4halfspace PRIVATE -Werror )
target_include_directories(g4halfspace PRIVATE ${OpenCASCADE_INCLUDE_DIR})
target_link_libraries(g4halfspace ${Geant4_LIBRARIES} CGAL::CGAL
        ${OpenCASCADE_LIBRARIES})

file(GLOB HalfSpaceTestSources ${PROJECT_SOURCE_DIR}/test/*cc)
file(GLOB HalfSpaceTestHeaders ${PROJECT_SOURCE_DIR}/test/*hh)
add_executable(test_g4halfspace ${HalfSpaceTestSources} ${HalfSpaceTestHeaders})
target_compile_options(test_g4halfspace PRIVATE -Werror)
target_link_libraries(test_g4halfspace ${Geant4_LIBRARIES} g4halfspace)

file(GLOB FlukaTestSources ${PROJECT_SOURCE_DIR}/test_fluka/*cc)
file(GLOB FlukaTestHeaders ${PROJECT_SOURCE_DIR}/test_fluka/*hh)
add_executable(test_fluka ${FlukaTestSources} ${FlukaTestHeaders})
target_compile_options(test_fluka PRIVATE -Werror)
target_link_libraries(test_fluka ${Geant4_LIBRARIES} g4halfspace)

file(GLOB CADTestSources ${PROJECT_SOURCE_DIR}/test_cad/*cc)
file(GLOB CADTestHeaders ${PROJECT_SOURCE_DIR}/test_cad/*hh)
add_executable(test_cad ${CADTestSources} ${CADTestHeaders})
target_compile_options(test_cad PRIVATE -Werror)
target_include_directories(test_cad PRIVATE ${OpenCASCADE_INCLUDE_DIR})
target_link_libraries(test_cad ${Geant4_LIBRARIES} g4halfspace
        ${OpenCASCADE_LIBRARIES})

# Copy over macros
set(SCRIPTS vis.mac)
foreach(_script ${SCRIPTS})
    configure_file(
            ${PROJECT_SOURCE_DIR}/${_script}
            ${PROJECT_BINARY_DIR}/${_script}
            COPYONLY
    )
endforeach()
