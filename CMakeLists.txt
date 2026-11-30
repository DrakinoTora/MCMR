cmake_minimum_required(VERSION 3.15)
project(MCMR LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(pybind11 REQUIRED)

set(MCMR_SOURCES
    src/material.cpp
    src/region.cpp
    src/physics.cpp
    src/tally.cpp
    src/exporter.cpp
    src/simulation.cpp
    src/simulation_mg.cpp
    src/main.cpp
)

pybind11_add_module(_mcmr_cpp ${MCMR_SOURCES})

target_include_directories(_mcmr_cpp PRIVATE include)

install(TARGETS _mcmr_cpp DESTINATION mcmr)

install(DIRECTORY mcmr/ DESTINATION mcmr)

file(GLOB HTML_FILES "${CMAKE_CURRENT_SOURCE_DIR}/data/*.html")
install(FILES ${HTML_FILES} DESTINATION data)

# SRAC multigroup library (about 57 MB), read by mcmr.SracLibrary. Leave it out with
#   pip install . -C cmake.define.MCMR_INSTALL_SRAC=OFF
# and point the environment variable MCMR_SRAC_DIR (or SracLibrary(path)) at a copy.
option(MCMR_INSTALL_SRAC "Install the SRAC cross-section library with the package" ON)
if(MCMR_INSTALL_SRAC)
    install(DIRECTORY data/srac/library DESTINATION mcmr/data/srac)
endif()
