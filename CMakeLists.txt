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

# SRAC multigroup library, read by mcmr.SracLibrary. It is not stored in git: install it first with
#   python3 tools/srac/setup_srac_library.py
# Only index.json and mcmr/ (about 156 MB) are installed; raw/ (the SRAC archives) stays in the repo.
# Leave the library out with
#   pip install . -C cmake.define.MCMR_INSTALL_SRAC=OFF
# and point the environment variable MCMR_SRAC_DIR (or SracLibrary(path)) at a copy.
option(MCMR_INSTALL_SRAC "Install the SRAC cross-section library with the package" ON)
if(MCMR_INSTALL_SRAC)
    set(SRAC_LIBRARY_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data/srac/library")
    if(NOT EXISTS "${SRAC_LIBRARY_DIR}/index.json")
        message(FATAL_ERROR
            "SRAC library not found in data/srac/library (it is not stored in git).\n"
            "Install it first:   python3 tools/srac/setup_srac_library.py\n"
            "or build without it: pip install . -C cmake.define.MCMR_INSTALL_SRAC=OFF")
    endif()
    install(DIRECTORY "${SRAC_LIBRARY_DIR}" DESTINATION mcmr/data/srac PATTERN "raw" EXCLUDE)
endif()
