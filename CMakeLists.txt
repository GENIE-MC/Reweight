
cmake_minimum_required(VERSION 3.15)

project(GENIE_REWEIGHT
    VERSION 2.0
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ON)

set(CMAKE_FIND_PACKAGE_PREFER_CONFIG ON)

include(GNUInstallDirs)

if(NOT DEFINED ENV{GENIE_REWEIGHT})
    message(FATAL_ERROR "GENIE_REWEIGHT environment variable is not set")
endif()

set(CMAKE_INSTALL_PREFIX "$ENV{GENIE_REWEIGHT}" CACHE PATH
    "Installation directory" FORCE)

option(DEBUG_MESSAGES "Enable debug messages" OFF)
option(ENABLE_PROFESSOR "Enable compiling against professor2" ON)

# ============================================================
# PkgConfig + LOG4CPP + LibXml2
# ============================================================

find_package(PkgConfig REQUIRED)

pkg_check_modules(LOG4CPP REQUIRED IMPORTED_TARGET log4cpp)

find_package(LibXml2 REQUIRED)
get_target_property(
    LIBXML2_INCLUDE_DIRS
    LibXml2::LibXml2
    INTERFACE_INCLUDE_DIRECTORIES
)
message(STATUS "LibXml2 include dirs: ${LIBXML2_INCLUDE_DIRS}")


# ============================================================
# ROOT
# ============================================================

find_package(ROOT REQUIRED COMPONENTS
    Core
    RIO
    Tree
    Physics
    Hist
    EG
    HINTS "$ENV{ROOTSYS}"
)

find_program(GENIE_CONFIG_EXECUTABLE genie-config REQUIRED)

execute_process(
    COMMAND ${GENIE_CONFIG_EXECUTABLE} --topsrcdir
    OUTPUT_VARIABLE GENIE_INC_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
)

execute_process(
    COMMAND ${GENIE_CONFIG_EXECUTABLE} --libdir
    OUTPUT_VARIABLE GENIE_LIB_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
)

execute_process(
    COMMAND ${GENIE_CONFIG_EXECUTABLE} --libs
    OUTPUT_VARIABLE GENIE_LIBS
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
)

message(STATUS "GENIE include directory: ${GENIE_INC_DIR}")
message(STATUS "GENIE library directory: ${GENIE_LIB_DIR}")

set(GENIE_ROOT_DICT_OPTIONS
    -I${PROJECT_SOURCE_DIR}/src
    -I${LIBXML2_INCLUDE_DIRS}
    -I${GENIE_INC_DIR}
)

separate_arguments(GENIE_LIBS_LIST
    NATIVE_COMMAND "${GENIE_LIBS}"
)

add_library(GENIE::GENIE INTERFACE IMPORTED GLOBAL)

set_target_properties(GENIE::GENIE PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${GENIE_INC_DIR}"
    INTERFACE_LINK_LIBRARIES "${GENIE_LIBS_LIST}"
)



add_library(GENIE_REWEIGHT_DEPENDENCIES INTERFACE)

target_link_libraries(GENIE_REWEIGHT_DEPENDENCIES
    INTERFACE
        ROOT::Core
        ROOT::RIO
        ROOT::Tree
        ROOT::Physics
        ROOT::Hist
        ROOT::EG
        PkgConfig::LOG4CPP
        LibXml2::LibXml2
        GENIE::GENIE
)



# ============================================================
# Professor2
# ============================================================


if(ENABLE_PROFESSOR)
    find_program(PROFESSOR_CONFIG prof2-config REQUIRED)

    execute_process(
        COMMAND "${PROFESSOR_CONFIG}" --includedir
        OUTPUT_VARIABLE PROFESSOR_INCDIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    execute_process(
        COMMAND ${PROFESSOR_CONFIG} --libs
        OUTPUT_VARIABLE PROFESSOR_LIBS
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    separate_arguments(PROFESSOR_LIBS_LIST
        NATIVE_COMMAND "${PROFESSOR_LIBS}"
    )

    add_library(PROFESSOR::PROFESSOR INTERFACE IMPORTED GLOBAL)

    set_target_properties(PROFESSOR::PROFESSOR PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${PROFESSOR_INCDIR}"
        INTERFACE_LINK_LIBRARIES "${PROFESSOR_LIBS_LIST}"
    )
    target_link_libraries(GENIE_REWEIGHT_DEPENDENCIES
        INTERFACE PROFESSOR::PROFESSOR
    )
    message(STATUS "Professor2 include directory: ${PROFESSOR_INCDIR}")
    message(STATUS "Professor2 libraries: ${PROFESSOR_LIBS}")
    list(APPEND GENIE_ROOT_DICT_OPTIONS "-I${PROFESSOR_INCDIR}")
endif()


# ============================================================
# LHAPDF
# ============================================================


execute_process(
    COMMAND ${GENIE_CONFIG_EXECUTABLE} --has-lhapdf
    OUTPUT_VARIABLE GENIE_HAS_LHAPDF
    OUTPUT_STRIP_TRAILING_WHITESPACE
)
message(STATUS "GENIE enable LHAPDF: ${GENIE_HAS_LHAPDF}")
set(LHAPDF_INC "")
set(LHAPDF_LIBS "")


if(GENIE_HAS_LHAPDF STREQUAL "yes")
    find_program(LHAPDF_CONFIG_EXECUTABLE lhapdf-config REQUIRED)

    execute_process(
        COMMAND ${LHAPDF_CONFIG_EXECUTABLE} --incdir
        OUTPUT_VARIABLE LHAPDF_INC
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    execute_process(
        COMMAND ${LHAPDF_CONFIG_EXECUTABLE} --libs
        OUTPUT_VARIABLE LHAPDF_LIBS
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    separate_arguments(LHAPDF_LIBS_LIST
        NATIVE_COMMAND "${LHAPDF_LIBS}"
    )

    add_library(LHAPDF::LHAPDF INTERFACE IMPORTED GLOBAL)

    set_target_properties(LHAPDF::LHAPDF PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${LHAPDF_INC}"
        INTERFACE_LINK_LIBRARIES "${LHAPDF_LIBS_LIST}"
    )

    target_link_libraries(GENIE_REWEIGHT_DEPENDENCIES
        INTERFACE LHAPDF::LHAPDF
    )

    message(STATUS "LHAPDF include directory: ${LHAPDF_INC}")
    message(STATUS "LHAPDF libraries: ${LHAPDF_LIBS}")
    list(APPEND GENIE_ROOT_DICT_OPTIONS "-I${LHAPDF_INC}")
endif()


# ============================================================
# Pythia8
# ============================================================


execute_process(
    COMMAND ${GENIE_CONFIG_EXECUTABLE} --has-pythia8
    OUTPUT_VARIABLE GENIE_HAS_PYTHIA8
    OUTPUT_STRIP_TRAILING_WHITESPACE
)
message(STATUS "GENIE enable Pythia8: ${GENIE_HAS_PYTHIA8}")
set(LHAPDF_INC "")
set(LHAPDF_LIBS "")


if(GENIE_HAS_PYTHIA8 STREQUAL "yes")
    find_program(PYTHIA8_CONFIG_EXECUTABLE pythia8-config REQUIRED)

    execute_process(
        COMMAND ${PYTHIA8_CONFIG_EXECUTABLE} --includedir
        OUTPUT_VARIABLE PYTHIA8_INC
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    execute_process(
        COMMAND ${PYTHIA8_CONFIG_EXECUTABLE} --libs
        OUTPUT_VARIABLE PYTHIA8_LIBS
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    separate_arguments(PYTHIA8_LIBS_LIST
        NATIVE_COMMAND "${PYTHIA8_LIBS}"
    )

    add_library(PYTHIA8::PYTHIA8 INTERFACE IMPORTED GLOBAL)

    set_target_properties(PYTHIA8::PYTHIA8 PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${PYTHIA8_INC}"
        INTERFACE_LINK_LIBRARIES "${PYTHIA8_LIBS_LIST}"
    )

    target_link_libraries(GENIE_REWEIGHT_DEPENDENCIES
        INTERFACE PYTHIA8::PYTHIA8
    )
    message(STATUS "pythia8 include directory: ${PYTHIA8_INC}")
    message(STATUS "pythia8 libraries: ${PYTHIA8_LIBS}")
    list(APPEND GENIE_ROOT_DICT_OPTIONS "-I${PYTHIA8_INC}")
endif()


target_compile_definitions(GENIE_REWEIGHT_DEPENDENCIES
    INTERFACE
        $<$<BOOL:${DEBUG_MESSAGES}>:DEBUG_MESSAGES>
        $<$<BOOL:${ENABLE_PROFESSOR}>:ENABLE_PROFESSOR>
)


add_subdirectory(src)


install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/src/
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        FILES_MATCHING PATTERN "*.h" PATTERN "*.hxx" PATTERN "*.hpp")


install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/config/
        DESTINATION config)

    
message(STATUS "Reweight install include directory: ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_INCLUDEDIR}")
message(STATUS "Reweight install library directory: ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}")
message(STATUS "Reweight install bin directory: ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR}")