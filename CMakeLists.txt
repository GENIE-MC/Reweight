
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


# ============================================================
# Professor2
# ============================================================

execute_process(
    COMMAND ${GENIE_CONFIG_EXECUTABLE} --has-professor2
    OUTPUT_VARIABLE GENIE_HAS_PROFESSOR
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

message(STATUS "GENIE enable professor: ${GENIE_HAS_PROFESSOR}")
set(ENABLE_PROFESSOR FALSE)
if(GENIE_HAS_PROFESSOR STREQUAL "yes")
    set(PROFESSOR_CONFIG
        "${GENIE_INC_DIR}/ExternalLibs/professor/bin/prof2-config"
    )
    if(NOT EXISTS "${PROFESSOR_CONFIG}")
        message(FATAL_ERROR
            "Professor configuration script not found: ${PROFESSOR_CONFIG}"
        )
    endif()
    execute_process(
        COMMAND "${PROFESSOR_CONFIG}" --includedir
        OUTPUT_VARIABLE PROFESSOR_INCDIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE PROFESSOR_RESULT
    )
    message(STATUS "Found Professor include: ${PROFESSOR_INCDIR}")
    list(APPEND GENIE_ROOT_DICT_OPTIONS "-I${PROFESSOR_INCDIR}" )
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


    message(STATUS "LHAPDF include directory: ${LHAPDF_INC}")
    message(STATUS "LHAPDF libraries: ${LHAPDF_LIBS}")
    list(APPEND GENIE_ROOT_DICT_OPTIONS "-I${LHAPDF_INC}")
endif()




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

if(GENIE_HAS_LHAPDF STREQUAL "yes")
    target_link_libraries(GENIE_REWEIGHT_DEPENDENCIES
        INTERFACE LHAPDF::LHAPDF
    )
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