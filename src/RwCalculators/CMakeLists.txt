# ============================================================
# RwCalculators
# ============================================================

# Automatically collect all .cxx files
file(GLOB RwCalculators_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cxx"
)

if(NOT RwCalculators_SOURCES)
    message(FATAL_ERROR
        "No .cxx source files found in ${CMAKE_CURRENT_SOURCE_DIR}"
    )
endif()

# Automatically collect all headers for ROOT dictionary generation
file(GLOB RwCalculators_HEADERS CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/*.hxx"
)

# Exclude LinkDef.h
list(FILTER RwCalculators_HEADERS EXCLUDE REGEX "LinkDef\\.h$")
# Generate ROOT dictionary
ROOT_GENERATE_DICTIONARY(
    RwCalculatorsDict
    ${RwCalculators_HEADERS}
    LINKDEF ${CMAKE_CURRENT_SOURCE_DIR}/LinkDef.h
    OPTIONS
        ${GENIE_ROOT_DICT_OPTIONS}
)

# Build shared library including the generated ROOT dictionary
add_library(RwCalculators SHARED
    ${RwCalculators_SOURCES}
    ${CMAKE_CURRENT_BINARY_DIR}/RwCalculatorsDict.cxx
)

target_include_directories(RwCalculators
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# External dependencies
target_link_libraries(RwCalculators
    PUBLIC
        GENIE_REWEIGHT_DEPENDENCIES
)

# Installation
install(
    FILES
        ${CMAKE_CURRENT_BINARY_DIR}/libRwCalculatorsDict.rootmap
        ${CMAKE_CURRENT_BINARY_DIR}/libRwCalculatorsDict_rdict.pcm
    DESTINATION ${CMAKE_INSTALL_LIBDIR}
    OPTIONAL
)

install(
    TARGETS RwCalculators
    EXPORT GENIE_REWEIGHTTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)