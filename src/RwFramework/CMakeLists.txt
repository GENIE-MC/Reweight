# ============================================================
# RwFramework
# ============================================================

# Automatically collect all .cxx files
file(GLOB RwFramework_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cxx"
)

if(NOT RwFramework_SOURCES)
    message(FATAL_ERROR
        "No .cxx source files found in ${CMAKE_CURRENT_SOURCE_DIR}"
    )
endif()

# Automatically collect all headers for ROOT dictionary generation
file(GLOB RwFramework_HEADERS CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/*.hxx"
)

# Exclude LinkDef.h
list(FILTER RwFramework_HEADERS EXCLUDE REGEX "LinkDef\\.h$")
# Generate ROOT dictionary
ROOT_GENERATE_DICTIONARY(
    RwFrameworkDict
    ${RwFramework_HEADERS}
    LINKDEF ${CMAKE_CURRENT_SOURCE_DIR}/LinkDef.h
    OPTIONS
        ${GENIE_ROOT_DICT_OPTIONS}
)

# Build shared library including the generated ROOT dictionary
add_library(RwFramework SHARED
    ${RwFramework_SOURCES}
    ${CMAKE_CURRENT_BINARY_DIR}/RwFrameworkDict.cxx
)

target_include_directories(RwFramework
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# External dependencies
target_link_libraries(RwFramework
    PUBLIC
        GENIE_REWEIGHT_DEPENDENCIES
)

# Installation
install(
    FILES
        ${CMAKE_CURRENT_BINARY_DIR}/libRwFrameworkDict.rootmap
        ${CMAKE_CURRENT_BINARY_DIR}/libRwFrameworkDict_rdict.pcm
    DESTINATION ${CMAKE_INSTALL_LIBDIR}
    OPTIONAL
)

install(
    TARGETS RwFramework
    EXPORT GENIE_REWEIGHTTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)