
# ============================================================
# RwCalculators
# ============================================================

# Automatically collect all .cxx files
file(GLOB RwCalculators_SOURCES
    CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cxx"
)

if(NOT RwCalculators_SOURCES)
    message(FATAL_ERROR
        "No .cxx source files found in ${CMAKE_CURRENT_SOURCE_DIR}"
    )
endif()

add_library(RwCalculators SHARED
    ${RwCalculators_SOURCES}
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

install(
    TARGETS RwCalculators
    EXPORT GENIE_REWEIGHTTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
