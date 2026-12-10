
# ============================================================
# RwFramework
# ============================================================

# Automatically collect all .cxx files
file(GLOB RwFramework_SOURCES
    CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cxx"
)

if(NOT RwFramework_SOURCES)
    message(FATAL_ERROR
        "No .cxx source files found in ${CMAKE_CURRENT_SOURCE_DIR}"
    )
endif()

add_library(RwFramework SHARED
    ${RwFramework_SOURCES}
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

install(
    TARGETS RwFramework
    EXPORT GENIE_REWEIGHTTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
