
# ============================================================
# Applications
# ============================================================

add_executable(gRwght1Param
    gRwght1Param.cxx
)

target_link_libraries(gRwght1Param
    PUBLIC
        GENIE_REWEIGHT_DEPENDENCIES
    PRIVATE
        RwFramework
        RwCalculators
        RwUtils
#        RwIO
)

target_include_directories(gRwght1Param
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
install(
    TARGETS gRwght1Param
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
