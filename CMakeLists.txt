cmake_minimum_required (VERSION 3.25)

project (calculisto_iapws
    VERSION 0.1.0
    DESCRIPTION "The IAPWS formulations of the properties of water"
    LANGUAGES CXX
)

include (GNUInstallDirs)

# The library: header-only.
add_library (calculisto_iapws INTERFACE)
add_library (calculisto::iapws ALIAS calculisto_iapws)
set_target_properties (calculisto_iapws PROPERTIES
    EXPORT_NAME iapws
)
target_include_directories (calculisto_iapws INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_compile_features (calculisto_iapws INTERFACE cxx_std_20)

# Installation, for use with find_package (calculisto_iapws): by default only
# when this is the main project, not when it is used by another one
# (add_subdirectory, FetchContent).
option (CALCULISTO_IAPWS_INSTALL
    "Generate the installation rules"
    ${PROJECT_IS_TOP_LEVEL}
)

# array and root_finding: the installed ones if their versions are
# compatible, otherwise downloaded, and then installed with iapws, which needs
# them.
set (CALCULISTO_ARRAY_INSTALL ${CALCULISTO_IAPWS_INSTALL})
set (CALCULISTO_ROOT_FINDING_INSTALL ${CALCULISTO_IAPWS_INSTALL})
include (FetchContent)
FetchContent_Declare (calculisto_array
    GIT_REPOSITORY https://github.com/calculisto/array.git
    GIT_TAG        0.1.1
    GIT_SHALLOW    TRUE
    FIND_PACKAGE_ARGS 0.1
)
FetchContent_Declare (calculisto_root_finding
    GIT_REPOSITORY https://github.com/calculisto/root_finding.git
    GIT_TAG        0.1.0
    GIT_SHALLOW    TRUE
    FIND_PACKAGE_ARGS 0.1
)
FetchContent_MakeAvailable (calculisto_array calculisto_root_finding)
target_link_libraries (calculisto_iapws INTERFACE
    calculisto::array
    calculisto::root_finding
)

if (CALCULISTO_IAPWS_INSTALL)
    include (CMakePackageConfigHelpers)
    # Header-only, so independent of the architecture: under share/.
    set (config_directory "${CMAKE_INSTALL_DATADIR}/cmake/calculisto_iapws")
    install (TARGETS calculisto_iapws EXPORT calculisto_iapws_targets)
    install (DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install (EXPORT calculisto_iapws_targets
        NAMESPACE calculisto::
        FILE calculisto_iapwsTargets.cmake
        DESTINATION "${config_directory}"
    )
    configure_package_config_file (
        cmake/calculisto_iapwsConfig.cmake.in
        "${PROJECT_BINARY_DIR}/calculisto_iapwsConfig.cmake"
        INSTALL_DESTINATION "${config_directory}"
    )
    # Version 0.x: a new minor version may break the API.
    write_basic_package_version_file (
        "${PROJECT_BINARY_DIR}/calculisto_iapwsConfigVersion.cmake"
        COMPATIBILITY SameMinorVersion
        ARCH_INDEPENDENT
    )
    install (FILES
        "${PROJECT_BINARY_DIR}/calculisto_iapwsConfig.cmake"
        "${PROJECT_BINARY_DIR}/calculisto_iapwsConfigVersion.cmake"
        DESTINATION "${config_directory}"
    )
endif ()

# The tests, only when this is the main project.
if (PROJECT_IS_TOP_LEVEL)
    include (CTest)
    if (BUILD_TESTING)
        add_subdirectory (tests)
    endif ()
endif ()
