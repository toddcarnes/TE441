cmake_minimum_required(VERSION 3.16)
project(te441 VERSION 1.3.0 LANGUAGES C)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(TE441_IS_TOP_LEVEL ON)
else()
    set(TE441_IS_TOP_LEVEL OFF)
endif()

option(TE441_BUILD_EXAMPLES     "Build example CLI programs"               ${TE441_IS_TOP_LEVEL})
option(TE441_BUILD_TESTS        "Build CTest verification suite"           ${TE441_IS_TOP_LEVEL})
option(TE441_BUILD_SHARED       "Build shared libraries (te441_shared, de441_constants_shared, te441_astro_shared)" OFF)
option(TE441_BUILD_TOOLS        "Build TE441 bundle packing tool"          OFF)
option(TE441_BUILD_GENERATORS   "Build DE441 ephemeris generator CLIs"     OFF)
option(TE441_WARNINGS_AS_ERRORS "Treat compiler warnings as errors"        OFF)

function(te441_apply_warnings target)
    set_target_properties(${target} PROPERTIES
        C_STANDARD_REQUIRED ON
        C_EXTENSIONS OFF
    )
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /D_CRT_SECURE_NO_WARNINGS)
        if(TE441_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        if(UNIX AND NOT APPLE)
            target_compile_definitions(${target} PRIVATE _POSIX_C_SOURCE=200809L)
        endif()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
        if(TE441_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE -Werror)
        endif()
    endif()
endfunction()

# ---- Core universal ephemeris reader library ----
add_library(te441 STATIC
    src/te441.c
    src/te441_format.c
)
add_library(te441::te441 ALIAS te441)
target_compile_features(te441 PUBLIC c_std_17)
target_include_directories(te441 PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
set_target_properties(te441 PROPERTIES POSITION_INDEPENDENT_CODE ON)
te441_apply_warnings(te441)
if(NOT MSVC)
    target_link_libraries(te441 PUBLIC m)
endif()

# ---- Standalone compiled DE441 645-constant library ----
add_library(de441_constants STATIC
    src/de441_constants.c
)
add_library(te441::de441_constants ALIAS de441_constants)
target_compile_features(de441_constants PUBLIC c_std_17)
target_include_directories(de441_constants PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
set_target_properties(de441_constants PROPERTIES POSITION_INDEPENDENT_CODE ON)
te441_apply_warnings(de441_constants)

# ---- Optional pure-C17 astronomical companion library ----
set(TE441_ASTRO_SOURCES
    src/te441_astro_time.c
    src/te441_astro_frames.c
    src/te441_astro_place.c
    src/te441_astro_orbit.c
)
add_library(te441_astro STATIC ${TE441_ASTRO_SOURCES})
add_library(te441::te441_astro ALIAS te441_astro)
target_compile_features(te441_astro PUBLIC c_std_17)
target_include_directories(te441_astro PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
target_link_libraries(te441_astro PUBLIC te441)
set_target_properties(te441_astro PROPERTIES POSITION_INDEPENDENT_CODE ON)
te441_apply_warnings(te441_astro)
if(NOT MSVC)
    target_link_libraries(te441_astro PUBLIC m)
endif()

# ---- Optional shared libraries (side-by-side with static targets) ----
if(TE441_BUILD_SHARED)
    add_library(te441_shared SHARED
        src/te441.c
        src/te441_format.c
    )
    add_library(te441::te441_shared ALIAS te441_shared)
    target_compile_features(te441_shared PUBLIC c_std_17)
    target_include_directories(te441_shared PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    )
    target_compile_definitions(te441_shared
        PRIVATE   TE441_BUILDING_DLL
        INTERFACE TE441_SHARED
    )
    set_target_properties(te441_shared PROPERTIES
        OUTPUT_NAME te441
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        C_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
    )
    if(WIN32)
        set_target_properties(te441_shared PROPERTIES
            ARCHIVE_OUTPUT_NAME te441_shared
        )
    endif()
    te441_apply_warnings(te441_shared)
    if(NOT MSVC)
        target_link_libraries(te441_shared PRIVATE m)
    endif()

    add_library(de441_constants_shared SHARED
        src/de441_constants.c
    )
    add_library(te441::de441_constants_shared ALIAS de441_constants_shared)
    target_compile_features(de441_constants_shared PUBLIC c_std_17)
    target_include_directories(de441_constants_shared PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    )
    target_compile_definitions(de441_constants_shared
        PRIVATE   DE441_CONST_BUILDING_DLL
        INTERFACE DE441_CONST_SHARED
    )
    set_target_properties(de441_constants_shared PROPERTIES
        OUTPUT_NAME de441_constants
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        C_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
    )
    if(WIN32)
        set_target_properties(de441_constants_shared PROPERTIES
            ARCHIVE_OUTPUT_NAME de441_constants_shared
        )
    endif()
    te441_apply_warnings(de441_constants_shared)

    add_library(te441_astro_shared SHARED ${TE441_ASTRO_SOURCES})
    add_library(te441::te441_astro_shared ALIAS te441_astro_shared)
    target_compile_features(te441_astro_shared PUBLIC c_std_17)
    target_include_directories(te441_astro_shared PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    )
    target_link_libraries(te441_astro_shared PUBLIC te441::te441_shared)
    target_compile_definitions(te441_astro_shared
        PRIVATE   TE441_ASTRO_BUILDING_DLL
        INTERFACE TE441_ASTRO_SHARED
    )
    set_target_properties(te441_astro_shared PROPERTIES
        OUTPUT_NAME te441_astro
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        C_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
    )
    if(WIN32)
        set_target_properties(te441_astro_shared PROPERTIES
            ARCHIVE_OUTPUT_NAME te441_astro_shared
        )
    endif()
    te441_apply_warnings(te441_astro_shared)
    if(NOT MSVC)
        target_link_libraries(te441_astro_shared PRIVATE m)
    endif()
endif()

# ---- Example CLI ----
if(TE441_BUILD_EXAMPLES)
    add_executable(te441_demo examples/demo.c)
    target_compile_features(te441_demo PRIVATE c_std_17)
    target_link_libraries(te441_demo PRIVATE te441)
    te441_apply_warnings(te441_demo)
endif()

# ---- CTest verification suite ----
if(TE441_BUILD_TESTS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_te441.c")
    enable_testing()
    add_executable(test_te441 tests/test_te441.c)
    target_compile_features(test_te441 PRIVATE c_std_17)
    target_include_directories(test_te441 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
    target_link_libraries(test_te441 PRIVATE te441 de441_constants)
    te441_apply_warnings(test_te441)
    add_test(NAME te441_suite COMMAND test_te441 "${CMAKE_CURRENT_SOURCE_DIR}")

    if(TE441_BUILD_SHARED AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_te441_shared.c")
        add_executable(test_te441_shared tests/test_te441_shared.c)
        target_compile_features(test_te441_shared PRIVATE c_std_17)
        target_link_libraries(test_te441_shared PRIVATE te441::te441_shared te441::de441_constants_shared)
        if(NOT MSVC)
            target_link_libraries(test_te441_shared PRIVATE m)
        endif()
        te441_apply_warnings(test_te441_shared)
        if(WIN32)
            add_custom_command(TARGET test_te441_shared POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    $<TARGET_FILE:te441_shared>
                    $<TARGET_FILE:de441_constants_shared>
                    $<TARGET_FILE_DIR:test_te441_shared>
            )
        endif()
        add_test(NAME te441_shared_suite COMMAND test_te441_shared "${CMAKE_CURRENT_SOURCE_DIR}")
    endif()

    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_te441_astro.c")
        add_executable(test_te441_astro tests/test_te441_astro.c)
        target_compile_features(test_te441_astro PRIVATE c_std_17)
        target_link_libraries(test_te441_astro PRIVATE te441_astro te441)
        if(NOT MSVC)
            target_link_libraries(test_te441_astro PRIVATE m)
        endif()
        te441_apply_warnings(test_te441_astro)
        add_test(NAME te441_astro_suite COMMAND test_te441_astro "${CMAKE_CURRENT_SOURCE_DIR}")

        if(TE441_BUILD_SHARED)
            add_executable(test_te441_astro_shared tests/test_te441_astro.c)
            target_compile_features(test_te441_astro_shared PRIVATE c_std_17)
            target_link_libraries(test_te441_astro_shared PRIVATE te441::te441_astro_shared te441::te441_shared)
            if(NOT MSVC)
                target_link_libraries(test_te441_astro_shared PRIVATE m)
            endif()
            te441_apply_warnings(test_te441_astro_shared)
            if(WIN32)
                add_custom_command(TARGET test_te441_astro_shared POST_BUILD
                    COMMAND ${CMAKE_COMMAND} -E copy_if_different
                        $<TARGET_FILE:te441_shared>
                        $<TARGET_FILE:te441_astro_shared>
                        $<TARGET_FILE_DIR:test_te441_astro_shared>
                )
            endif()
            add_test(NAME te441_astro_shared_suite COMMAND test_te441_astro_shared "${CMAKE_CURRENT_SOURCE_DIR}")
        endif()
    endif()
endif()

# ---- Shared generator libraries (used by CLI generators & CTest) ----
if((TE441_BUILD_GENERATORS OR TE441_BUILD_TESTS) AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tools/generators/cheb_builder.c")
    add_library(cheb_builder STATIC
        tools/generators/cheb_builder.c
    )
    target_compile_features(cheb_builder PUBLIC c_std_17)
    target_include_directories(cheb_builder PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/tools/generators"
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
    )
    target_link_libraries(cheb_builder PUBLIC te441)
    te441_apply_warnings(cheb_builder)
endif()

if((TE441_BUILD_GENERATORS OR TE441_BUILD_TESTS) AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tools/generators/gen_math.c")
    find_package(OpenMP)
    add_library(gen_math STATIC
        tools/generators/gen_math.c
    )
    target_compile_features(gen_math PUBLIC c_std_17)
    target_include_directories(gen_math PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/tools/generators"
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
    )
    target_link_libraries(gen_math PUBLIC te441)
    if(OpenMP_C_FOUND)
        target_link_libraries(gen_math PUBLIC OpenMP::OpenMP_C)
    endif()
    te441_apply_warnings(gen_math)
endif()

if(TE441_BUILD_TESTS AND TARGET cheb_builder AND TARGET gen_math AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_generators.c")
    add_executable(test_generators tests/test_generators.c)
    target_compile_features(test_generators PRIVATE c_std_17)
    target_link_libraries(test_generators PRIVATE cheb_builder gen_math te441)
    te441_apply_warnings(test_generators)
    add_test(NAME te441_generators COMMAND test_generators)
endif()

# ---- Optional bundle packer tool ----
if((TE441_BUILD_TOOLS OR TE441_BUILD_GENERATORS) AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tools/pack_te441.c")
    add_executable(pack_te441 tools/pack_te441.c)
    target_compile_features(pack_te441 PRIVATE c_std_17)
    target_include_directories(pack_te441 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
    target_link_libraries(pack_te441 PRIVATE te441)
    te441_apply_warnings(pack_te441)
endif()

# ---- Optional DE441 generators (outputs to data/) ----
if(TE441_BUILD_GENERATORS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tools/generators")
    find_package(OpenMP)

    # Unified Chebyshev generator CLI (all 13 bodies)
    add_executable(build_te441_cheb tools/generators/build_te441_cheb.c)
    target_compile_features(build_te441_cheb PRIVATE c_std_17)
    target_link_libraries(build_te441_cheb PRIVATE cheb_builder te441)
    te441_apply_warnings(build_te441_cheb)

    # Constants & consolidated Poisson generators
    set(TE441_GENERATOR_SOURCES
        tools/generators/build_de441_constants.c
        tools/generators/build_inner_poisson.c
        tools/generators/build_outer_poisson.c
        tools/generators/build_moon_poisson.c
        tools/generators/gen_sun_poisson.c
        tools/generators/build_nutation_poisson.c
        tools/generators/build_libration_poisson.c
    )

    foreach(gen_src ${TE441_GENERATOR_SOURCES})
        get_filename_component(gen_name "${gen_src}" NAME_WE)
        add_executable(${gen_name} "${gen_src}")
        target_compile_features(${gen_name} PRIVATE c_std_17)
        target_link_libraries(${gen_name} PRIVATE gen_math te441)
        te441_apply_warnings(${gen_name})
    endforeach()
endif()

# ---- Install rules (used by `cmake --install` and GitHub Release SDK bundles) ----
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

set(TE441_INSTALL_TARGETS te441 de441_constants te441_astro)
if(TE441_BUILD_SHARED)
    list(APPEND TE441_INSTALL_TARGETS te441_shared de441_constants_shared te441_astro_shared)
endif()

install(TARGETS ${TE441_INSTALL_TARGETS}
    EXPORT te441Targets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(FILES
    include/te441.h
    include/de441_constants.h
    include/te441_astro.h
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

install(EXPORT te441Targets
    FILE te441Targets.cmake
    NAMESPACE te441::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/te441
)

file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/te441Config.cmake"
    "include(\"\${CMAKE_CURRENT_LIST_DIR}/te441Targets.cmake\")\n"
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/te441ConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/te441Config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/te441ConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/te441
)

if(TARGET te441_demo)
    install(TARGETS te441_demo RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()

if(TARGET pack_te441)
    install(TARGETS pack_te441 RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()

install(FILES
    data/TE441p.bin
    data/SHA256SUMS.txt
    DESTINATION data
)
install(FILES
    README.md
    LICENSE
    DESTINATION .
)
install(FILES
    docs/API.md
    docs/FORMAT.md
    docs/BENCHMARKS.md
    DESTINATION docs
)
