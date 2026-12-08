cmake_minimum_required(VERSION 3.22)

project(fortopt VERSION 0.1.0 LANGUAGES Fortran)

include(GNUInstallDirs)

option(FORTOPT_BUILD_TESTING "Build tests for fortopt" ${PROJECT_IS_TOP_LEVEL})
# Consumers get fortopt's tests only on request: -DFORTOPT_BUILD_TESTING=ON
# plus include(CTest) in the consumer.
if(PROJECT_IS_TOP_LEVEL)
    include(CTest)
endif()
if(FORTOPT_BUILD_TESTING AND NOT BUILD_TESTING)
    message(STATUS "FORTOPT_BUILD_TESTING is ON, but BUILD_TESTING is OFF; "
        "fortopt tests will not be built.")
    set(FORTOPT_BUILD_TESTING OFF)
endif()
if(FORTOPT_BUILD_TESTING)
    enable_testing()
endif()

# Shared library inclusion needs PIC-clean objects.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib)
set(CMAKE_Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/include)

include(FetchContent)
if(NOT TARGET fortnum)
    # A default only: a FORTNUM_BUILD_TESTING set by the user is kept.
    if(NOT DEFINED FORTNUM_BUILD_TESTING)
        set(FORTNUM_BUILD_TESTING OFF)
    endif()
    # Same revision as fpm.toml.
    FetchContent_Declare(fortnum
        GIT_REPOSITORY https://github.com/lazy-fortran/fortnum.git
        GIT_TAG 3872e2cf9053869bfe50d87a0485555f491dba36)
    FetchContent_MakeAvailable(fortnum)
endif()

# The glob keeps CMake in step with fpm, which compiles every file in src/ and
# test/, so a new module or test needs no edit here.
file(GLOB FORTOPT_SOURCES CONFIGURE_DEPENDS
    ${PROJECT_SOURCE_DIR}/src/*.f90 ${PROJECT_SOURCE_DIR}/src/*.F90)
add_library(fortopt STATIC ${FORTOPT_SOURCES})
add_library(fortopt::fortopt ALIAS fortopt)
target_link_libraries(fortopt PUBLIC fortnum)
target_include_directories(fortopt PUBLIC
    $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/fortopt>)

# fortnum installs no CMake package, so fortopt installs its archive and
# modules without an export set.
install(TARGETS fortopt
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/fortopt
    FILES_MATCHING PATTERN "*.mod" PATTERN "*.smod")

if(FORTOPT_BUILD_TESTING)
    file(GLOB FORTOPT_TESTS CONFIGURE_DEPENDS
        ${PROJECT_SOURCE_DIR}/test/test_*.f90 ${PROJECT_SOURCE_DIR}/test/test_*.F90)
    foreach(source IN LISTS FORTOPT_TESTS)
        get_filename_component(name ${source} NAME_WE)
        add_executable(${name} ${source})
        target_link_libraries(${name} PRIVATE fortopt)
        add_test(NAME ${name} COMMAND ${name})
        set_tests_properties(${name} PROPERTIES LABELS "fast" TIMEOUT 60)
    endforeach()
endif()
