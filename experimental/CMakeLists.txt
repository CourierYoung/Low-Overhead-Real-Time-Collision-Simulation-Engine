cmake_minimum_required(VERSION 3.20)
project(SurfaceExperiments LANGUAGES CXX)

# Build this directory on its own. With add_subdirectory, the host builds only the targets it links.
# For example, target_link_libraries(host PRIVATE surface::path surface::ccd).
foreach(component IN ITEMS path ccd substeps)
    set(target surface_${component})
    add_library(${target} STATIC src/${component}.cpp)
    add_library(surface::${component} ALIAS ${target})
    if(NOT CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
        set_target_properties(${target} PROPERTIES EXCLUDE_FROM_ALL TRUE)
    endif()
    target_compile_features(${target} PUBLIC cxx_std_20)
    target_include_directories(${target} PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/include" "${CMAKE_CURRENT_SOURCE_DIR}/../include")
    string(TOUPPER "${component}" feature)
    target_compile_definitions(${target} INTERFACE SURFACE_HAS_${feature}=1)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /utf-8 /fp:precise)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endforeach()

# Reuse just the core distance projection step without linking Simulation.
target_include_directories(surface_substeps PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
