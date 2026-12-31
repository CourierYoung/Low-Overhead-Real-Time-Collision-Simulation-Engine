cmake_minimum_required(VERSION 3.20)
project(LowOverheadRealTimeCollisionSimulationEngine LANGUAGES CXX)

add_library(surface STATIC
    src/mesh.cpp src/simulation.cpp src/alignment.cpp src/host.cpp
    src/contour.cpp src/measurement.cpp src/local_transfer.cpp src/local_fit.cpp
    src/secondary_motion.cpp src/bone_chain.cpp src/fabric.cpp src/distance_field.cpp)
add_library(surface::surface ALIAS surface)
target_compile_features(surface PUBLIC cxx_std_20)
target_include_directories(surface PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:include>")
if(MSVC)
    target_compile_definitions(surface PRIVATE NOMINMAX WIN32_LEAN_AND_MEAN)
    # Per-block reductions deliberately use alignas(64) to avoid false sharing.
    target_compile_options(surface PRIVATE /W4 /wd4324 /utf-8 /fp:precise /bigobj)
else()
    target_compile_options(surface PRIVATE -Wall -Wextra -Wpedantic)
endif()

install(TARGETS surface ARCHIVE DESTINATION lib)
install(DIRECTORY include/ DESTINATION include)

option(SURFACE_BUILD_ADAPTERS "Build native bridge and stage Unity and Unreal bindings" OFF)
if(SURFACE_BUILD_ADAPTERS)
    add_subdirectory(adapters)
endif()

if(PROJECT_IS_TOP_LEVEL OR CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    option(BUILD_TESTING "Build the local contact and region tests" OFF)
    include(CTest)
    if(BUILD_TESTING)
        foreach(test IN ITEMS contact regions)
            add_executable(${test}_test tests/${test}.cpp)
            if(MSVC)
                target_compile_options(${test}_test PRIVATE /utf-8)
            endif()
            target_link_libraries(${test}_test PRIVATE surface::surface)
            add_test(NAME ${test} COMMAND ${test}_test)
        endforeach()
    endif()
endif()
