add_library(surface_bridge SHARED native/surface_bridge.cpp)
target_compile_features(surface_bridge PRIVATE cxx_std_20)
target_compile_definitions(surface_bridge PRIVATE SC_BUILD NOMINMAX WIN32_LEAN_AND_MEAN)
target_include_directories(surface_bridge PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/native>")
target_link_libraries(surface_bridge PRIVATE surface::surface)
set_property(TARGET surface PROPERTY POSITION_INDEPENDENT_CODE ON)
if(MSVC)
    target_compile_options(surface_bridge PRIVATE /utf-8 /W4 /permissive-)
else()
    target_compile_options(surface_bridge PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Build only SDK-independent code here. Unity and Unreal compile their own host modules.
install(TARGETS surface_bridge RUNTIME DESTINATION bin LIBRARY DESTINATION lib ARCHIVE DESTINATION lib)
install(FILES native/surface_bridge.h DESTINATION include)
if(WIN32 AND CMAKE_SIZEOF_VOID_P EQUAL 8 AND MSVC)
    install(DIRECTORY unity/ DESTINATION Unity/SurfaceCollision COMPONENT Adapters
        FILES_MATCHING PATTERN "*.cs" PATTERN "*.asmdef" PATTERN "package.json")
    install(FILES "$<TARGET_FILE:surface_bridge>"
        DESTINATION Unity/SurfaceCollision/Runtime/Plugins/x86_64 COMPONENT Adapters)
    install(DIRECTORY unreal/ DESTINATION Unreal/SurfaceBridge COMPONENT Adapters
        FILES_MATCHING PATTERN "*.uplugin" PATTERN "*.cs" PATTERN "*.cpp"
        PATTERN "*.h" PATTERN "*.hpp" PATTERN "Intermediate" EXCLUDE PATTERN "Binaries" EXCLUDE)
    install(FILES native/surface_bridge.h
        DESTINATION Unreal/SurfaceBridge/ThirdParty/include COMPONENT Adapters)
    install(FILES "$<TARGET_LINKER_FILE:surface_bridge>"
        DESTINATION Unreal/SurfaceBridge/ThirdParty/lib/Win64 COMPONENT Adapters)
    install(FILES "$<TARGET_FILE:surface_bridge>"
        DESTINATION Unreal/SurfaceBridge/Binaries/Win64 COMPONENT Adapters)
endif()
