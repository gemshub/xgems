# Collect all hpp files from the current directory
file(GLOB HPP_FILES RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.hpp)

# Collect all cpp files from the current directory
file(GLOB CPP_FILES RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.cpp)

# Compile the python binding files into a Python module called xgems
if(XGEMS_BUILD_PYTHON)
# Collect all cpp files from the current directory
    file(GLOB CXX_FILES RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.cxx)
endif()

# Compile the C++ source code into object files
add_library(XGEMS_OBJECT OBJECT ${HPP_FILES} ${CPP_FILES})

# The sources take the compile settings of GEMS3K (for example NO_THERMOFUN, which changes the layout of TNode)
if(TARGET GEMS3K::GEMS3K)
    target_link_libraries(XGEMS_OBJECT PUBLIC GEMS3K::GEMS3K)
elseif(TARGET GEMS3K::GEMS3K-static)
    target_link_libraries(XGEMS_OBJECT PUBLIC GEMS3K::GEMS3K-static)
endif()

# Check if a shared library must be built
if(XGEMS_BUILD_SHARED_LIBS)
    add_library(xGEMS SHARED $<TARGET_OBJECTS:XGEMS_OBJECT>)
    target_link_libraries(xGEMS PUBLIC GEMS3K::GEMS3K)
    install(TARGETS xGEMS DESTINATION "lib" COMPONENT libraries)
endif()

# Check if a static library must be built
if(XGEMS_BUILD_STATIC_LIBS)
    add_library(xGEMS-static STATIC $<TARGET_OBJECTS:XGEMS_OBJECT>)
    target_link_libraries(xGEMS-static PUBLIC GEMS3K::GEMS3K-static)
    install(TARGETS xGEMS-static DESTINATION "lib" COMPONENT libraries)
endif()


# Create an install target for the header files
install(DIRECTORY ${XGEMS_SOURCE_DIR}
    DESTINATION "include" COMPONENT headers
    FILES_MATCHING PATTERN "*.hpp")
