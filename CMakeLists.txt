cmake_minimum_required(VERSION 3.15)
project(MyBachelorThesisBifrost LANGUAGES CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED True)
set(CMAKE_CXX_EXTENSIONS OFF)

if(UNIX)
    if(APPLE)
        set(CMAKE_MACOSX_RPATH TRUE)
    endif()

    set(CMAKE_BUILD_RPATH "${CMAKE_SOURCE_DIR}/bifrost_build/lib")
    
    if(APPLE)
        set(CMAKE_INSTALL_RPATH "@executable_path/../lib")
    else()
        set(CMAKE_INSTALL_RPATH "$ORIGIN/../lib")
    endif()
    
    set(CMAKE_SKIP_BUILD_RPATH FALSE)
    set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
endif()

# --- Use local Bifrost ---
set(BIFROST_HEADER_SEARCH_PATH ${CMAKE_SOURCE_DIR})

find_library(BIFROST_LIBRARY
             NAMES bifrost
             HINTS "${CMAKE_SOURCE_DIR}/bifrost_build/lib")

message(STATUS "Bifrost header search path for compiler (for #include \"bifrost/...\"): ${BIFROST_HEADER_SEARCH_PATH}")
message(STATUS "Bifrost library found: ${BIFROST_LIBRARY}")

if(NOT IS_DIRECTORY "${CMAKE_SOURCE_DIR}/bifrost/src")
    message(FATAL_ERROR "Bifrost source directory ('bifrost/src') not found in ${CMAKE_SOURCE_DIR}. Check your local Bifrost copy and structure.")
endif()

# Check if find_library was successful
if(NOT BIFROST_LIBRARY)
    message(FATAL_ERROR "Bifrost library could not be found. Searched in '${CMAKE_SOURCE_DIR}/bifrost_build/lib'. Check the path and ensure Bifrost was compiled.")
endif()

# --- Dependencies ---
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)

# --- Compiler Warnings ---
if(CMAKE_COMPILER_IS_GNUCXX OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    set(COMMON_COMPILE_OPTIONS -Wall -Wextra -Wpedantic)
else()
    set(COMMON_COMPILE_OPTIONS "")
endif()

# --- MAX_KMER_SIZE ---
set(BIFROST_MAX_KMER_SIZE 832 CACHE STRING "MAX_KMER_SIZE used by the linked Bifrost library")
add_compile_definitions(MAX_KMER_SIZE=${BIFROST_MAX_KMER_SIZE})

# --- Source Files ---
set(PATH_ANNOTATION_COMMON_SOURCES
    src/PathAnnotator.cpp
)

set(GRAPH_GENERATOR_SOURCES
    src/graph_generator.cpp
    ${PATH_ANNOTATION_COMMON_SOURCES}
)

set(BIFROSTASM_SOURCES
    src/main.cpp
    src/ReconstructionStrategy.cpp
    # assemblers and scaffolder here

    # src/assemblers/TemplateAssembler.cpp
    src/assemblers/BasicAssembler.cpp
    src/assemblers/ForkAwareAssembler.cpp
    src/assemblers/BestScorePathAssembler.cpp
    src/assemblers/GuidedLinearAssembler.cpp
    src/assemblers/ExploringAssembler.cpp
    src/assemblers/ExploringHCAssembler.cpp
    src/assemblers/LoopResolvingBeamAssembler.cpp
    src/assemblers/AdaptiveLookaheadBeamAssembler.cpp
    src/assemblers/ContextualBeamAssembler.cpp

    # src/scaffolders/TemplateScaffolder.cpp
    src/scaffolders/SimpleConcatScaffolder.cpp
    ${PATH_ANNOTATION_COMMON_SOURCES}
)

set(GENOME_RECONSTRUCTOR_SOURCES
    src/genome_reconstructor.cpp 
    ${PATH_ANNOTATION_COMMON_SOURCES}  
)

# --- Function to configure a target ---
function(configure_executable target_name sources)
    add_executable(${target_name} ${sources})
    target_include_directories(${target_name} PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src 
        ${BIFROST_HEADER_SEARCH_PATH}  
        ${ZLIB_INCLUDE_DIRS}         
    )
    target_link_libraries(${target_name} PRIVATE
        ${BIFROST_LIBRARY}
        ZLIB::ZLIB
        Threads::Threads
    )
    if(COMMON_COMPILE_OPTIONS)
        target_compile_options(${target_name} PRIVATE ${COMMON_COMPILE_OPTIONS})
    endif()

    target_compile_features(${target_name} PRIVATE cxx_std_17)

    if(CMAKE_BUILD_TYPE STREQUAL "Debug")
        target_compile_options(${target_name} PRIVATE -g)
    else()
        target_compile_options(${target_name} PRIVATE -O3 -DNDEBUG)
    endif()
    
endfunction()

# --- Create Executables ---
configure_executable(bifrostasm "${BIFROSTASM_SOURCES}")
configure_executable(branch_counter "src/branch_counter.cpp")
configure_executable(graph_generator "${GRAPH_GENERATOR_SOURCES}")
configure_executable(genome_reconstructor "${GENOME_RECONSTRUCTOR_SOURCES}")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)