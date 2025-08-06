/**
 * @file graph_generator.cpp
 * @brief Constructs Colored Compacted de Bruijn Graphs (CCDBGs) from genomic data.
 *
 * This program serves as a pipeline for building de Bruijn graphs using the Bifrost library.
 * A de Bruijn graph is a data structure used in bioinformatics to represent a set of sequences
 * by breaking them down into smaller, overlapping k-mers. The "colored" aspect means we
 * keep track of which original genome each k-mer came from. This is incredibly useful for
 * comparative genomics.
 *
 * The workflow is straightforward:
 * 1. Parse command-line arguments to get input files, k-mer sizes, and other settings.
 * 2. For each specified k-mer size, build the graph structure in memory.
 * 3. If requested, annotate the graph with extra information (e.g., pathing data).
 * 4. Write the final, potentially annotated, graph to disk in GFA and Bifrost's binary format.
 *
 * The code is templated to allow different types of data to be attached to the graph's
 * unitigs, making it flexible for various downstream analyses.
 */
#include <iostream>
#include <vector>
#include <string>
#include <filesystem>
#include <stdexcept>
#include <thread>
#include <algorithm>
#include <chrono>

#include "bifrost/ColoredCDBG.hpp"
#include "PathAnnotationData.hpp"
#include "PathAnnotator.hpp"
#include "TraversalState.hpp"

namespace fs = std::filesystem;

// Defines the type of custom data we can attach to each unitig in the graph.
enum class AnnotationType
{
    None,           // No custom data, just the basic graph structure.
    PathAnnotation, // Attach data about which genomes form paths through unitigs.
    TraversalState  // Attach data for tracking state during graph traversals.
};

// A simple helper to ensure a file exists before we try to use it.
bool fileExists(const std::string &filename)
{
    try {
        return fs::exists(filename) && fs::is_regular_file(filename);
    } catch (const fs::filesystem_error &e) {
        std::cerr << "Filesystem error checking file " << filename << ": " << e.what() << std::endl;
        return false;
    }
}

// Prints a helpful usage message to the console.
void printUsage(const char *programName)
{
    std::cerr << "Usage: " << programName << " <base_name> -g <genomes...> -k <k-values...> [--annotate <type>]" << std::endl;
    std::cerr << "  <base_name>        : Prefix for output graph files (e.g., 'salmonella')." << std::endl;
    std::cerr << "  -g <genomes...>    : One or more input genome files (FASTA/FASTQ, gzipped)." << std::endl;
    std::cerr << "  -k <k-values...>   : One or more integer k-mer sizes." << std::endl;
    std::cerr << "  --annotate <type>  : (Optional) 'PathAnnotationData' or 'TraversalState'." << std::endl;
    std::cerr << "Output graphs are saved in the './graphs/' directory." << std::endl;
}

/**
 * @brief Constructs the CCDBG object in memory using Bifrost.
 * @return A ColoredCDBG object. If building fails, the graph will be empty.
 */
template <typename CustomDataType = void>
ColoredCDBG<CustomDataType> buildGraph(const CCDBG_Build_opt &opt, int kVal)
{
    ColoredCDBG<CustomDataType> ccdbg(kVal);

    std::cout << "Building graph structure with k=" << kVal << "..." << std::endl;
    auto start_time = std::chrono::high_resolution_clock::now();
    if (!ccdbg.buildGraph(opt)) {
        std::cerr << "Error building graph structure for k=" << kVal << "." << std::endl;
        return ColoredCDBG<CustomDataType>();
    }
    auto end_time = std::chrono::high_resolution_clock::now();
    std::cout << "Graph structure built in " << std::chrono::duration<double>(end_time - start_time).count() << "s." << std::endl;

    if (opt.outputColors) {
        std::cout << "Building colors for k=" << kVal << "..." << std::endl;
        start_time = std::chrono::high_resolution_clock::now();
        if (!ccdbg.buildColors(opt)) {
            std::cerr << "Error building colors for k=" << kVal << "." << std::endl;
            return ColoredCDBG<CustomDataType>();
        }
        end_time = std::chrono::high_resolution_clock::now();
        std::cout << "Colors built in " << std::chrono::duration<double>(end_time - start_time).count() << "s." << std::endl;
    }
    return ccdbg;
}

/**
 * @brief Saves the constructed graph to disk.
 * @return True on success, false on failure.
 */
template <typename CustomDataType>
bool writeGraph(const ColoredCDBG<CustomDataType> &ccdbg, const CCDBG_Build_opt &opt)
{
    std::cout << "Writing graph files for k=" << opt.k << "..." << std::endl;
    auto start_time = std::chrono::high_resolution_clock::now();
    if (!ccdbg.write(opt.prefixFilenameOut, opt.nb_threads, opt.writeIndexFile, opt.compressOutput, opt.verbose)) {
        std::cerr << "Error writing graph files for k=" << opt.k << "." << std::endl;
        return false;
    }
    auto end_time = std::chrono::high_resolution_clock::now();
    std::cout << "Files written for k=" << opt.k << " in " << std::chrono::duration<double>(end_time - start_time).count() << "s." << std::endl;
    return true;
}

int main(int argc, char *argv[])
{
    if (argc < 6) {
        printUsage(argv[0]);
        return 1;
    }

    std::string baseName = argv[1];
    std::vector<std::string> genomeFiles;
    std::vector<int> kValues;
    AnnotationType annotationType = AnnotationType::None;
    std::string annotationTypeStr;

    // --- Argument Parsing ---
    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-g") {
            while (i + 1 < argc && argv[i + 1][0] != '-') { genomeFiles.push_back(argv[++i]); }
        } else if (arg == "-k") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                try { kValues.push_back(std::stoi(argv[++i])); }
                catch (const std::invalid_argument &) { std::cerr << "Error: Invalid k-mer value: " << argv[i] << std::endl; return 1; }
            }
        } else if (arg == "--annotate" && i + 1 < argc) {
            annotationTypeStr = argv[++i];
            if (annotationTypeStr == "PathAnnotationData") { annotationType = AnnotationType::PathAnnotation; }
            else if (annotationTypeStr == "TraversalState") { annotationType = AnnotationType::TraversalState; }
            else { std::cerr << "Error: Unknown annotation type '" << annotationTypeStr << "'." << std::endl; return 1; }
        } else {
            std::cerr << "Error: Unrecognized or incomplete argument '" << arg << "'." << std::endl; return 1;
        }
    }

    // --- Input Validation ---
    if (genomeFiles.empty() || kValues.empty()) {
        std::cerr << "Error: Genome files (-g) and k-mer sizes (-k) are required." << std::endl; return 1;
    }
    for (const auto &file : genomeFiles) {
        if (!fileExists(file)) { std::cerr << "Error: Input file not found: " << file << std::endl; return 1; }
    }

    // --- Directory and Bifrost Setup ---
    std::string graphDir = "./graphs";
    fs::create_directories(graphDir);
    unsigned int num_threads = std::max(1u, std::thread::hardware_concurrency());
    std::cout << "Using " << num_threads << " threads. Output directory: " << graphDir << std::endl;

    CCDBG_Build_opt common_opt;
    common_opt.nb_threads = num_threads;
    common_opt.verbose = true;
    common_opt.outputGFA = true;
    common_opt.outputColors = true;
    common_opt.compressOutput = true;
    common_opt.writeIndexFile = true;
    common_opt.useMercyKmers = true;

    // --- Main Processing Loop ---
    for (int kVal : kValues) {
        Kmer::set_k(kVal);

        CCDBG_Build_opt current_k_opt = common_opt;
        current_k_opt.k = kVal;
        std::string annotationSuffix = (annotationType != AnnotationType::None) ? "_" + annotationTypeStr : "";
        current_k_opt.prefixFilenameOut = graphDir + "/" + baseName + annotationSuffix + "_k" + std::to_string(kVal);
        current_k_opt.filename_ref_in = genomeFiles;

        std::cout << "\n--- Processing for k=" << kVal << " (prefix: " << current_k_opt.prefixFilenameOut << ") ---" << std::endl;

        switch (annotationType) {
            case AnnotationType::PathAnnotation: {
                std::cout << "Building graph with PathAnnotationData..." << std::endl;
                auto graph = buildGraph<PathAnnotationData>(current_k_opt, kVal);
                if (graph.size() == 0) { std::cerr << "Failed graph building for k=" << kVal << ".\n"; continue; }
                
                std::cout << "Annotating paths..." << std::endl;
                auto start_annot = std::chrono::high_resolution_clock::now();
                PathAnnotator(graph, genomeFiles, kVal).annotate_paths();
                auto end_annot = std::chrono::high_resolution_clock::now();
                std::cout << "Annotation finished in " << std::chrono::duration<double>(end_annot - start_annot).count() << "s." << std::endl;

                writeGraph(graph, current_k_opt);
                break;
            }
            case AnnotationType::TraversalState: {
                std::cout << "Building graph with TraversalState..." << std::endl;
                auto graph = buildGraph<TraversalState>(current_k_opt, kVal);
                if (graph.size() > 0) writeGraph(graph, current_k_opt);
                else std::cerr << "Failed graph processing for k=" << kVal << ".\n";
                break;
            }
            case AnnotationType::None:
            default: {
                std::cout << "Building graph with no custom annotation..." << std::endl;
                auto graph = buildGraph<>(current_k_opt, kVal);
                if (graph.size() > 0) writeGraph(graph, current_k_opt);
                else std::cerr << "Failed graph processing for k=" << kVal << ".\n";
                break;
            }
        }
        std::cout << "Successfully completed graph processing for k=" << kVal << std::endl;
    }

    std::cout << "\nAll k-mer sizes processed." << std::endl;
    return 0;
}
