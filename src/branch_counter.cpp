/*
 * branch_counter_traversal.cpp
 *
 * This tool analyzes the branching structure within a Bifrost Colored de Bruijn Graph.
 * It traverses the graph to count the in-degree (predecessors) and out-degree
 * (successors) for each unitig, strictly within its own color(s). The output
 * is a histogram of these degrees per color, which helps quantify assembly complexity.
 */
#include <iostream>
#include <vector>
#include <string>
#include <filesystem>
#include <map>
#include <queue>
#include <iomanip>
#include <getopt.h>
#include <optional>

#include "bifrost/ColoredCDBG.hpp"
#include "bifrost/Kmer.hpp"
#include "ReconstructionCommon.hpp"

using namespace assemblypipeline;
namespace fs = std::filesystem;

// Holds separate histograms for successor and predecessor degrees.
struct DegreeHistograms {
    std::map<size_t, size_t> successor_histogram;
    std::map<size_t, size_t> predecessor_histogram;
};

// Traverses a graph component and counts same-color neighbors for each unitig.
void countNeighborsWithTraversal(
    MyGraph& ccdbg,
    std::map<size_t, DegreeHistograms>& per_color_histograms,
    std::optional<size_t> target_color_id)
{
    per_color_histograms.clear();
    const size_t num_colors = ccdbg.getNbColors();

    if (target_color_id && *target_color_id >= num_colors) {
        std::cerr << "Error: Provided --color-id " << *target_color_id << " is out of bounds." << std::endl;
        return;
    }

    // Reset traversal state for all unitigs before starting.
    for (auto& ucm : ccdbg) {
        ucm.getData()->getData(ucm)->reset();
    }

    // Iterate through all unitigs to find starting points for traversal.
    for (auto& start_unitig : ccdbg) {
        TraversalState* start_data = start_unitig.getData()->getData(start_unitig);

        // Start a new traversal only from an unvisited unitig that has the target color (if specified).
        if (!start_data->is_initial() || (target_color_id && !unitigHasColor(start_unitig, *target_color_id))) {
            continue;
        }

        std::queue<MyUnitigMap> q;
        start_data->set_seen();
        q.push(start_unitig);

        // Standard Breadth-First Search (BFS) to traverse the component.
        while (!q.empty()) {
            MyUnitigMap current_ucm = q.front();
            q.pop();
            current_ucm.getData()->getData(current_ucm)->set_visited();

            // Determine which colors to analyze for the current unitig.
            const size_t c_start = target_color_id.value_or(0);
            const size_t c_end = target_color_id.value_or(num_colors - 1);

            for (size_t c = c_start; c <= c_end; ++c) {
                if (unitigHasColor(current_ucm, c)) {
                    size_t successors_in_color = 0;
                    for (const auto& succ : current_ucm.getSuccessors()) {
                        if (unitigHasColor(succ, c)) successors_in_color++;
                    }
                    per_color_histograms[c].successor_histogram[successors_in_color]++;

                    size_t predecessors_in_color = 0;
                    for (const auto& pred : current_ucm.getPredecessors()) {
                        if (unitigHasColor(pred, c)) predecessors_in_color++;
                    }
                    per_color_histograms[c].predecessor_histogram[predecessors_in_color]++;
                }
            }

            // Enqueue all unvisited neighbors.
            auto enqueue_neighbors = [&](const auto& neighbors) {
                for (auto& neighbor : neighbors) {
                    TraversalState* neighbor_data = neighbor.getData()->getData(neighbor);
                    if (neighbor_data->is_initial() && (!target_color_id || unitigHasColor(neighbor, *target_color_id))) {
                        neighbor_data->set_seen();
                        q.push(neighbor);
                    }
                }
            };
            enqueue_neighbors(current_ucm.getSuccessors());
            enqueue_neighbors(current_ucm.getPredecessors());
        }
    }
}

// Prints a histogram map to the console in a readable format.
void print_histogram(const std::map<size_t, size_t>& histogram, const std::string& label) {
    std::cout << std::left << std::setw(15) << label + ":";
    if (histogram.empty()) {
        std::cout << " No unitig ends found for this color." << std::endl;
        return;
    }
    bool first = true;
    for (const auto& [degree, count] : histogram) {
        if (!first) std::cout << ", ";
        std::cout << degree << " neighbors (" << count << "x)";
        first = false;
    }
    std::cout << std::endl;
}

// Prints usage information for the program.
void print_usage(const char* program_name) {
    std::cerr << "Usage: " << program_name << " -g <graph_prefix> [-c <color_id>]\n"
              << "  -g, --graph-prefix   : Prefix for Bifrost graph files (GFA/BFG, COLOR).\n"
              << "  -c, --color-id       : (Optional) Analyze only this specific color ID.\n"
              << "  -h, --help           : Show this help message." << std::endl;
}

// Main entry point: parses arguments, loads graph, runs analysis, prints results.
int main(int argc, char* argv[]) {
    std::string graph_prefix;
    std::optional<size_t> target_color_id;

    static struct option long_options[] = {
        {"graph-prefix", required_argument, 0, 'g'},
        {"color-id",     required_argument, 0, 'c'},
        {"help",         no_argument,       0, 'h'},
        {0, 0, 0, 0}};

    int opt_char;
    while ((opt_char = getopt_long(argc, argv, "g:c:h", long_options, nullptr)) != -1) {
        switch (opt_char) {
            case 'g': graph_prefix = optarg; break;
            case 'c': target_color_id = std::stoul(optarg); break;
            case 'h': print_usage(argv[0]); return 0;
            default: return 1;
        }
    }

    if (graph_prefix.empty()) {
        std::cerr << "Error: A graph prefix (-g) must be provided." << std::endl;
        return 1;
    }

    // --- Graph Loading ---
    MyGraph ccdbg;
    std::string graph_file_to_load;
    if (fs::exists(graph_prefix + ".bfg")) graph_file_to_load = graph_prefix + ".bfg";
    else if (fs::exists(graph_prefix + ".gfa.gz")) graph_file_to_load = graph_prefix + ".gfa.gz";
    else if (fs::exists(graph_prefix + ".gfa")) graph_file_to_load = graph_prefix + ".gfa";
    else {
        std::cerr << "Error: Could not find graph file (.bfg, .gfa, .gfa.gz) for prefix: " << graph_prefix << std::endl;
        return 1;
    }

    std::string color_path = graph_prefix + ".color.bfg";
    if (!fs::exists(color_path)) {
        std::cerr << "Error: Color file not found: " << color_path << std::endl;
        return 1;
    }

    std::cout << "--- Loading Graph: " << graph_prefix << " ---" << std::endl;
    // Graph loading is done with a single thread for simplicity.
    if (!ccdbg.read(graph_file_to_load, color_path, 1)) {
        std::cerr << "Error loading graph. Please check file integrity and paths." << std::endl;
        return 1;
    }

    Kmer::set_k(ccdbg.getK());
    const size_t num_colors = ccdbg.getNbColors();
    std::cout << "Graph loaded successfully. k=" << ccdbg.getK() << ", Colors=" << num_colors << std::endl;

    // --- Analysis & Results ---
    std::map<size_t, DegreeHistograms> per_color_hists;
    countNeighborsWithTraversal(ccdbg, per_color_hists, target_color_id);

    std::cout << "\n--- Branching Analysis Results ---" << std::endl;
    const auto color_names = ccdbg.getColorNames();

    // Print results for either the single target color or all colors.
    if (target_color_id) {
        size_t c = *target_color_id;
        std::string c_name = (c < color_names.size()) ? fs::path(color_names[c]).filename().string() : "N/A";
        std::cout << "\n--- Color " << c << " (" << c_name << ") ---" << std::endl;
        if (per_color_hists.count(c)) {
            print_histogram(per_color_hists.at(c).predecessor_histogram, "Predecessors");
            print_histogram(per_color_hists.at(c).successor_histogram,   "Successors");
        } else {
            print_histogram({}, "Predecessors");
            print_histogram({}, "Successors");
        }
    } else {
        for (size_t c = 0; c < num_colors; ++c) {
            std::string c_name = (c < color_names.size()) ? fs::path(color_names[c]).filename().string() : "N/A";
            std::cout << "\n--- Color " << c << " (" << c_name << ") ---" << std::endl;
            if (per_color_hists.count(c)) {
                print_histogram(per_color_hists.at(c).predecessor_histogram, "Predecessors");
                print_histogram(per_color_hists.at(c).successor_histogram,   "Successors");
            } else {
                print_histogram({}, "Predecessors");
                print_histogram({}, "Successors");
            }
        }
    }

    std::cout << "\n--- Analysis complete for: " << graph_prefix << " ---\n" << std::endl;
    return 0;
}
