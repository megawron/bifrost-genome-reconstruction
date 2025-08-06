/**
 * @file genome_reconstructor.cpp
 * @brief Reconstructs genome sequences from an annotated Bifrost graph.
 *
 * This program takes a colored, compacted de Bruijn graph (CCDBG) that has
 * been annotated by the PathAnnotator and reconstructs the original
 * genomes. It identifies starting points for each genome/color
 * and traverses the graph, using pre-calculated annotations at forks to choose
 * the correct path. The resulting sequences are written to a FASTA file.
 */

#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <filesystem>
#include <map>
#include <algorithm>
#include <optional>

// Bifrost library headers for graph manipulation.
#include "bifrost/ColoredCDBG.hpp"
#include "bifrost/Common.hpp"
#include "PathAnnotationData.hpp" // Custom data structure for our annotations.

namespace fs = std::filesystem;

// Define type aliases for clarity.
using MyCDBG = ColoredCDBG<PathAnnotationData>;
using color_t = uint32_t;

// A small helper struct to keep track of where paths begin.
struct StartPoint {
    // The unitig where a path starts, using the full type definition.
    UnitigMap<DataAccessor<PathAnnotationData>, DataStorage<PathAnnotationData>> um;
    // The index of the '0' marker in this unitig's annotation array.
    uint8_t annotation_start_idx;
};

// Prints a helpful message showing the user how to run the program.
void print_usage(const char* program_name) {
    std::cerr << "Usage: " << program_name << " <annotated_graph_prefix> [--color | -c <color_id>]" << std::endl;
    std::cerr << "  Example (all colors): " << program_name << " ./graph/annotated_graph" << std::endl;
    std::cerr << "  Example (one color):  " << program_name << " ./graph/annotated_graph -c 4" << std::endl;
}

int main(int argc, char* argv[]) {
    std::string graph_prefix;
    std::optional<color_t> target_color;

    // --- 1. Parse Command-Line Arguments ---
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if ((arg == "-c" || arg == "--color") && i + 1 < argc) {
            try {
                target_color = std::stoul(argv[++i]);
            } catch (const std::exception& e) {
                std::cerr << "Error: Invalid color ID provided. Must be a number." << std::endl;
                return 1;
            }
        } else {
            if (!graph_prefix.empty()) {
                std::cerr << "Error: Graph prefix provided more than once." << std::endl;
                print_usage(argv[0]);
                return 1;
            }
            graph_prefix = arg;
        }
    }
    if (graph_prefix.empty()) {
        std::cerr << "Error: No graph prefix provided." << std::endl;
        print_usage(argv[0]);
        return 1;
    }
    
    // Construct file paths and check for their existence (including .gz).
    std::string gfa_path = graph_prefix + ".gfa";
    std::string color_path = graph_prefix + ".color.bfg";
    if (!fs::exists(gfa_path) && fs::exists(gfa_path + ".gz")) gfa_path += ".gz";
    if (!fs::exists(gfa_path)) {
        std::cerr << "Error: Graph GFA file not found for prefix " << graph_prefix << std::endl;
        return 1;
    }
    if (!fs::exists(color_path)) {
        std::cerr << "Error: Graph color file not found: " << color_path << std::endl;
        return 1;
    }

    // --- Load the Graph ---
    MyCDBG ccdbg;
    std::cout << "Loading annotated graph from " << gfa_path << "..." << std::endl;
    ccdbg.read(gfa_path, color_path, 1);
    Kmer::set_k(ccdbg.getK());
    const int k = ccdbg.getK();
    std::cout << "Graph loaded successfully. k=" << k << ", Colors=" << ccdbg.getNbColors() << std::endl;

    // --- 2. Find all path starting points (annotation value == 0) ---
    std::map<color_t, std::vector<StartPoint>> start_points_map;
    std::cout << "Scanning graph for all path starts..." << std::endl;
    for (const auto& um : ccdbg) {
        if (um.isEmpty) continue;
        const auto* pad = um.getData()->getData(um);
        if (!pad) continue;
        for (const auto& path_entry : pad->paths) {
            const color_t color = path_entry.first;
            const auto& path_data = path_entry.second;
            for (uint8_t i = 0; i < path_data.count; ++i) {
                if (path_data.values[i] == 0) {
                    start_points_map[color].push_back({um, i});
                }
            }
        }
    }
    size_t total_starts = 0;
    for(const auto& pair : start_points_map) total_starts += pair.second.size();
    std::cout << "Found " << total_starts << " path starts across " << start_points_map.size() << " colors." << std::endl;
    
    if (target_color.has_value()) {
        if (start_points_map.find(target_color.value()) == start_points_map.end()) {
            std::cerr << "Error: Requested color " << target_color.value() << " has no valid starting point." << std::endl;
            return 1;
        }
        std::cout << "Reconstructing only for color: " << target_color.value() << std::endl;
    }

    // --- 3. Prepare Output File ---
    std::string output_fasta_path;
    if (target_color.has_value()) {
        const std::string& color_name = ccdbg.getColorName(target_color.value());
        output_fasta_path = fs::path(color_name).stem().string() + "_reconstructed.fasta";
    } else {
        output_fasta_path = fs::path(graph_prefix).stem().string() + "_reconstructed.fasta";
    }
    std::ofstream out_file(output_fasta_path);
    if (!out_file) {
        std::cerr << "Error: Could not open output file " << output_fasta_path << std::endl;
        return 1;
    }
    std::cout << "Will write reconstructed sequences to: " << output_fasta_path << std::endl;

    // --- 4. Reconstruct each path from its starting point ---
    std::cout << "Reconstructing sequences..." << std::endl;
    std::map<color_t, int> reconstructed_seq_count;
    for (const auto& color_entry : start_points_map) {
        color_t current_color = color_entry.first;
        if (target_color.has_value() && current_color != target_color.value()) continue;

        for (const auto& start_point : color_entry.second) {
            UnitigMap<DataAccessor<PathAnnotationData>, DataStorage<PathAnnotationData>> current_um = start_point.um;
            std::string reconstructed_seq = "";
            bool first_unitig = true;
            uint8_t path_progress_idx = start_point.annotation_start_idx + 1;

            while (!current_um.isEmpty) {
                std::string unitig_seq = current_um.mappedSequenceToString();
                if (first_unitig) {
                    reconstructed_seq = unitig_seq;
                    first_unitig = false;
                } else {
                    reconstructed_seq += unitig_seq.substr(k - 1);
                }

                std::vector<UnitigMap<DataAccessor<PathAnnotationData>, DataStorage<PathAnnotationData>>> candidates;
                for (const auto& succ : current_um.getSuccessors()) {
                    if (succ.getData()->getUnitigColors(succ)->size(succ, current_color) > 0) {
                        candidates.push_back(succ);
                    }
                }

                if (candidates.empty()) break; // Path ends
                else if (candidates.size() == 1) current_um = candidates[0]; // Unambiguous path
                else { // A fork in the road, use annotations to decide
                    const auto* pad = current_um.getData()->getData(current_um);
                    auto it = pad->paths.find(current_color);
                    if (it == pad->paths.end() || path_progress_idx >= it->second.count) {
                        std::cerr << "Warning: Ran out of annotations for color " << current_color << " at a branch. Stopping." << std::endl;
                        break;
                    }
                    // Correction: The choice index from annotations is 1-based, but vector access is 0-based.
                    uint32_t choice_val = it->second.values[path_progress_idx++];
                    if (choice_val == 0) { // Should not happen after a start point
                        std::cerr << "Warning: Unexpected 'start' annotation mid-path for color " << current_color << ". Stopping." << std::endl;
                        break;
                    }
                    uint32_t choice_idx = choice_val - 1;

                    std::sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) {
                        return a.getUnitigHead().rep() < b.getUnitigHead().rep();
                    });
                    if (choice_idx < candidates.size()) {
                        current_um = candidates[choice_idx];
                    } else {
                        std::cerr << "Warning: Invalid choice index " << choice_idx << " for color " << current_color << ". Stopping." << std::endl;
                        break;
                    }
                }
            }
            
            const std::string& color_name = ccdbg.getColorName(current_color);
            out_file << ">" << fs::path(color_name).stem().string() << "_contig_" << reconstructed_seq_count[current_color]
                     << " length=" << reconstructed_seq.length() << std::endl;
            for (size_t i = 0; i < reconstructed_seq.length(); i += 70) {
                out_file << reconstructed_seq.substr(i, 70) << std::endl;
            }
            reconstructed_seq_count[current_color]++;
        }
    }
    std::cout << "Reconstruction complete. Results written to " << output_fasta_path << std::endl;
    return 0;
}
