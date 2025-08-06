/*
 * PathAnnotator.cpp
 *
 * This class annotates paths in a colored de Bruijn graph.
 * It takes reference genome sequences and traces them through the graph,
 * marking the unitigs that form the path. The core logic handles
 * finding starting points, traversing successors, and resolving branches
 * based on the reference sequence. It's designed to work with gzipped
 * FASTA files and maps them to colors already present in the graph.
 */

#include "PathAnnotator.hpp"
#include "bifrost/Kmer.hpp"
#include "bifrost/Common.hpp"

#include <iostream>
#include <filesystem>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>
#include <map>
#include <zlib.h>

namespace fs = std::filesystem;

// Checks if a unitig contains a specific color.
bool has_color_on_unitig(const MyUnitigMap& um, uint32_t target_color_id) {
    if (um.isEmpty) return false;

    auto accessor = um.getData();
    if (!accessor) return false;

    const UnitigColors* colors_obj = accessor->getUnitigColors(um);
    return colors_obj ? (colors_obj->size(um, target_color_id) > 0) : false;
}

// --- PathAnnotator Class Implementation ---

PathAnnotator::PathAnnotator(MyCDBG& graph, const std::vector<std::string>& genome_files, int kmer_size)
    : ccdbg(graph), genome_files(genome_files), k(kmer_size) {
    if (kmer_size <= 0) {
        throw std::invalid_argument("K-mer size must be a positive integer.");
    }
    Kmer::set_k(kmer_size);
}

void PathAnnotator::annotate_paths() {
    std::cout << "Starting path annotation..." << std::endl;
    map_genome_files_to_graph_colors();

    for (const auto& file_path : this->genome_files) {
        process_genome_file(file_path);
    }
    std::cout << "Path annotation finished." << std::endl;
}

void PathAnnotator::process_genome_file(const std::string& genome_file_path) {
    auto it = file_basename_to_color_id_map.find(genome_file_path);
    if (it == file_basename_to_color_id_map.end()) {
        std::cerr << "Warning: No color mapping found for file: " << genome_file_path << ". Skipping." << std::endl;
        return;
    }

    uint32_t current_color_id = it->second;
    std::cout << "  Processing " << genome_file_path << " (Color ID " << current_color_id << ")" << std::endl;

    std::vector<ContigData> contigs = read_sequences_from_file(genome_file_path);
    if (contigs.empty()) {
        std::cerr << "Warning: No sequences read from " << genome_file_path << ". Skipping." << std::endl;
        return;
    }

    for (const auto& contig : contigs) {
        if (contig.sequence.length() >= static_cast<size_t>(this->k)) {
            annotate_contig_path(contig.name, contig.sequence, current_color_id);
        } else {
            std::cout << "    Skipping contig '" << contig.name << "' (length " << contig.sequence.length() << " < k)." << std::endl;
        }
    }
}

// For a given contig, find paths in the graph that match the sequence.
void PathAnnotator::annotate_contig_path(const std::string& contig_name, const std::string& contig_sequence, uint32_t genome_color_id) {
    size_t master_ref_pos = 0;

    // DEBUG: Announce which contig/reference is being processed.
    std::cout << "      Annotating path for contig: '" << contig_name << "' (Color ID " << genome_color_id << ")" << std::endl;
    std::cout << "        Full reference contig sequence: " << (contig_sequence.length() > 80 ? contig_sequence.substr(0, 80) + "..." : contig_sequence) << std::endl;

    // Slide a window across the entire reference contig.
    while (master_ref_pos + this->k <= contig_sequence.length()) {
        Kmer start_kmer(contig_sequence.substr(master_ref_pos, this->k).c_str());
        MyUnitigMap current_um = ccdbg.find(start_kmer);

        // If the k-mer doesn't exist on a unitig with the correct color, skip it and move on.
        if (current_um.isEmpty || !has_color_on_unitig(current_um, genome_color_id)) {
            master_ref_pos++;
            continue;
        }

        // DEBUG: Found a starting point.
        std::cout << "        [+] Found path start at ref_pos " << master_ref_pos << " with k-mer " << start_kmer.toString() << std::endl;

        // Found a valid starting point for a path segment. Mark it.
        auto* data = current_um.getData()->getData(current_um);
        data->addStart(genome_color_id);

        size_t current_ref_pos = master_ref_pos;
        size_t total_path_length = 0;

        // Traverse the graph from this starting unitig.
        while (!current_um.isEmpty) {
            std::string unitig_str = current_um.mappedSequenceToString();
            // DEBUG: Info about current unitig
            std::cout << "          > Traversing unitig (len=" << unitig_str.length() << "). Current ref_pos: " << current_ref_pos << std::endl;

            // Calculate how far we can advance along the reference contig by traversing this unitig.
            size_t advance_distance;
            if (total_path_length == 0) { // First unitig in path
                size_t start_kmer_offset = current_um.dist;
                advance_distance = unitig_str.length() - start_kmer_offset;
            } else { // Subsequent unitigs
                advance_distance = unitig_str.length() - (this->k - 1);
            }
            total_path_length += advance_distance;

            size_t next_kmer_ref_pos = current_ref_pos + advance_distance;
            if (next_kmer_ref_pos + this->k > contig_sequence.length()) {
                std::cout << "          > Path end: extends beyond reference contig." << std::endl;
                break; // Path traversal would go past the end of the contig.
            }

            // Collect all valid successors that have the required color.
            std::vector<PathAnnotator::SuccessorChoice> candidates;
            auto successors = current_um.getSuccessors();

            for (const auto& next_um : successors) {
                if (has_color_on_unitig(next_um, genome_color_id) && next_um.mappedSequenceToString().length() >= static_cast<size_t>(this->k)) {
                    Kmer connecting_kmer(next_um.mappedSequenceToString().substr(0, this->k).c_str());
                    candidates.emplace_back(PathAnnotator::SuccessorChoice{MyUnitigMap(next_um), connecting_kmer});
                }
            }

            MyUnitigMap chosen_successor;

            if (candidates.empty()) {
                std::cout << "            Path end: No valid successors with color " << genome_color_id << "." << std::endl;
                break; // Dead end.
            } else if (candidates.size() == 1) {
                // Unambiguous path, take the only option.
                chosen_successor = candidates[0].um;
                std::cout << "            Unambiguous path. Taking the only successor." << std::endl;
            } else {
                // Branching point. Find the successor whose starting k-mer matches the reference sequence.
                Kmer expected_ref_kmer = Kmer(contig_sequence.substr(next_kmer_ref_pos, this->k).c_str()).rep();
                std::cout << "            Branching point (" << candidates.size() << " candidates). Ref expects k-mer " << expected_ref_kmer.toString() << " at pos " << next_kmer_ref_pos << "." << std::endl;

                for (size_t i = 0; i < candidates.size(); ++i) {
                     std::cout << "              - Candidate " << i << " starts with k-mer " << candidates[i].kmer_in_path_dir.rep().toString() << std::endl;
                }

                auto it = std::find_if(candidates.begin(), candidates.end(),
                                       [&](const SuccessorChoice& choice) {
                                           return choice.kmer_in_path_dir.rep() == expected_ref_kmer;
                                       });

                if (it != candidates.end()) {
                    // Match found. Record which branch was taken and continue.
                    size_t choice_idx = std::distance(candidates.begin(), it);
                    std::cout << "            Match found! Choosing candidate " << choice_idx << "." << std::endl;
                    auto* current_data = current_um.getData()->getData(current_um);
                    current_data->addPathChoice(genome_color_id, static_cast<uint8_t>(choice_idx));
                    chosen_successor = it->um;
                } else {
                    std::cout << "            Path end: Branch mismatch. No candidate matches reference." << std::endl;
                    break; // None of the branches match the reference sequence.
                }
            }

            // Move to the chosen successor.
            current_um = chosen_successor;
            current_ref_pos = next_kmer_ref_pos;
        }

        // Advance the master position in the reference contig.
        // Jump by the full length of the path we just found. If no path was found, just step by 1.
        size_t advance_by = (total_path_length > 0) ? total_path_length : 1;
        std::cout << "        Finished segment. Total path length: " << total_path_length << ". Advancing master_ref_pos by " << advance_by << "." << std::endl << std::endl;
        master_ref_pos += advance_by;
    }
}

// Establishes a mapping between input file names and their corresponding color IDs in the graph.
void PathAnnotator::map_genome_files_to_graph_colors() {
    const auto& color_names_in_graph = ccdbg.getColorNames();
    std::cout << "  Mapping " << this->genome_files.size() << " input files to " << color_names_in_graph.size() << " graph colors..." << std::endl;

    for (const std::string& genome_file_path : this->genome_files) {
        std::string cleaned_input_fn = get_cleaned_basename(genome_file_path);
        bool found = false;
        for (size_t i = 0; i < color_names_in_graph.size(); ++i) {
            if (get_cleaned_basename(color_names_in_graph[i]) == cleaned_input_fn) {
                this->file_basename_to_color_id_map[genome_file_path] = static_cast<uint32_t>(i);
                found = true;
                break;
            }
        }
        if (!found) {
             std::cout << "    Info: No color match in graph for file: " << genome_file_path << std::endl;
        }
    }
}

// Cleans up a file path to get a base name, removing common extensions.
std::string PathAnnotator::get_cleaned_basename(const std::string& original_name) {
    if (original_name.empty()) return "unknown";

    std::string filename = fs::path(original_name).filename().string();
    const std::vector<std::string> extensions = {".gz", ".fasta", ".fna", ".fa"};

    // Repeatedly strip extensions from the end.
    for (const auto& ext : extensions) {
        while (filename.length() > ext.length() &&
               filename.substr(filename.length() - ext.length()) == ext) {
            filename = filename.substr(0, filename.length() - ext.length());
        }
    }
    return filename;
}

// Reads contig names and sequences from a (potentially gzipped) FASTA file.
std::vector<PathAnnotator::ContigData> PathAnnotator::read_sequences_from_file(const std::string& file_path) {
    std::vector<ContigData> sequences;

    gzFile fp = gzopen(file_path.c_str(), "r");
    if (fp == Z_NULL) {
        std::cerr << "Error: Could not open file: " << file_path << std::endl;
        return sequences;
    }

    ContigData current_contig;
    char buffer[4096];

    while (gzgets(fp, buffer, sizeof(buffer)) != Z_NULL) {
        std::string line(buffer);
        if (line.empty()) continue;

        // Trim trailing newline/carriage return characters.
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) {
            line.pop_back();
        }

        if (line[0] == '>') {
            if (!current_contig.name.empty() && !current_contig.sequence.empty()) {
                sequences.push_back(current_contig);
            }
            current_contig.name = line.substr(1, line.find_first_of(" \t") - 1);
            current_contig.sequence.clear();
        } else if (!current_contig.name.empty()) {
            // This removes all non-alphabetic characters from sequence lines.
            line.erase(std::remove_if(line.begin(), line.end(), [](char c) { return !std::isalpha(c); }), line.end());
            current_contig.sequence += line;
        }
    }

    // Add the last contig in the file.
    if (!current_contig.name.empty() && !current_contig.sequence.empty()) {
        sequences.push_back(current_contig);
    }

    gzclose(fp);
    return sequences;
}