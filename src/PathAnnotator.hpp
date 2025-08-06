#ifndef PATHANNOTATOR_HPP
#define PATHANNOTATOR_HPP

#include <string>
#include <vector>
#include <map>
#include <cstdint>

#include "bifrost/ColoredCDBG.hpp"
#include "PathAnnotationData.hpp"

// Aliases for the specific graph and unitig map types used in this class.
using MyCDBG = ColoredCDBG<PathAnnotationData>;
using MyUnitigMap = PathAnnotationUnitigMap;

class PathAnnotator {
public:
    PathAnnotator(MyCDBG& graph, const std::vector<std::string>& genome_files, int kmer_size);
    void annotate_paths();

    struct SuccessorChoice {
        MyUnitigMap um;
        Kmer kmer_in_path_dir;
    };

private:
    MyCDBG& ccdbg;
    const std::vector<std::string>& genome_files;
    int k;
    std::map<std::string, uint32_t> file_basename_to_color_id_map;

    struct ContigData { std::string name; std::string sequence; };

    std::vector<ContigData> read_sequences_from_file(const std::string& file_path);
    void process_genome_file(const std::string& genome_file_path);
    void annotate_contig_path(const std::string& contig_name, const std::string& contig_sequence, uint32_t genome_color_id);
    void map_genome_files_to_graph_colors();
    std::string get_cleaned_basename(const std::string& original_name);
};

#endif