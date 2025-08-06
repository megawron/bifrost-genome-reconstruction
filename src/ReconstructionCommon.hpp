#ifndef RECONSTRUCTION_COMMON_HPP
#define RECONSTRUCTION_COMMON_HPP

// This header defines common data structures and helper functions used
// throughout the graph-based assembly reconstruction process. It establishes
// core type aliases for Bifrost objects and provides a central place for
// shared utilities.

#include <string>
#include <vector>
#include "bifrost/ColoredCDBG.hpp"
#include "TraversalState.hpp" // Defines the traversal state data

// Type aliases for Bifrost graph components using our custom traversal state.
using MyGraph = ColoredCDBG<TraversalState>;
using MyConstUnitigMap = UnitigMap<DataAccessor<TraversalState>, DataStorage<TraversalState>, true>;
using MyUnitigMap = UnitigMap<DataAccessor<TraversalState>, DataStorage<TraversalState>, false>;


namespace assemblycomponent {

// Represents a fully assembled contig with detailed information.
struct DetailedContig {
    int id = -1;
    std::string name;
    std::string sequence;
    std::vector<MyConstUnitigMap> unitig_maps; // The path of unitigs forming this contig
    MyConstUnitigMap first_um; // First unitig in the path
    MyConstUnitigMap last_um;  // Last unitig in the path
    double avg_target_color_kmers = 0.0;
    size_t total_bp_length = 0;
    bool is_circular = false;

    // Default constructor
    DetailedContig() = default;

    // Constructor to initialize a new contig
    DetailedContig(int i, const std::string& n, const std::string& seq,
                   const std::vector<MyConstUnitigMap>& maps,
                   double avg_kmers, bool circular = false)
        : id(i), name(n), sequence(seq), unitig_maps(maps),
          avg_target_color_kmers(avg_kmers), total_bp_length(seq.length()),
          is_circular(circular)
    {
        update_ends_from_maps();
    }

    // After modifying the unitig_maps vector, this function must be
    // called to sync the first and last unitig members.
    void update_ends_from_maps() {
        if (!unitig_maps.empty()) {
            first_um = unitig_maps.front();
            last_um = unitig_maps.back();
        } else {
            // Reset if the contig becomes empty
            first_um = MyConstUnitigMap();
            last_um = MyConstUnitigMap();
        }
    }
};

} // namespace assemblycomponent


namespace assemblypipeline {

// Checks if a unitig contains any k-mers from the specified target color.
inline bool unitigHasColor(const MyConstUnitigMap& ucm, size_t target_color_id) {
    const UnitigColors* cols = ucm.getData()->getUnitigColors(ucm);
    return cols != nullptr && cols->size(ucm, target_color_id) > 0;
}

// Counts the number of k-mers of a specific color in a given unitig.
inline size_t getUnitigTargetColorKmerCount(const MyConstUnitigMap& ucm, size_t target_color_id) {
    const UnitigColors* cols = ucm.getData()->getUnitigColors(ucm);
    return cols ? cols->size(ucm, target_color_id) : 0;
}

} // namespace assemblypipeline


#endif // RECONSTRUCTION_COMMON_HPP