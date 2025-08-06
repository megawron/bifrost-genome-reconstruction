/*
 * PathAnnotationData.hpp
 *
 * This header defines the PathAnnotationData class, which is intended for use as
 * custom data associated with unitigs in a Bifrost graph (ColoredCDBG).
 * It's designed to store path information for specific colors (e.g., samples or genomes).
 * For each color, it can record a sequence of path choices, which could represent
 * traversal decisions at branching points in the graph. The data is serialized
 * into a GFA tag, allowing path information to be stored and retrieved.
 */

#ifndef PATHANNOTATIONDATA_HPP
#define PATHANNOTATIONDATA_HPP

#include <string>
#include <map>
#include <array>
#include <vector>
#include <sstream>
#include <cstdint>

#include "bifrost/ColoredCDBG.hpp"

// Forward declaration
class PathAnnotationData;

// Type alias for color IDs for clarity
using color_t = uint32_t;

// The custom data class for annotating paths on unitigs.
class PathAnnotationData : public CCDBG_Data_t<PathAnnotationData> {
public:
    // Holds the path choices for a single color.
    // Limited to 4 choices to keep the data structure small.
    struct Paths {
        std::array<uint32_t, 4> values{};
        uint8_t count = 0;
    };

    // Maps a color ID to its recorded path choices.
    std::map<color_t, Paths> paths;

    PathAnnotationData() = default;

    // Returns the name of the custom data, used for GFA tags.
    static const std::string get_name() {
        return "DA";
    }

    // Records the start of a path for a given color.
    void addStart(color_t color_id) {
        Paths& list = paths[color_id];
        if (list.count < 4) {
            list.values[list.count] = 0; // 0 conventionally represents the start.
            list.count++;
        }
    }

    // Records a path choice (e.g., at a branch) for a given color.
    void addPathChoice(color_t color_id, uint8_t choice_index) {
        Paths& list = paths[color_id];
        if (list.count < 4) {
            list.values[list.count] = choice_index + 1; // Choices are 1-based.
            list.count++;
        }
    }

    // --- Bifrost Custom Data API Functions ---

    // Serialize
    std::string serialize(const const_UnitigMap<PathAnnotationData>& um_context) const {
        return return_string_serialized();
    }
    std::string serialize(const const_UnitigColorMap<PathAnnotationData>& um_context) const {
        return return_string_serialized();
    }

    // Clear
    void clear(const UnitigMap<PathAnnotationData>&) { paths.clear(); }
    void clear(const UnitigColorMap<PathAnnotationData>&) { paths.clear(); }

    // Concat
    void concat(const UnitigMap<PathAnnotationData>& um_dest, const const_UnitigMap<PathAnnotationData>&) { this->clear(um_dest); }
    void concat(const UnitigColorMap<PathAnnotationData>& um_dest, const const_UnitigColorMap<PathAnnotationData>&) { this->clear(um_dest); }

    // Merge
    void merge(const UnitigMap<PathAnnotationData>& um_dest, const const_UnitigMap<PathAnnotationData>&) { this->clear(um_dest); }
    void merge(const UnitigColorMap<PathAnnotationData>& um_dest, const const_UnitigColorMap<PathAnnotationData>&) { this->clear(um_dest); }

private:
    // Helper function to generate the serialized string representation.
    // Format: C<color_id>:<val1>,<val2>|C<color_id2>:<val1>...
    std::string return_string_serialized() const {
        if (paths.empty()) {
            return "";
        }
        
        std::stringstream ss;
        bool first_color = true;
        for (const auto& pair : paths) {
            if (!first_color) {
                ss << "|";
            }
            ss << "C" << pair.first << ":";
            for (uint8_t i = 0; i < pair.second.count; ++i) {
                ss << pair.second.values[i] << (i == pair.second.count - 1 ? "" : ",");
            }
            first_color = false;
        }
        return ss.str();
    }
};

using PathAnnotationDataAccessor = DataAccessor<PathAnnotationData>;
using PathAnnotationDataStorage = DataStorage<PathAnnotationData>;
using PathAnnotationUnitigMap = UnitigMap<PathAnnotationDataAccessor, PathAnnotationDataStorage>;

#endif