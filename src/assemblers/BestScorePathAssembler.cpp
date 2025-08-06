#include "BestScorePathAssembler.hpp"
#include <vector>
#include <string>
#include <iomanip>

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

namespace {

// Helper function: Counts the total number of distinct colors in a unitig.
// This is specific to this assembler's scoring logic, so it remains local.
size_t bsp_getTotalDistinctColorsInUnitig(const MyConstUnitigMap& ucm) {
    const UnitigColors* cols = ucm.getData()->getUnitigColors(ucm);
    if (!cols) return 0;
    
    std::unordered_set<uint32_t> distinct_colors;
    for (auto it = cols->begin(ucm); it != cols->end(); ++it) {
        distinct_colors.insert(it.getColorID());
    }
    return distinct_colors.size();
}

// Internal structure to hold information about a path being built.
struct BestScore_PathData {
    std::vector<MyConstUnitigMap> unitigs_in_path;
    std::string assembled_sequence;
    double sum_target_kmers = 0.0;
    size_t unitig_count = 0;

    void extend_path(const MyConstUnitigMap& ucm, size_t k_val, size_t target_color_id) {
        std::string u_seq = ucm.mappedSequenceToString();
        if (assembled_sequence.empty()) {
            assembled_sequence = u_seq;
        } else {
            if (k_val > 0 && u_seq.length() >= (k_val - 1)) {
                assembled_sequence += u_seq.substr(k_val - 1);
            } else if (u_seq.length() > 0) {
                assembled_sequence += u_seq;
            }
        }
        unitigs_in_path.push_back(ucm);
        sum_target_kmers += static_cast<double>(getUnitigTargetColorKmerCount(ucm, target_color_id));
        unitig_count++;
    }

    double get_average_target_kmers() const {
        if (unitig_count == 0) return 0.0;
        return sum_target_kmers / static_cast<double>(unitig_count);
    }
};

// Internal implementation of the BestScorePath strategy.
std::vector<DetailedContig> generateContigsBestScorePathImpl(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& current_strategy_name)
{
    if (enable_logging) {
        logger << "[BestScorePathAssembler] Strategy: " << current_strategy_name
               << " with TraversalState, Color: " << color_id << ", k: " << k << std::endl;
    }

    std::vector<DetailedContig> generated_contigs;
    int contig_id_counter = 0;

    for (auto& start_node_map : graph) {
        MyUnitigMap start_node = start_node_map;
        
        if (!unitigHasColor(start_node, color_id) || !start_node.getData()->getData(start_node)->is_initial()) {
            continue;
        }

        if (enable_logging) logger << "  Attempting to build contig from start node: "
                                   << start_node.getUnitigHead().rep().toString() << (start_node.strand ? "+" : "-") << std::endl;

        BestScore_PathData current_path_data;
        MyUnitigMap current_ucm = start_node;
        std::vector<MyUnitigMap> current_path_mutable_unitigs;

        while (true) {
            if (current_ucm.isEmpty) break;

            TraversalState* state = current_ucm.getData()->getData(current_ucm);
            if (!state->is_initial()) break;

            state->set_seen();
            current_path_mutable_unitigs.push_back(current_ucm);
            
            current_path_data.extend_path(current_ucm, k, color_id);
            
            MyUnitigMap best_successor_ucm;
            bool best_successor_found = false;
            size_t best_score_target_coverage = 0;
            size_t best_score_total_colors = 0;
            size_t best_score_unitig_length = 0;

            for (auto& succ : current_ucm.getSuccessors()) {
                if (succ.isEmpty) continue;

                TraversalState* succ_state = succ.getData()->getData(succ);
                if (!unitigHasColor(succ, color_id) || !succ_state->is_initial()) {
                    continue;
                }

                size_t current_succ_target_coverage = getUnitigTargetColorKmerCount(succ, color_id);
                size_t current_succ_total_colors = bsp_getTotalDistinctColorsInUnitig(succ);
                size_t current_succ_unitig_length = succ.size;

                bool update_best = false;
                if (!best_successor_found) {
                    update_best = true;
                } else {
                    if (current_succ_target_coverage > best_score_target_coverage) update_best = true;
                    else if (current_succ_target_coverage == best_score_target_coverage) {
                        if (current_succ_total_colors > best_score_total_colors) update_best = true;
                        else if (current_succ_total_colors == best_score_total_colors) {
                            if (current_succ_unitig_length > best_score_unitig_length) update_best = true;
                        }
                    }
                }

                if (update_best) {
                    best_successor_ucm = succ;
                    best_score_target_coverage = current_succ_target_coverage;
                    best_score_total_colors = current_succ_total_colors;
                    best_score_unitig_length = current_succ_unitig_length;
                    best_successor_found = true;
                }
            }

            if (best_successor_found) {
                current_ucm = best_successor_ucm;
            } else {
                break;
            }
        }

        if (!current_path_data.assembled_sequence.empty()) {
            contig_id_counter++;
            std::string contig_name = current_strategy_name + "_Contig" + std::to_string(contig_id_counter) +
                                      "_c" + std::to_string(color_id) + "_k" + std::to_string(k);
            
            DetailedContig new_contig(
                contig_id_counter, contig_name, current_path_data.assembled_sequence,
                current_path_data.unitigs_in_path, current_path_data.get_average_target_kmers());
            generated_contigs.push_back(new_contig);
            
            if (enable_logging) {
                logger << "  Finalized Contig ID " << contig_id_counter << " (Name: " << new_contig.name
                       << ", Length: " << new_contig.total_bp_length << ", Unitigs: " << new_contig.unitig_maps.size()
                       << ", AvgKmers: " << std::fixed << std::setprecision(2) << new_contig.avg_target_color_kmers << ")." << std::endl;
            }

            for (auto& um_to_mark : current_path_mutable_unitigs) {
                um_to_mark.getData()->getData(um_to_mark)->set_visited();
            }
        } else {
            for (auto& um_to_reset : current_path_mutable_unitigs) {
                um_to_reset.getData()->getData(um_to_reset)->reset();
            }
        }
    }

    // Final cleanup
    for(auto& ucm : graph){
        if(ucm.getData()->getData(ucm)->is_seen()) ucm.getData()->getData(ucm)->reset();
    }

    if (enable_logging) logger << current_strategy_name << " finished. Total contigs generated: " << generated_contigs.size() << std::endl;
    return generated_contigs;
}

} // End anonymous namespace

namespace assemblypipeline {

std::vector<DetailedContig> generateContigsBestScorePath(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    // Reset graph state before running the assembler.
    for (auto& ucm : graph) {
        ucm.getData()->getData(ucm)->reset();
    }
    return generateContigsBestScorePathImpl(graph, color_id, k, enable_logging, logger, strategy_name);
}

namespace {
    struct BestScorePathAssemblerRegistration {
        BestScorePathAssemblerRegistration() {
            StrategyRegistry::register_assembler("best_score_path", generateContigsBestScorePath);
        }
    };
    static BestScorePathAssemblerRegistration bsp_asm_registration_instance;
}

} // namespace assemblypipeline