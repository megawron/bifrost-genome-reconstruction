#include "ForkAwareAssembler.hpp"
#include <iostream>
#include <vector>
#include <iomanip>
#include <numeric>

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

/*
 * ForkAwareAssembler Documentation
 * --------------------------------
 * This assembler implements a "fork-aware" strategy to generate contigs from a colored de Bruijn graph.
 * The primary goal is to maximize contig length by intelligently selecting starting points for path traversal.
 *
 * Key Principles:
 * 1.  Start Node Prioritization: A unitig is selected as a starting point if it meets specific criteria
 * designed to identify the beginning of a linear path. This happens if:
 * a) The unitig has no predecessors of the target color, making it a natural starting point.
 * b) A predecessor of the target color is a "fork," meaning it has more than one successor of the same color.
 * By starting a new contig from each branch of the fork, we ensure that all paths are explored.
 *
 * 2.  Path Extension: Once a starting node is chosen, the assembler traverses the graph along a linear path
 * of unitigs sharing the same color. The path is extended as long as each unitig has exactly one
 * valid (same-colored, unvisited) successor.
 *
 * 3.  Path Termination: Traversal stops when a unitig has zero or more than one valid successor (an ambiguity or a fork),
 * or if it connects to a unitig that has already been included in another contig.
 *
 * This approach helps in resolving local complexities in the graph and aims to produce longer, more
 * coherent contigs compared to a basic strategy that starts at any available node.
 */

namespace {

// Helper function to check if a unitig is a fork point for a given color.
// A fork is defined as a node having more than one successor of the same color.
bool isFork(const MyConstUnitigMap& ucm, size_t color_id) {
    if (ucm.isEmpty) return false;
    
    int same_color_successor_count = 0;
    for (const auto& succ : ucm.getSuccessors()) {
        if (!succ.isEmpty && unitigHasColor(succ, color_id)) {
            same_color_successor_count++;
        }
    }
    return same_color_successor_count > 1;
}

// Determines if a unitig is a valid start node for contig assembly.
bool isPotentialStartNode(const MyUnitigMap& ucm, size_t color_id) {
    // A node must have the color and must not have been visited yet.
    if (!unitigHasColor(ucm, color_id) || !ucm.getData()->getData(ucm)->is_initial()) {
        return false;
    }

    std::vector<MyConstUnitigMap> same_color_predecessors;
    for (const auto& pred : ucm.getPredecessors()) {
        if (!pred.isEmpty && unitigHasColor(pred, color_id)) {
            same_color_predecessors.push_back(pred);
        }
    }

    // Condition 1: The node has no predecessors of the same color. It's a graph tip.
    if (same_color_predecessors.empty()) {
        return true;
    }

    // Condition 2: At least one predecessor of the same color is a fork.
    // This means we are at the beginning of a new branch.
    for (const auto& pred : same_color_predecessors) {
        if (isFork(pred, color_id)) {
            return true;
        }
    }

    return false;
}


// Internal implementation using TraversalState. It assumes the graph state is clean.
std::vector<DetailedContig> generateContigsForkAwareImpl(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& current_strategy_name)
{
    if (enable_logging) {
        logger << "Strategy Execution: " << current_strategy_name
               << " with TraversalState, Color: " << color_id << ", k: " << k << std::endl;
    }

    std::vector<DetailedContig> generated_contigs;
    int contig_id_counter = 0;

    for (auto& start_unitig_map : graph) {
        if (!isPotentialStartNode(start_unitig_map, color_id)) {
            continue;
        }

        MyUnitigMap current_ucm = start_unitig_map;
        std::string current_contig_sequence_str;
        std::vector<MyConstUnitigMap> current_contig_unitig_maps;
        std::vector<MyUnitigMap> current_path_mutable_unitigs;
        double sum_target_kmers_for_contig = 0;
        
        while (true) {
            if (current_ucm.isEmpty) break;
            
            TraversalState* state = current_ucm.getData()->getData(current_ucm);
            if (!state->is_initial()) break;

            state->set_seen();
            current_path_mutable_unitigs.push_back(current_ucm);

            std::string u_seq = current_ucm.mappedSequenceToString();
            if (u_seq.empty() && !current_ucm.isEmpty) break;

            if (current_contig_sequence_str.empty()) {
                current_contig_sequence_str = u_seq;
            } else {
                current_contig_sequence_str += u_seq.substr(k > 1 ? k - 1 : 0);
            }
            
            current_contig_unitig_maps.push_back(current_ucm);
            sum_target_kmers_for_contig += getUnitigTargetColorKmerCount(current_ucm, color_id);

            std::vector<MyUnitigMap> valid_successors;
            for (auto& succ : current_ucm.getSuccessors()) {
                if (succ.isEmpty) continue;
                TraversalState* succ_state = succ.getData()->getData(succ);
                if (unitigHasColor(succ, color_id) && succ_state->is_initial()) {
                    valid_successors.push_back(succ);
                }
            }

            if (valid_successors.size() == 1) {
                current_ucm = valid_successors[0];
            } else {
                if (enable_logging && valid_successors.size() > 1) {
                    logger << "  - Terminating contig at ambiguity. Found " << valid_successors.size() << " valid successors." << std::endl;
                }
                break;
            }
        }

        if (!current_contig_sequence_str.empty() && !current_contig_unitig_maps.empty()) {
            contig_id_counter++;
            std::string contig_name = current_strategy_name + "_Contig" + std::to_string(contig_id_counter) +
                                      "_c" + std::to_string(color_id) + "_k" + std::to_string(k);
            double avg_kmers = current_contig_unitig_maps.empty() ? 0.0 : sum_target_kmers_for_contig / current_contig_unitig_maps.size();

            DetailedContig new_contig(
                contig_id_counter, contig_name, current_contig_sequence_str,
                current_contig_unitig_maps, avg_kmers);
            generated_contigs.push_back(new_contig);

            if (enable_logging) {
                 logger << "Generated Contig ID " << contig_id_counter << " (Name: " << new_contig.name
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

    // TODO: Handle remaining unvisited unitigs?
    
    // Final safety pass to clean up any remaining SEEN states.
    for (auto& ucm : graph) {
        if (ucm.getData()->getData(ucm)->is_seen()){
            ucm.getData()->getData(ucm)->reset();
        }
    }

    if (enable_logging) {
        logger << "Finished. Total contigs generated: " << generated_contigs.size() << std::endl;
    }
    return generated_contigs;
}

} // anonymous namespace

namespace assemblypipeline {

std::vector<DetailedContig> generateContigsForkAware(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    for (auto& ucm : graph) {
        ucm.getData()->getData(ucm)->reset();
    }
    return generateContigsForkAwareImpl(graph, color_id, k, enable_logging, logger, strategy_name);
}

namespace {
    struct ForkAwareAssemblerRegistration {
        ForkAwareAssemblerRegistration() {
            StrategyRegistry::register_assembler("fork_aware", generateContigsForkAware);
        }
    };
    static ForkAwareAssemblerRegistration fork_aware_assembler_registration_instance;
}

} // namespace assemblypipeline