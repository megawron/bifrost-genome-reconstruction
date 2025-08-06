/*
 * ExploringAssembler
 * * This assembler strategy traverses the graph by following paths of a specific color.
 * When it encounters a branching point (a unitig with multiple valid successors),
 * it performs a limited-depth, breadth-first search (exploration) to evaluate
 * the branching paths. It scores each potential path based on average k-mer coverage
 * and total length, then chooses the best-scoring path to continue the assembly.
 * This "exploring" approach helps to resolve local complexities in the graph and
 * can produce longer and more accurate contigs compared to a simple greedy approach.
 */
#include "ExploringAssembler.hpp"
#include <vector>
#include <string>
#include <deque>
#include <unordered_set>
#include <algorithm>
#include <iomanip>

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

namespace {

const int EXPLORING_MAX_DEPTH = 2;
const int EXPLORING_MAX_ITERATIONS = 60;

// Represents a candidate path during the local exploration phase.
struct Exploring_PathCandidate {
    std::vector<MyConstUnitigMap> unitigs_in_path;
    std::string assembled_sequence;
    MyUnitigMap last_unitig; // Keep it mutable for easy successor access
    int depth = 0;
    double sum_target_kmers_in_path = 0.0;
    size_t total_bp_length = 0;

    double get_score() const {
        if (unitigs_in_path.empty()) return -1.0;
        double avg_cov = sum_target_kmers_in_path / unitigs_in_path.size();
        return avg_cov * 100.0 + static_cast<double>(total_bp_length) * 0.1;
    }

    bool operator<(const Exploring_PathCandidate& other) const {
        return get_score() < other.get_score();
    }
};

// Explores paths from a branch point to find the best segment.
Exploring_PathCandidate explore_and_evaluate_paths(
    MyGraph& graph,
    const std::vector<MyUnitigMap>& initial_successors,
    size_t target_color_id,
    size_t k_val
) {
    std::vector<Exploring_PathCandidate> completed_explorations;
    std::deque<Exploring_PathCandidate> exploration_queue;
    std::vector<MyUnitigMap> exploration_unitigs_to_reset;

    for (const auto& succ : initial_successors) {
        // The successor is already a mutable MyUnitigMap
        if (!succ.getData()->getData(succ)->is_initial()) continue;

        succ.getData()->getData(succ)->set_seen();
        exploration_unitigs_to_reset.push_back(succ);

        Exploring_PathCandidate initial_candidate;
        initial_candidate.unitigs_in_path.push_back(succ);
        initial_candidate.assembled_sequence = succ.mappedSequenceToString();
        initial_candidate.last_unitig = succ;
        initial_candidate.depth = 1;
        initial_candidate.sum_target_kmers_in_path = getUnitigTargetColorKmerCount(succ, target_color_id);
        initial_candidate.total_bp_length = succ.size;
        
        exploration_queue.push_back(initial_candidate);
    }

    int iterations = 0;
    while(!exploration_queue.empty() && iterations++ < EXPLORING_MAX_ITERATIONS) {
        Exploring_PathCandidate current_path = exploration_queue.front();
        exploration_queue.pop_front();

        bool was_extended = false;
        if (current_path.depth < EXPLORING_MAX_DEPTH) {
            for (auto& succ_explore : current_path.last_unitig.getSuccessors()) {
                if (succ_explore.isEmpty) continue; // <-- KORREKTUR HIER
                
                TraversalState* succ_state = succ_explore.getData()->getData(succ_explore);
                if (succ_state->is_initial() && unitigHasColor(succ_explore, target_color_id)) {
                    was_extended = true;
                    succ_state->set_seen();
                    exploration_unitigs_to_reset.push_back(succ_explore);

                    Exploring_PathCandidate extended_path = current_path;
                    extended_path.unitigs_in_path.push_back(succ_explore);
                    extended_path.last_unitig = succ_explore;
                    extended_path.depth++;
                    extended_path.sum_target_kmers_in_path += getUnitigTargetColorKmerCount(succ_explore, target_color_id);
                    
                    std::string next_seq = succ_explore.mappedSequenceToString();
                    if (k_val > 0 && next_seq.length() >= (k_val - 1)) {
                        extended_path.assembled_sequence += next_seq.substr(k_val - 1);
                    } else if (next_seq.length() > 0) {
                        extended_path.assembled_sequence += next_seq;
                    }
                    extended_path.total_bp_length = extended_path.assembled_sequence.length();
                    
                    exploration_queue.push_back(extended_path);
                }
            }
        }
        
        if (!was_extended) {
            completed_explorations.push_back(current_path);
        }
    }
    
    while(!exploration_queue.empty()) {
        completed_explorations.push_back(exploration_queue.front());
        exploration_queue.pop_front();
    }
    
    for(auto& um : exploration_unitigs_to_reset) {
        if(um.getData()->getData(um)->is_seen()) {
            um.getData()->getData(um)->reset();
        }
    }

    if (completed_explorations.empty()) return Exploring_PathCandidate();
    return *std::max_element(completed_explorations.begin(), completed_explorations.end());
}

std::vector<DetailedContig> generateContigsExploringImpl(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    std::vector<DetailedContig> generated_contigs;
    int contig_id_counter = 0;

    for (auto& start_node_map : graph) {
        MyUnitigMap start_node = start_node_map;

        if (!unitigHasColor(start_node, color_id) || !start_node.getData()->getData(start_node)->is_initial()) continue;

        std::string current_contig_sequence;
        std::vector<MyConstUnitigMap> current_contig_unitigs;
        std::vector<MyUnitigMap> current_path_mutable_unitigs;
        double sum_target_kmers = 0;
        
        MyUnitigMap current_ucm = start_node;

        while (true) {
            if (current_ucm.isEmpty) break;
            
            TraversalState* state = current_ucm.getData()->getData(current_ucm);
            if (!state->is_initial()) break;

            state->set_seen();
            current_path_mutable_unitigs.push_back(current_ucm);
            
            std::string u_seq = current_ucm.mappedSequenceToString();
            if (current_contig_sequence.empty()) {
                current_contig_sequence = u_seq;
            } else if (k > 0 && u_seq.length() >= (k-1)) {
                current_contig_sequence += u_seq.substr(k-1);
            } else if(u_seq.length() > 0) {
                current_contig_sequence += u_seq;
            }
            
            current_contig_unitigs.push_back(current_ucm);
            sum_target_kmers += getUnitigTargetColorKmerCount(current_ucm, color_id);
            
            std::vector<MyUnitigMap> valid_successors;
            for (auto& succ : current_ucm.getSuccessors()) {
                if (!succ.isEmpty && unitigHasColor(succ, color_id) && succ.getData()->getData(succ)->is_initial()) {
                    valid_successors.push_back(succ);
                }
            }

            if (valid_successors.empty()) break;

            if (valid_successors.size() == 1) {
                current_ucm = valid_successors[0];
            } else {
                Exploring_PathCandidate best_segment = explore_and_evaluate_paths(graph, valid_successors, color_id, k);
                if (best_segment.unitigs_in_path.empty()) break;
                
                if (k > 0 && best_segment.assembled_sequence.length() >= (k-1)) {
                    current_contig_sequence += best_segment.assembled_sequence.substr(k-1);
                } else if (best_segment.assembled_sequence.length() > 0) {
                    current_contig_sequence += best_segment.assembled_sequence;
                }

                for (const auto& um_const : best_segment.unitigs_in_path) {
                    MyUnitigMap um_mut = graph.find(um_const.getUnitigHead(), um_const.strand);
                    if(!um_mut.isEmpty && um_mut.getData()->getData(um_mut)->is_initial()){
                         um_mut.getData()->getData(um_mut)->set_seen();
                         current_path_mutable_unitigs.push_back(um_mut);
                         current_contig_unitigs.push_back(um_mut);
                         sum_target_kmers += getUnitigTargetColorKmerCount(um_mut, color_id);
                    }
                }
                
                current_ucm = best_segment.last_unitig;
            }
        }
        
        if (!current_contig_sequence.empty()) {
            contig_id_counter++;
            std::string contig_name = strategy_name + "_Contig" + std::to_string(contig_id_counter) + "_c" + std::to_string(color_id) + "_k" + std::to_string(k);
            double avg_kmers = current_contig_unitigs.empty() ? 0.0 : sum_target_kmers / current_contig_unitigs.size();

            DetailedContig new_contig(contig_id_counter, contig_name, current_contig_sequence, current_contig_unitigs, avg_kmers);
            generated_contigs.push_back(new_contig);
            
            for(auto& um : current_path_mutable_unitigs) {
                um.getData()->getData(um)->set_visited();
            }
        } else {
            for(auto& um : current_path_mutable_unitigs) {
                um.getData()->getData(um)->reset();
            }
        }
    }
    
    for(auto& ucm : graph) {
        if(ucm.getData()->getData(ucm)->is_seen()) {
            ucm.getData()->getData(ucm)->reset();
        }
    }
    return generated_contigs;
}
} // namespace

namespace assemblypipeline {
std::vector<DetailedContig> generateContigsExploring(
    MyGraph& graph, size_t color_id, size_t k, bool enable_logging, std::ostream& logger, const std::string& strategy_name
) {
    for (auto& ucm : graph) {
        ucm.getData()->getData(ucm)->reset();
    }
    return generateContigsExploringImpl(graph, color_id, k, enable_logging, logger, strategy_name);
}
namespace {
    struct ExploringAssemblerRegistration {
        ExploringAssemblerRegistration() { 
            StrategyRegistry::register_assembler("explore", generateContigsExploring); 
        }
    };
    static ExploringAssemblerRegistration er_instance;
}
}