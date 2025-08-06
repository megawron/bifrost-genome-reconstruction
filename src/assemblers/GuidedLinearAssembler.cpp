#include "GuidedLinearAssembler.hpp"
#include <vector>
#include <string>
#include <iomanip>

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

namespace {

const int GUIDED_LINEAR_INITIAL_CONTIG_MIN_LENGTH = 200;
const double GUIDED_LINEAR_INITIAL_CONTIG_MIN_AVG_KMERS = 1.0;

// Helper to count non-empty successors for tie-breaking.
size_t countSuccessorsGL(const MyConstUnitigMap& ucm) {
    size_t count = 0;
    for (const auto& succ : ucm.getSuccessors()) {
        if (!succ.isEmpty) {
            count++;
        }
    }
    return count;
}

// Internal implementation using TraversalState
std::vector<DetailedContig> generateContigsGuidedLinearImpl(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    if (enable_logging) {
        logger << "[GuidedLinearAssembler] Strategy: " << strategy_name
               << " with TraversalState, Color: " << color_id << ", k: " << k << std::endl;
    }

    std::vector<DetailedContig> generated_contigs;
    int contig_id_counter = 0;

    for (auto& start_node_ucm : graph) {
        MyUnitigMap start_node = start_node_ucm;
        
        if (!unitigHasColor(start_node, color_id) || !start_node.getData()->getData(start_node)->is_initial()) {
            continue;
        }
        
        std::string current_contig_sequence_str;
        std::vector<MyConstUnitigMap> current_contig_unitigs_maps;
        std::vector<MyUnitigMap> current_path_mutable_unitigs;
        double sum_target_kmers_for_contig = 0.0;

        MyUnitigMap current_ucm_for_path = start_node;

        while(true) {
            if (current_ucm_for_path.isEmpty) break;
            
            TraversalState* state = current_ucm_for_path.getData()->getData(current_ucm_for_path);
            if (!state->is_initial()) break;

            state->set_seen();
            current_path_mutable_unitigs.push_back(current_ucm_for_path);

            std::string u_seq = current_ucm_for_path.mappedSequenceToString();
            if (u_seq.empty() && !current_contig_unitigs_maps.empty()) break;

            if (current_contig_sequence_str.empty()) {
                current_contig_sequence_str = u_seq;
            } else {
                if (k > 0 && u_seq.length() >= (k - 1)) current_contig_sequence_str += u_seq.substr(k - 1);
                else if (u_seq.length() > 0) current_contig_sequence_str += u_seq;
            }

            current_contig_unitigs_maps.push_back(current_ucm_for_path);
            sum_target_kmers_for_contig += getUnitigTargetColorKmerCount(current_ucm_for_path, color_id);
            
            // Find the best successor
            MyUnitigMap chosen_successor;
            size_t best_successor_target_kmer_score = 0;
            bool successor_chosen = false;
            int num_valid_successors = 0;

            for (auto& succ : current_ucm_for_path.getSuccessors()) {
                if (succ.isEmpty) continue;
                TraversalState* succ_state = succ.getData()->getData(succ);
                if (!unitigHasColor(succ, color_id) || !succ_state->is_initial()) continue;
                
                num_valid_successors++;
                size_t current_succ_score = getUnitigTargetColorKmerCount(succ, color_id);

                if (!successor_chosen || current_succ_score > best_successor_target_kmer_score) {
                    best_successor_target_kmer_score = current_succ_score;
                    chosen_successor = succ;
                    successor_chosen = true;
                } else if (current_succ_score == best_successor_target_kmer_score) {
                    if (countSuccessorsGL(succ) < countSuccessorsGL(chosen_successor)) {
                        chosen_successor = succ;
                    }
                }
            }

            if (successor_chosen && best_successor_target_kmer_score > 0) {
                 if (num_valid_successors > 1 && best_successor_target_kmer_score < (GUIDED_LINEAR_INITIAL_CONTIG_MIN_AVG_KMERS * 0.5)) {
                    break;
                }
                current_ucm_for_path = chosen_successor;
            } else {
                break;
            }
        } 

        if (current_contig_sequence_str.length() >= GUIDED_LINEAR_INITIAL_CONTIG_MIN_LENGTH) {
            double avg_kmer_val = current_contig_unitigs_maps.empty() ? 0.0 : sum_target_kmers_for_contig / current_contig_unitigs_maps.size();
            if (avg_kmer_val >= GUIDED_LINEAR_INITIAL_CONTIG_MIN_AVG_KMERS) {
                contig_id_counter++;
                std::string contig_name = strategy_name + "_Contig" + std::to_string(contig_id_counter) +
                                          "_c" + std::to_string(color_id) + "_k" + std::to_string(k);

                DetailedContig new_contig(
                    contig_id_counter, contig_name, current_contig_sequence_str,
                    current_contig_unitigs_maps, avg_kmer_val);
                generated_contigs.push_back(new_contig);
                
                for(auto& um : current_path_mutable_unitigs) um.getData()->getData(um)->set_visited();
            } else {
                 for(auto& um : current_path_mutable_unitigs) um.getData()->getData(um)->reset();
            }
        } else {
            for(auto& um : current_path_mutable_unitigs) um.getData()->getData(um)->reset();
        }
    }

    for(auto& ucm : graph) if(ucm.getData()->getData(ucm)->is_seen()) ucm.getData()->getData(ucm)->reset();
    
    return generated_contigs;
}
} // namespace

namespace assemblypipeline {

std::vector<DetailedContig> generateContigsGuidedLinear(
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
    return generateContigsGuidedLinearImpl(graph, color_id, k, enable_logging, logger, strategy_name);
}

namespace {
    struct GuidedLinearAssemblerRegistration {
        GuidedLinearAssemblerRegistration() {
            StrategyRegistry::register_assembler("guided_linear", generateContigsGuidedLinear);
        }
    };
    static GuidedLinearAssemblerRegistration guided_linear_registration_instance;
}

} // namespace assemblypipeline