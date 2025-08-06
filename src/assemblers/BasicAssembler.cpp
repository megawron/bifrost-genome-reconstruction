#include "BasicAssembler.hpp"
#include <iostream>
#include <vector>
#include <iomanip>

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

namespace {

// Internal implementation using TraversalState. It assumes the graph state is clean.
std::vector<DetailedContig> generateContigsBasicImpl(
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
        MyUnitigMap start_unitig = start_unitig_map;
        
        if (!unitigHasColor(start_unitig, color_id) || !start_unitig.getData()->getData(start_unitig)->is_initial()) {
            continue;
        }

        MyUnitigMap current_ucm = start_unitig;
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

// Public-facing wrapper function that gets registered.
// This function handles state reset and calls the implementation.
std::vector<DetailedContig> generateContigsBasic(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    // Reset all traversal states before starting.
    for (auto& ucm : graph) {
        ucm.getData()->getData(ucm)->reset();
    }
    return generateContigsBasicImpl(graph, color_id, k, enable_logging, logger, strategy_name);
}

namespace {
    struct BasicAssemblerRegistration {
        BasicAssemblerRegistration() {
            StrategyRegistry::register_assembler("basic", generateContigsBasic);
        }
    };
    static BasicAssemblerRegistration basic_assembler_registration_instance;
}

} // namespace assemblypipeline