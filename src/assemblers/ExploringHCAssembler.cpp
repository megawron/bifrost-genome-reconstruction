/*
 * ExploringHCAssembler (High-Coverage Aware)
 * This assembler is an extension of the "ExploringAssembler". It also performs
 * a limited-depth search at branching points to find the best path.
 * The key difference is its awareness of "high-coverage" unitigs. It first
 * calculates an average k-mer coverage across the graph for the target color.
 * Unitigs with coverage significantly above this average are flagged.
 * During path evaluation, the score of high-coverage unitigs is penalized.
 * This helps the assembler avoid repetitive or problematic regions, aiming for
 * more stable and reliable contig extensions.
 */
#include "ExploringHCAssembler.hpp"
#include <vector>
#include <string>
#include <deque>
#include <unordered_set>
#include <unordered_map>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <iomanip>

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

// Anonymous namespace for internal helpers
namespace {

const int EXPLORING_HC_MAX_DEPTH = 3;
const int EXPLORING_HC_MAX_ITERATIONS = 80;
const double EXPLORING_HC_HIGH_COVERAGE_FACTOR = 2.5;

// Helper to get k-mer density. Specific to this assembler's logic.
double getUnitigAvgTargetKmerDensityForExploringHC(const MyConstUnitigMap& ucm, size_t target_color_id, size_t k_val) {
    if (ucm.isEmpty || ucm.size < k_val) return 0.0;
    size_t num_kmers_in_unitig = ucm.size - k_val + 1;
    if (num_kmers_in_unitig == 0) return 0.0;
    return static_cast<double>(getUnitigTargetColorKmerCount(ucm, target_color_id)) / static_cast<double>(num_kmers_in_unitig + 1.0);
}


// Path candidate structure for exploration
struct ExploringHC_PathCandidate {
    std::vector<MyConstUnitigMap> unitigs_in_path;
    std::string assembled_sequence;
    MyUnitigMap last_unitig;
    double score = 0.0;

    bool operator<(const ExploringHC_PathCandidate& other) const {
        return score < other.score;
    }
};

ExploringHC_PathCandidate explore_and_evaluate_hc_paths(
    MyGraph& graph,
    const std::vector<MyUnitigMap>& initial_successors,
    size_t target_color_id,
    size_t k_val,
    const std::unordered_map<std::string, bool>& high_coverage_map
) {
    std::vector<ExploringHC_PathCandidate> completed_paths;
    std::deque<std::pair<ExploringHC_PathCandidate, std::unordered_set<std::string>>> queue;
    
    for(const auto& succ : initial_successors) {
        if(!succ.getData()->getData(succ)->is_initial()) continue;
        
        ExploringHC_PathCandidate candidate;
        candidate.unitigs_in_path.push_back(succ);
        candidate.assembled_sequence = succ.mappedSequenceToString();
        candidate.last_unitig = succ;
        candidate.score = getUnitigTargetColorKmerCount(succ, target_color_id);
        
        std::unordered_set<std::string> visited_local;
        visited_local.insert(succ.getUnitigHead().rep().toString() + (succ.strand ? "+" : "-"));
        queue.push_back({candidate, visited_local});
    }

    int iterations = 0;
    while(!queue.empty() && iterations++ < EXPLORING_HC_MAX_ITERATIONS) {
        auto [current_path, visited_in_path] = queue.front();
        queue.pop_front();

        bool extended = false;
        if(current_path.unitigs_in_path.size() < EXPLORING_HC_MAX_DEPTH) {
            for(auto& next_succ : current_path.last_unitig.getSuccessors()){
                if(next_succ.isEmpty || !unitigHasColor(next_succ, target_color_id)) continue;
                
                std::string next_id_str = next_succ.getUnitigHead().rep().toString() + (next_succ.strand ? "+" : "-");
                if(visited_in_path.count(next_id_str) || !next_succ.getData()->getData(next_succ)->is_initial()) continue;

                extended = true;
                ExploringHC_PathCandidate new_path = current_path;
                new_path.unitigs_in_path.push_back(next_succ);
                new_path.last_unitig = next_succ;

                std::string seq = next_succ.mappedSequenceToString();
                if(k_val > 0 && seq.length() >= k_val-1) new_path.assembled_sequence += seq.substr(k_val-1);
                else new_path.assembled_sequence += seq;
                
                double kmer_count = getUnitigTargetColorKmerCount(next_succ, target_color_id);
                bool is_hc = high_coverage_map.count(next_succ.getUnitigHead().rep().toString()) && high_coverage_map.at(next_succ.getUnitigHead().rep().toString());
                new_path.score += is_hc ? kmer_count * 0.5 : kmer_count; // Simple HC penalty

                auto new_visited = visited_in_path;
                new_visited.insert(next_id_str);
                queue.push_back({new_path, new_visited});
            }
        }
        if(!extended) completed_paths.push_back(current_path);
    }
    
    while(!queue.empty()) { completed_paths.push_back(queue.front().first); queue.pop_front(); }
    if(completed_paths.empty()) return {};
    return *std::max_element(completed_paths.begin(), completed_paths.end());
}


std::vector<DetailedContig> generateContigsExploringHCImpl(
    MyGraph& graph, size_t color_id, size_t k, bool enable_logging, std::ostream& logger, const std::string& strategy_name
) {
    if (enable_logging) logger << "[ExploringHCAssembler] Strategy: " << strategy_name << ", Color: " << color_id << std::endl;

    // Pre-analysis for high-coverage candidates
    std::unordered_map<std::string, bool> high_coverage_candidates_canonical;
    std::vector<size_t> all_kmer_counts;
    for(const auto& ucm : graph) {
        if(unitigHasColor(ucm, color_id)) all_kmer_counts.push_back(getUnitigTargetColorKmerCount(ucm, color_id));
    }
    double avg_kmer_count = 0;
    if(!all_kmer_counts.empty()) {
        avg_kmer_count = std::accumulate(all_kmer_counts.begin(), all_kmer_counts.end(), 0.0) / all_kmer_counts.size();
        for(const auto& ucm : graph) {
            if(getUnitigTargetColorKmerCount(ucm, color_id) > avg_kmer_count * EXPLORING_HC_HIGH_COVERAGE_FACTOR) {
                high_coverage_candidates_canonical[ucm.getUnitigHead().rep().toString()] = true;
            }
        }
    }

    std::vector<DetailedContig> generated_contigs;
    int contig_id_counter = 0;

    for (auto& start_node_map : graph) {
        MyUnitigMap start_node = start_node_map;
        if (!unitigHasColor(start_node, color_id) || !start_node.getData()->getData(start_node)->is_initial()) continue;

        std::string sequence;
        std::vector<MyConstUnitigMap> unitigs;
        std::vector<MyUnitigMap> mutable_unitigs_in_path;
        double kmer_sum = 0;
        
        MyUnitigMap current_ucm = start_node;
        while(true) {
            if(current_ucm.isEmpty || !current_ucm.getData()->getData(current_ucm)->is_initial()) break;

            current_ucm.getData()->getData(current_ucm)->set_seen();
            mutable_unitigs_in_path.push_back(current_ucm);
            unitigs.push_back(current_ucm);
            kmer_sum += getUnitigTargetColorKmerCount(current_ucm, color_id);
            
            std::string u_seq = current_ucm.mappedSequenceToString();
            if(sequence.empty()) sequence = u_seq;
            else if(k > 0 && u_seq.length() >= k-1) sequence += u_seq.substr(k-1);
            else sequence += u_seq;
            
            std::vector<MyUnitigMap> successors;
            for(auto& succ : current_ucm.getSuccessors()) {
                if(!succ.isEmpty && unitigHasColor(succ, color_id) && succ.getData()->getData(succ)->is_initial()) {
                    successors.push_back(succ);
                }
            }
            
            if(successors.empty()) break;
            if(successors.size() == 1) {
                current_ucm = successors[0];
            } else {
                ExploringHC_PathCandidate segment = explore_and_evaluate_hc_paths(graph, successors, color_id, k, high_coverage_candidates_canonical);
                if(segment.unitigs_in_path.empty()) break;
                
                if(k > 0 && segment.assembled_sequence.length() >= k-1) sequence += segment.assembled_sequence.substr(k-1);
                else sequence += segment.assembled_sequence;

                for(const auto& um_const : segment.unitigs_in_path) {
                    MyUnitigMap um_mut = graph.find(um_const.getUnitigHead(), um_const.strand);
                    if(!um_mut.isEmpty && um_mut.getData()->getData(um_mut)->is_initial()){
                         um_mut.getData()->getData(um_mut)->set_seen();
                         mutable_unitigs_in_path.push_back(um_mut);
                         unitigs.push_back(um_mut);
                         kmer_sum += getUnitigTargetColorKmerCount(um_mut, color_id);
                    }
                }
                current_ucm = segment.last_unitig;
            }
        }

        if(!sequence.empty()) {
            contig_id_counter++;
            std::string name = strategy_name + "_Contig" + std::to_string(contig_id_counter);
            double avg_kmers = unitigs.empty() ? 0.0 : kmer_sum / unitigs.size();
            generated_contigs.push_back(DetailedContig(contig_id_counter, name, sequence, unitigs, avg_kmers));
            for(auto& um : mutable_unitigs_in_path) um.getData()->getData(um)->set_visited();
        } else {
            for(auto& um : mutable_unitigs_in_path) um.getData()->getData(um)->reset();
        }
    }
    
    for(auto& ucm : graph) if(ucm.getData()->getData(ucm)->is_seen()) ucm.getData()->getData(ucm)->reset();
    return generated_contigs;
}
} // namespace

namespace assemblypipeline {
std::vector<DetailedContig> generateContigsExploringHC(
    MyGraph& graph, size_t color_id, size_t k, bool enable_logging, std::ostream& logger, const std::string& strategy_name
) {
    for (auto& ucm : graph) ucm.getData()->getData(ucm)->reset();
    return generateContigsExploringHCImpl(graph, color_id, k, enable_logging, logger, strategy_name);
}
namespace {
    struct ExploringHCAssemblerRegistration {
        ExploringHCAssemblerRegistration() {
            StrategyRegistry::register_assembler("explore_hc", generateContigsExploringHC);
        }
    };
    static ExploringHCAssemblerRegistration registration;
}
}