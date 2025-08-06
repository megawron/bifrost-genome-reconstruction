#include "LoopResolvingBeamAssembler.hpp"
#include <vector>
#include <string>
#include <deque>
#include <unordered_set>
#include <unordered_map>
#include <algorithm> // For std::sort, std::max_element, std::accumulate, std::round
#include <map>
#include <cmath>     // For std::round, std::abs
#include <numeric>   // For std::accumulate
#include <iomanip>   // For std::fixed, std::setprecision

// Anonymous namespace for helper structures and functions internal to this assembler
namespace {

// --- Parameters for the Loop Resolving Beam Search strategy ---
// These can be made configurable if needed in the future
int LRB_DEFAULT_EXPLORATION_MAX_DEPTH = 4; // Default, can be adapted by k-mer size
int LRB_DEFAULT_BEAM_WIDTH = 5;
int LRB_DEFAULT_MAX_TOTAL_EXPLORED_STATES = 700;

const double LRB_KMER_DENSITY_SMOOTHING = 1.0;
const double LRB_HIGH_COVERAGE_FACTOR = 2.5;
const int LRB_LOOKAHEAD_MINI_EXPLORE_DEPTH = 1; // For heuristic score calculation
const int LRB_MAX_LOOP_UNROLL_COUNT = 8;        // Max times a simple loop can be unrolled
const double LRB_MIN_COVERAGE_RATIO_FOR_UNROLL = 1.5; // Min (succ_coverage / avg_graph_coverage) to attempt unroll

// --- Scoring weights for final path selection ---
const double LRB_FINAL_SCORE_AVG_KMERS_WEIGHT = 100.0;
const double LRB_FINAL_SCORE_BP_LENGTH_WEIGHT = 0.2;
const double LRB_FINAL_SCORE_COVERAGE_VARIANCE_PENALTY = -70.0;
const double LRB_FINAL_SCORE_EXIT_QUALITY_WEIGHT = 40.0;
const double LRB_FINAL_SCORE_BONUS_EXITED_REPEAT = 300.0;
const double LRB_FINAL_SCORE_BONUS_UNROLLED_LOOP = 150.0;
const double LRB_FINAL_SCORE_PENALTY_STUCK_IN_REPEAT = -500.0;
const double LRB_FINAL_SCORE_PENALTY_ENDED_IN_REPEAT = -200.0;
const double LRB_FINAL_SCORE_PENALTY_VERY_SHORT_PATH = -200.0;

// --- Scoring weights for heuristic score within the beam ---
const double LRB_BEAM_HEURISTIC_AVG_KMERS_WEIGHT = 50.0;
const double LRB_BEAM_HEURISTIC_BP_LENGTH_WEIGHT = 0.05;
const double LRB_BEAM_HEURISTIC_COVERAGE_VARIANCE_PENALTY = -40.0;
const double LRB_BEAM_HEURISTIC_CURRENT_IS_HC_PENALTY = -25.0;
const double LRB_BEAM_HEURISTIC_EXITING_HC_BONUS = 60.0;
const double LRB_BEAM_HEURISTIC_LOOKAHEAD_GOOD_EXIT_BONUS = 30.0;
const double LRB_BEAM_HEURISTIC_LOOKAHEAD_BAD_EXIT_PENALTY = -50.0;


// Helper to check if a unitig has the target color.
bool unitigHasTargetColorLRB(const MyConstUnitigMap& ucm, size_t target_color_id) {
    const UnitigColors* cols = ucm.getData()->getUnitigColors(ucm);
    return cols && (cols->size(ucm, target_color_id) > 0);
}

// Helper to get the k-mer count of the target color in a unitig.
size_t getUnitigTargetColorKmerCountLRB(const MyConstUnitigMap& ucm, size_t target_color_id) {
    const UnitigColors* cols = ucm.getData()->getUnitigColors(ucm);
    return cols ? cols->size(ucm, target_color_id) : 0;
}

// Calculates average k-mer density for the target color in a unitig.
double getUnitigAvgTargetKmerDensityLRB(const MyConstUnitigMap& ucm, size_t target_color_id, size_t k_val) {
    if (ucm.isEmpty || ucm.size < k_val) return 0.0;
    size_t num_kmers_in_unitig = ucm.size - k_val + 1;
    if (num_kmers_in_unitig == 0) return 0.0;
    return static_cast<double>(getUnitigTargetColorKmerCountLRB(ucm, target_color_id)) / static_cast<double>(num_kmers_in_unitig + LRB_KMER_DENSITY_SMOOTHING);
}

// Accumulator for calculating variance.
struct LoopResolvingBeam_VarianceAccumulator {
    size_t count = 0;
    double mean = 0.0;
    double M2 = 0.0;

    void add(double newValue) {
        count++;
        double delta = newValue - mean;
        mean += delta / count;
        double delta2 = newValue - mean;
        M2 += delta * delta2;
    }
    double get_variance() const {
        if (count < 2) return 0.0;
        return M2 / count;
    }
};

// Represents the state of a path being explored within the beam.
struct LoopResolvingBeam_PathState {
    MyConstUnitigMap current_ucm;
    std::string current_id_strand;
    std::string parent_id_strand_in_bfs_tree;
    int depth;
    double sum_target_kmers_on_path;
    size_t count_unitigs_on_path_metric;
    size_t total_bp_length_on_path;
    LoopResolvingBeam_VarianceAccumulator kmer_density_variance_acc;
    int high_coverage_unitigs_traversed;
    bool prev_unitig_was_high_coverage;
    double heuristic_score_for_beam;
    std::unordered_map<std::string, int> unitig_visit_counts_in_path; // Tracks visits to unitig+strand for loop detection

    LoopResolvingBeam_PathState() : depth(0), sum_target_kmers_on_path(0.0), count_unitigs_on_path_metric(0),
                                    total_bp_length_on_path(0), high_coverage_unitigs_traversed(0),
                                    prev_unitig_was_high_coverage(false), heuristic_score_for_beam(0.0) {}

    double getAverageTargetKmersPerUnitig() const {
        if (count_unitigs_on_path_metric == 0) return 0.0;
        return sum_target_kmers_on_path / static_cast<double>(count_unitigs_on_path_metric);
    }

    // Calculates heuristic score for beam pruning.
    void calculate_beam_heuristic_score(
        const std::unordered_map<std::string, bool>& high_coverage_candidates,
        const MyGraph& graph_obj, // Pass graph for lookahead
        size_t target_color_id,
        const std::unordered_set<std::string>& visited_globally_canonical,
        const std::unordered_set<std::string>& visited_in_this_beam_run_strands,
        int lookahead_depth
    ) {
        heuristic_score_for_beam = getAverageTargetKmersPerUnitig() * LRB_BEAM_HEURISTIC_AVG_KMERS_WEIGHT;
        heuristic_score_for_beam += static_cast<double>(total_bp_length_on_path) * LRB_BEAM_HEURISTIC_BP_LENGTH_WEIGHT;
        heuristic_score_for_beam += kmer_density_variance_acc.get_variance() * LRB_BEAM_HEURISTIC_COVERAGE_VARIANCE_PENALTY;

        bool current_is_hc = high_coverage_candidates.count(current_ucm.getUnitigHead().rep().toString()) &&
                             high_coverage_candidates.at(current_ucm.getUnitigHead().rep().toString());

        if(prev_unitig_was_high_coverage && !current_is_hc) {
            heuristic_score_for_beam += LRB_BEAM_HEURISTIC_EXITING_HC_BONUS;
        } else if (current_is_hc) {
            heuristic_score_for_beam += LRB_BEAM_HEURISTIC_CURRENT_IS_HC_PENALTY * (1.0 + static_cast<double>(high_coverage_unitigs_traversed) * 0.1) ;
        }

        // Simple lookahead for exit quality
        if (lookahead_depth > 0) {
            int good_options = 0;
            int total_options = 0;
            for (const auto& lookahead_succ : current_ucm.getSuccessors()) {
                if (lookahead_succ.isEmpty) continue;
                total_options++;
                std::string ls_id_can = lookahead_succ.getUnitigHead().rep().toString();
                std::string ls_id_str = ls_id_can + (lookahead_succ.strand ? "+" : "-");

                if (unitigHasTargetColorLRB(lookahead_succ, target_color_id) &&
                    !visited_globally_canonical.count(ls_id_can) &&
                    !visited_in_this_beam_run_strands.count(ls_id_str)) {
                    good_options++;
                }
            }
            if (total_options > 0) {
                if (good_options == 0) heuristic_score_for_beam += LRB_BEAM_HEURISTIC_LOOKAHEAD_BAD_EXIT_PENALTY;
                else if (good_options == 1 && total_options <=2) heuristic_score_for_beam += LRB_BEAM_HEURISTIC_LOOKAHEAD_GOOD_EXIT_BONUS;
            } else { // Dead end
                 heuristic_score_for_beam += LRB_BEAM_HEURISTIC_LOOKAHEAD_BAD_EXIT_PENALTY * 1.5; // Stronger penalty
            }
        }
    }

    // For sorting in descending order of score in the beam.
    bool operator<(const LoopResolvingBeam_PathState& other) const {
        return heuristic_score_for_beam < other.heuristic_score_for_beam;
    }
};

// Represents a fully explored path segment.
struct LoopResolvingBeam_FinalPath {
    std::vector<MyConstUnitigMap> unitigs_in_path;
    std::string assembled_sequence;
    MyConstUnitigMap first_unitig;
    MyConstUnitigMap last_unitig;
    int depth_unitigs;
    double avg_target_kmers_per_unitig;
    size_t total_bp_length;
    double coverage_variance;
    int num_exit_successors;
    bool starts_with_high_cov_repeat;
    bool ends_with_high_cov_repeat;
    int high_coverage_unitigs_in_path;
    size_t k_mer_size_config;
    int unique_unitigs_in_hc_stretch; // If path traverses HC region, how many unique unitigs were in it
    bool unrolled_a_loop = false;

    LoopResolvingBeam_FinalPath() : depth_unitigs(0), avg_target_kmers_per_unitig(0.0), total_bp_length(0),
                                    coverage_variance(0.0), num_exit_successors(-1),
                                    starts_with_high_cov_repeat(false), ends_with_high_cov_repeat(false),
                                    high_coverage_unitigs_in_path(0), k_mer_size_config(0), unique_unitigs_in_hc_stretch(0),
                                    unrolled_a_loop(false) {}

    // Calculates the final score for this path.
    double calculate_final_score(int current_exploration_max_depth) const {
        double score = 0.0;
        score += avg_target_kmers_per_unitig * LRB_FINAL_SCORE_AVG_KMERS_WEIGHT;
        score += static_cast<double>(total_bp_length) * LRB_FINAL_SCORE_BP_LENGTH_WEIGHT;
        score += coverage_variance * LRB_FINAL_SCORE_COVERAGE_VARIANCE_PENALTY;

        if (num_exit_successors != -1) {
            score += (std::max(0, 5 - num_exit_successors)) * LRB_FINAL_SCORE_EXIT_QUALITY_WEIGHT;
        }

        if (starts_with_high_cov_repeat && !ends_with_high_cov_repeat && total_bp_length > k_mer_size_config * 2 && depth_unitigs > 1) {
            score += LRB_FINAL_SCORE_BONUS_EXITED_REPEAT;
            if (high_coverage_unitigs_in_path > 0 && unique_unitigs_in_hc_stretch > 0 &&
                (static_cast<double>(high_coverage_unitigs_in_path) / unique_unitigs_in_hc_stretch) > 1.5) {
                score += LRB_FINAL_SCORE_BONUS_EXITED_REPEAT * 0.5; // Extra bonus for complex exit
            }
        } else if (starts_with_high_cov_repeat && ends_with_high_cov_repeat && depth_unitigs >= current_exploration_max_depth -1 && high_coverage_unitigs_in_path > 1) {
            score += LRB_FINAL_SCORE_PENALTY_STUCK_IN_REPEAT;
        } else if (!starts_with_high_cov_repeat && ends_with_high_cov_repeat && high_coverage_unitigs_in_path > 0){
            score += LRB_FINAL_SCORE_PENALTY_ENDED_IN_REPEAT;
        }

        if (unrolled_a_loop && total_bp_length > k_mer_size_config * 3) {
            score += LRB_FINAL_SCORE_BONUS_UNROLLED_LOOP;
        }

        if (depth_unitigs <= 1 && total_bp_length < k_mer_size_config * 3 && total_bp_length > 0 && k_mer_size_config > 0) {
             score += LRB_FINAL_SCORE_PENALTY_VERY_SHORT_PATH;
        }
        return score;
    }

    // For std::max_element.
    bool operator<(const LoopResolvingBeam_FinalPath& other) const {
       // Assuming default max depth for comparison if not otherwise specified,
       // or pass the relevant max_depth if it varies for comparison.
       return calculate_final_score(LRB_DEFAULT_EXPLORATION_MAX_DEPTH) < other.calculate_final_score(LRB_DEFAULT_EXPLORATION_MAX_DEPTH);
    }
};

// Reconstructs path from BFS parent tracking.
std::vector<MyConstUnitigMap> reconstruct_bfs_path_for_lrb(
    const std::string& end_node_id_strand,
    const std::unordered_map<std::string, MyConstUnitigMap>& ucm_map,
    const std::unordered_map<std::string, std::string>& parent_map,
    int current_exploration_max_depth
) {
    std::vector<MyConstUnitigMap> path;
    std::string current = end_node_id_strand;
    int safety_count = 0;
    int max_reconstruction_len = current_exploration_max_depth + LRB_MAX_LOOP_UNROLL_COUNT + LRB_DEFAULT_BEAM_WIDTH + 20;
    while (!current.empty() && ucm_map.count(current) && safety_count++ < max_reconstruction_len ) {
        path.push_back(ucm_map.at(current));
        auto it = parent_map.find(current);
        if (it == parent_map.end() || it->second.empty() || it->second == current ) break;
        current = it->second;
    }
    std::reverse(path.begin(), path.end());
    return path;
}

// Finalizes a path state from the beam into a FinalPath.
void finalize_and_add_lrb_path(
    const LoopResolvingBeam_PathState& beam_state,
    size_t k_val, size_t target_color_id,
    const std::unordered_map<std::string, MyConstUnitigMap>& ucm_cache_for_bfs,
    const std::unordered_map<std::string, std::string>& bfs_parent_tracker,
    const std::unordered_set<std::string>& visited_globally_canonical,
    const std::unordered_set<std::string>& visited_in_this_beam_run_strands,
    const std::unordered_map<std::string, bool>& high_coverage_candidates,
    std::vector<LoopResolvingBeam_FinalPath>& completed_paths,
    int current_exploration_max_depth,
    std::ostream& logger,
    bool enable_logging,
    bool path_was_unrolled = false
) {
    LoopResolvingBeam_FinalPath final_path;
    final_path.k_mer_size_config = k_val;
    final_path.unitigs_in_path = reconstruct_bfs_path_for_lrb(beam_state.current_id_strand, ucm_cache_for_bfs, bfs_parent_tracker, current_exploration_max_depth);
    final_path.unrolled_a_loop = path_was_unrolled;

    if (final_path.unitigs_in_path.empty()) {
        final_path.depth_unitigs = 0;
    } else {
        final_path.first_unitig = final_path.unitigs_in_path.front();
        final_path.last_unitig = final_path.unitigs_in_path.back();
        final_path.assembled_sequence = final_path.unitigs_in_path[0].mappedSequenceToString();
        for(size_t i=1; i < final_path.unitigs_in_path.size(); ++i){
            std::string seg = final_path.unitigs_in_path[i].mappedSequenceToString();
            size_t overlap_len = (k_val > 0 ? k_val - 1 : 0);
            if (seg.length() >= overlap_len) {
                final_path.assembled_sequence += seg.substr(overlap_len);
            } else if (seg.length() > 0) {
                final_path.assembled_sequence += seg;
                 if (enable_logging) logger << "        [LRB_Finalize_Seq] Warning: Unitig " << final_path.unitigs_in_path[i].getUnitigHead().rep().toString()
                       << " (len " << seg.length() << ") too short for k-1 overlap (" << overlap_len << "). Appending full segment." << std::endl;
            }
        }
        final_path.depth_unitigs = static_cast<int>(final_path.unitigs_in_path.size());
    }

    final_path.avg_target_kmers_per_unitig = beam_state.getAverageTargetKmersPerUnitig();
    final_path.total_bp_length = final_path.assembled_sequence.length(); // Use actual assembled length
    final_path.coverage_variance = beam_state.kmer_density_variance_acc.get_variance();
    final_path.high_coverage_unitigs_in_path = beam_state.high_coverage_unitigs_traversed;

    std::unordered_set<std::string> unique_hc_ids_in_current_path_stretch;
    if(!final_path.unitigs_in_path.empty()){
         final_path.starts_with_high_cov_repeat = high_coverage_candidates.count(final_path.first_unitig.getUnitigHead().rep().toString()) &&
                                                 high_coverage_candidates.at(final_path.first_unitig.getUnitigHead().rep().toString());
         final_path.ends_with_high_cov_repeat = high_coverage_candidates.count(final_path.last_unitig.getUnitigHead().rep().toString()) &&
                                                high_coverage_candidates.at(final_path.last_unitig.getUnitigHead().rep().toString());
        final_path.num_exit_successors = 0;
        for(const auto& succ : final_path.last_unitig.getSuccessors()){
            std::string succ_can_id = succ.getUnitigHead().rep().toString();
            std::string succ_id_str = succ_can_id + (succ.strand ? "+" : "-");
            if(!succ.isEmpty && unitigHasTargetColorLRB(succ, target_color_id) &&
               !visited_globally_canonical.count(succ_can_id) &&
               !visited_in_this_beam_run_strands.count(succ_id_str)
            ){
                final_path.num_exit_successors++;
            }
        }
        if(final_path.high_coverage_unitigs_in_path > 0) {
             for(const auto& ucm_in_path : final_path.unitigs_in_path) {
                bool is_hc_current = high_coverage_candidates.count(ucm_in_path.getUnitigHead().rep().toString()) &&
                                     high_coverage_candidates.at(ucm_in_path.getUnitigHead().rep().toString());
                if(is_hc_current) {
                    unique_hc_ids_in_current_path_stretch.insert(ucm_in_path.getUnitigHead().rep().toString());
                }
            }
            final_path.unique_unitigs_in_hc_stretch = static_cast<int>(unique_hc_ids_in_current_path_stretch.size());
        }
    }

    if (final_path.depth_unitigs > 0) {
       completed_paths.push_back(final_path);
    } else {
        if (enable_logging) logger << "        [LRB_Finalize] Skipped adding empty/depth 0 reconstructed path from state: " << beam_state.current_id_strand << std::endl;
    }
}


// Core beam search exploration with loop unrolling logic.
LoopResolvingBeam_FinalPath explore_paths_with_loop_resolving_beam(
    const std::vector<MyConstUnitigMap>& initial_successors,
    size_t target_color_id, size_t k_val,
    const std::unordered_set<std::string>& visited_globally_canonical,
    const std::unordered_map<std::string, bool>& high_coverage_candidates_canonical,
    double overall_avg_target_kmer_count, // Used for loop unrolling decisions
    const MyGraph& graph_obj, // Passed for calculate_beam_heuristic_score
    int current_exploration_max_depth,
    int current_beam_width,
    int current_max_total_states,
    std::ostream& logger,
    bool enable_logging
) {
    if (enable_logging) {
        logger << "      [LRB_Explore] Starting Loop Resolving Beam Search. BeamWidth=" << current_beam_width
               << ", MaxDepth=" << current_exploration_max_depth << ", MaxStates=" << current_max_total_states
               << ", InitialBranches=" << initial_successors.size() << std::endl;
    }

    std::vector<LoopResolvingBeam_FinalPath> completed_exploration_paths;
    std::vector<LoopResolvingBeam_PathState> current_beam;

    std::unordered_map<std::string, MyConstUnitigMap> ucm_cache_for_this_bfs;
    std::unordered_map<std::string, std::string> bfs_parent_tracker;
    std::unordered_set<std::string> visited_in_this_beam_run_strands;

    for (const auto& succ : initial_successors) {
        std::string succ_id_canonical = succ.getUnitigHead().rep().toString();
        std::string succ_id_strand = succ_id_canonical + (succ.strand ? "+" : "-");
        if (visited_globally_canonical.count(succ_id_canonical)) continue;

        LoopResolvingBeam_PathState initial_state;
        initial_state.current_ucm = succ;
        initial_state.current_id_strand = succ_id_strand;
        initial_state.depth = 1;
        initial_state.sum_target_kmers_on_path = getUnitigTargetColorKmerCountLRB(succ, target_color_id);
        initial_state.count_unitigs_on_path_metric = 1;
        initial_state.total_bp_length_on_path = succ.size;
        initial_state.kmer_density_variance_acc.add(getUnitigAvgTargetKmerDensityLRB(succ, target_color_id, k_val));
        initial_state.prev_unitig_was_high_coverage = false;
        if(high_coverage_candidates_canonical.count(succ_id_canonical) && high_coverage_candidates_canonical.at(succ_id_canonical)){
            initial_state.high_coverage_unitigs_traversed = 1;
        }
        initial_state.unitig_visit_counts_in_path[succ_id_strand] = 1;
        initial_state.calculate_beam_heuristic_score(high_coverage_candidates_canonical, graph_obj, target_color_id, visited_globally_canonical, visited_in_this_beam_run_strands, LRB_LOOKAHEAD_MINI_EXPLORE_DEPTH);

        ucm_cache_for_this_bfs[initial_state.current_id_strand] = succ;
        visited_in_this_beam_run_strands.insert(initial_state.current_id_strand);
        current_beam.push_back(initial_state);
    }

    if (!current_beam.empty()){
        std::sort(current_beam.rbegin(), current_beam.rend());
        if (current_beam.size() > static_cast<size_t>(current_beam_width)) {
            current_beam.resize(current_beam_width);
        }
    }

    int total_states_expanded_this_call = 0;

    for (int d_loop = 1; d_loop < current_exploration_max_depth && !current_beam.empty() && total_states_expanded_this_call < current_max_total_states; ++d_loop) {
        std::vector<LoopResolvingBeam_PathState> next_beam_candidates;
        if (enable_logging) logger << "        [LRB_BeamIter] Depth " << d_loop + 1 << ", BeamSize: " << current_beam.size() << ", StatesExpanded: " << total_states_expanded_this_call << std::endl;

        for (const auto& current_path_state : current_beam) {
            if (total_states_expanded_this_call >= current_max_total_states) break;
            total_states_expanded_this_call++;

            bool was_extended_this_iter = false;
            bool current_ucm_is_hc = high_coverage_candidates_canonical.count(current_path_state.current_ucm.getUnitigHead().rep().toString()) &&
                                     high_coverage_candidates_canonical.at(current_path_state.current_ucm.getUnitigHead().rep().toString());

            for (const auto& succ_explore : current_path_state.current_ucm.getSuccessors()) {
                if (succ_explore.isEmpty) continue;
                std::string succ_explore_id_canonical = succ_explore.getUnitigHead().rep().toString();
                std::string succ_explore_id_strand = succ_explore_id_canonical + (succ_explore.strand ? "+" : "-");

                if (visited_globally_canonical.count(succ_explore_id_canonical) || !unitigHasTargetColorLRB(succ_explore, target_color_id)) {
                    continue;
                }

                int current_visit_count_for_succ = current_path_state.unitig_visit_counts_in_path.count(succ_explore_id_strand) ? current_path_state.unitig_visit_counts_in_path.at(succ_explore_id_strand) : 0;

                if (visited_in_this_beam_run_strands.count(succ_explore_id_strand) && current_visit_count_for_succ >= LRB_MAX_LOOP_UNROLL_COUNT) {
                    continue; // Already fully explored or unrolled max times in this beam search call
                }

                bool attempt_unroll = false;
                int num_copies_to_unroll = 0;
                bool succ_is_hc = high_coverage_candidates_canonical.count(succ_explore_id_canonical) && high_coverage_candidates_canonical.at(succ_explore_id_canonical);

                // Loop detection and unrolling logic (simplified for this context)
                if (succ_is_hc && current_visit_count_for_succ < LRB_MAX_LOOP_UNROLL_COUNT) {
                    bool is_direct_loop_back_to_current = false;
                    // Check if succ_explore is the twin of current_path_state.current_ucm
                    if (succ_explore.getUnitigHead().rep() == current_path_state.current_ucm.getUnitigHead().rep() && succ_explore.strand == !current_path_state.current_ucm.strand) {
                        is_direct_loop_back_to_current = true;
                    } else { // Check if succ_explore leads directly back to current_path_state.current_ucm
                        for(const auto& s_succ : succ_explore.getSuccessors()){
                            if (s_succ == current_path_state.current_ucm) { // U -> S -> U pattern
                                is_direct_loop_back_to_current = true; break;
                            }
                        }
                    }

                    if (is_direct_loop_back_to_current) {
                        double succ_kmer_coverage = static_cast<double>(getUnitigTargetColorKmerCountLRB(succ_explore, target_color_id));
                        double avg_kmer_ref = (overall_avg_target_kmer_count > 0.05) ? overall_avg_target_kmer_count : 1.0;

                        if (succ_kmer_coverage > LRB_MIN_COVERAGE_RATIO_FOR_UNROLL * avg_kmer_ref) {
                            num_copies_to_unroll = static_cast<int>(std::round(succ_kmer_coverage / avg_kmer_ref));
                            num_copies_to_unroll = std::max(1, std::min(LRB_MAX_LOOP_UNROLL_COUNT - current_visit_count_for_succ, num_copies_to_unroll));
                            if (num_copies_to_unroll > 1) { // Only unroll if more than one copy is estimated
                                 attempt_unroll = true;
                                 if (enable_logging) logger << "        [LRB_LoopUnroll] Attempting to unroll " << succ_explore_id_strand << " " << num_copies_to_unroll << " times. (Visits: " << current_visit_count_for_succ << ")" << std::endl;
                            }
                        }
                    }
                }

                if (attempt_unroll) {
                    was_extended_this_iter = true;
                    LoopResolvingBeam_PathState unrolled_state = current_path_state;
                    unrolled_state.parent_id_strand_in_bfs_tree = current_path_state.current_id_strand;

                    for (int i = 0; i < num_copies_to_unroll; ++i) {
                        // Effectively, we are adding 'succ_explore' multiple times.
                        // The state represents the path *after* adding these copies.
                        unrolled_state.current_ucm = succ_explore; // The unitig being unrolled
                        unrolled_state.current_id_strand = succ_explore_id_strand; // Stays the same for all copies in terms of ID

                        unrolled_state.sum_target_kmers_on_path += getUnitigTargetColorKmerCountLRB(succ_explore, target_color_id);
                        unrolled_state.count_unitigs_on_path_metric++;
                        size_t u_seq_len = succ_explore.size;
                        size_t overlap = (k_val > 0 ? k_val - 1 : 0);
                        if (u_seq_len > 0) {
                             unrolled_state.total_bp_length_on_path += (u_seq_len > overlap ? u_seq_len - overlap : u_seq_len);
                        }
                        unrolled_state.kmer_density_variance_acc.add(getUnitigAvgTargetKmerDensityLRB(succ_explore, target_color_id, k_val));
                        if(succ_is_hc) unrolled_state.high_coverage_unitigs_traversed++;
                        unrolled_state.unitig_visit_counts_in_path[succ_explore_id_strand]++;
                        // Path reconstruction for unrolled loops is tricky with simple parent tracking.
                        // The final path will show one instance, but metrics reflect unrolling.
                        // Store the UCM for the (first instance of) this unrolled unitig if not already there.
                        if(ucm_cache_for_this_bfs.find(succ_explore_id_strand) == ucm_cache_for_this_bfs.end()){
                             ucm_cache_for_this_bfs[succ_explore_id_strand] = succ_explore;
                        }
                        if(i==0) bfs_parent_tracker[succ_explore_id_strand] = current_path_state.current_id_strand;

                    }
                    unrolled_state.depth = current_path_state.depth + 1; // Logical depth increase
                    unrolled_state.prev_unitig_was_high_coverage = current_ucm_is_hc;
                    unrolled_state.calculate_beam_heuristic_score(high_coverage_candidates_canonical, graph_obj, target_color_id, visited_globally_canonical, visited_in_this_beam_run_strands, LRB_LOOKAHEAD_MINI_EXPLORE_DEPTH);

                    if(!visited_in_this_beam_run_strands.count(unrolled_state.current_id_strand) || unrolled_state.unitig_visit_counts_in_path[unrolled_state.current_id_strand] < LRB_MAX_LOOP_UNROLL_COUNT) {
                         if(!visited_in_this_beam_run_strands.count(unrolled_state.current_id_strand)) { // Mark as visited in this run for non-unrolled paths
                            visited_in_this_beam_run_strands.insert(unrolled_state.current_id_strand);
                         }
                         next_beam_candidates.push_back(unrolled_state);
                    } else { // If fully unrolled/visited, finalize this path
                        finalize_and_add_lrb_path(unrolled_state, k_val, target_color_id, ucm_cache_for_this_bfs, bfs_parent_tracker, visited_globally_canonical, visited_in_this_beam_run_strands, high_coverage_candidates_canonical, completed_exploration_paths, current_exploration_max_depth, logger, enable_logging, true);
                    }

                } else { // Standard expansion (no unrolling or unroll was for 1 copy which is normal extension)
                     if (visited_in_this_beam_run_strands.count(succ_explore_id_strand)) continue;

                    was_extended_this_iter = true;
                    LoopResolvingBeam_PathState next_state_normal;
                    next_state_normal.parent_id_strand_in_bfs_tree = current_path_state.current_id_strand;
                    next_state_normal.current_ucm = succ_explore;
                    next_state_normal.current_id_strand = succ_explore_id_strand;
                    next_state_normal.depth = current_path_state.depth + 1;
                    next_state_normal.sum_target_kmers_on_path = current_path_state.sum_target_kmers_on_path + getUnitigTargetColorKmerCountLRB(succ_explore, target_color_id);
                    next_state_normal.count_unitigs_on_path_metric = current_path_state.count_unitigs_on_path_metric + 1;
                    size_t u_seq_len = succ_explore.size;
                    size_t overlap = (k_val > 0 ? k_val - 1 : 0);
                    next_state_normal.total_bp_length_on_path = current_path_state.total_bp_length_on_path;
                    if (u_seq_len > 0) next_state_normal.total_bp_length_on_path += (u_seq_len > overlap ? u_seq_len - overlap : u_seq_len);

                    next_state_normal.kmer_density_variance_acc = current_path_state.kmer_density_variance_acc;
                    next_state_normal.kmer_density_variance_acc.add(getUnitigAvgTargetKmerDensityLRB(succ_explore, target_color_id, k_val));
                    next_state_normal.prev_unitig_was_high_coverage = current_ucm_is_hc;
                    next_state_normal.high_coverage_unitigs_traversed = current_path_state.high_coverage_unitigs_traversed;
                    if(succ_is_hc){
                        next_state_normal.high_coverage_unitigs_traversed++;
                    }
                    next_state_normal.unitig_visit_counts_in_path = current_path_state.unitig_visit_counts_in_path;
                    next_state_normal.unitig_visit_counts_in_path[succ_explore_id_strand]++;
                    next_state_normal.calculate_beam_heuristic_score(high_coverage_candidates_canonical, graph_obj, target_color_id, visited_globally_canonical, visited_in_this_beam_run_strands, LRB_LOOKAHEAD_MINI_EXPLORE_DEPTH);

                    ucm_cache_for_this_bfs[next_state_normal.current_id_strand] = succ_explore;
                    bfs_parent_tracker[next_state_normal.current_id_strand] = current_path_state.current_id_strand;
                    visited_in_this_beam_run_strands.insert(next_state_normal.current_id_strand);
                    next_beam_candidates.push_back(next_state_normal);
                }
            }

            if (!was_extended_this_iter) {
                finalize_and_add_lrb_path(current_path_state, k_val, target_color_id, ucm_cache_for_this_bfs, bfs_parent_tracker, visited_globally_canonical, visited_in_this_beam_run_strands, high_coverage_candidates_canonical, completed_exploration_paths, current_exploration_max_depth, logger, enable_logging, current_path_state.unitig_visit_counts_in_path.size() > current_path_state.count_unitigs_on_path_metric);
            }
        }

        if (total_states_expanded_this_call >= current_max_total_states && d_loop < current_exploration_max_depth -1 && enable_logging) {
             logger << "        [LRB_BeamIter] Reached max total explored states (" << current_max_total_states <<") during depth " << d_loop+1 << " expansion." << std::endl;
        }

        current_beam.assign(next_beam_candidates.begin(), next_beam_candidates.end());
        if (!current_beam.empty()) {
            std::sort(current_beam.rbegin(), current_beam.rend());
            if (current_beam.size() > static_cast<size_t>(current_beam_width)) {
                current_beam.resize(current_beam_width);
            }
        }
    }

    for (const auto& final_beam_state : current_beam) {
        finalize_and_add_lrb_path(final_beam_state, k_val, target_color_id, ucm_cache_for_this_bfs, bfs_parent_tracker, visited_globally_canonical, visited_in_this_beam_run_strands, high_coverage_candidates_canonical, completed_exploration_paths, current_exploration_max_depth, logger, enable_logging, final_beam_state.unitig_visit_counts_in_path.size() > final_beam_state.count_unitigs_on_path_metric);
    }

    if (completed_exploration_paths.empty()) {
         if (enable_logging) logger << "      [LRB_Explore] No valid exploration paths found after Beam Search." << std::endl;
         return LoopResolvingBeam_FinalPath();
    }

    auto best_exploration_it = std::max_element(completed_exploration_paths.begin(), completed_exploration_paths.end(),
        [current_exploration_max_depth](const LoopResolvingBeam_FinalPath& a, const LoopResolvingBeam_FinalPath& b){
            return a.calculate_final_score(current_exploration_max_depth) < b.calculate_final_score(current_exploration_max_depth);
        });

    if (enable_logging) {
        logger << "      [LRB_Explore] Evaluation: Considered " << completed_exploration_paths.size() << " completed exploration paths." << std::endl;
        if (best_exploration_it != completed_exploration_paths.end() && best_exploration_it->depth_unitigs > 0) {
             logger << "      [LRB_Explore] Chosen best explored path (ending with "
                   << (best_exploration_it->last_unitig.isEmpty ? "N/A" : best_exploration_it->last_unitig.getUnitigHead().rep().toString())
                   << (best_exploration_it->last_unitig.isEmpty ? "" : (best_exploration_it->last_unitig.strand ? "+" : "-"))
                   << "): Score=" << std::fixed << std::setprecision(2) << best_exploration_it->calculate_final_score(current_exploration_max_depth)
                   << ", AvgKmers=" << best_exploration_it->avg_target_kmers_per_unitig
                   << ", BP_Len=" << best_exploration_it->total_bp_length
                   << ", CovVar=" << std::fixed << std::setprecision(4) << best_exploration_it->coverage_variance
                   << ", ExitSucc=" << best_exploration_it->num_exit_successors
                   << ", HCInPath=" << best_exploration_it->high_coverage_unitigs_in_path
                   << ", StartsHC=" << best_exploration_it->starts_with_high_cov_repeat
                   << ", EndsHC=" << best_exploration_it->ends_with_high_cov_repeat
                   << ", UnrolledLoop=" << best_exploration_it->unrolled_a_loop
                   << ")" << std::endl;
            return *best_exploration_it;
        }
        logger << "      [LRB_Explore] No best path could be determined from completed explorations." << std::endl;
    }
     return (best_exploration_it != completed_exploration_paths.end() && best_exploration_it->depth_unitigs > 0) ? *best_exploration_it : LoopResolvingBeam_FinalPath();
}

} // End anonymous namespace

namespace assemblypipeline {

// Main function for the "LoopResolvingBeamAssembler" strategy.
std::vector<DetailedContig> generateContigsLoopResolvingBeam(
    MyGraph& graph,
    size_t color_id,
    size_t k, // k-mer size
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    // This assembler, "LoopResolvingBeamAssembler", uses a beam search approach
    // with an added capability to detect and "unroll" simple tandem repeats.
    // It maintains a beam of promising paths, evaluates them based on contextual cues
    // (coverage, length, variance, high-coverage unitigs), and attempts to estimate
    // copy numbers for short loops. Paths extended through branches (via beam search)
    // or complete paths originating from unvisited unitigs are output as `DetailedContig` objects.

    // Adapt beam parameters based on k-mer size (example adaptation)
    int local_max_depth = LRB_DEFAULT_EXPLORATION_MAX_DEPTH;
    int local_beam_width = LRB_DEFAULT_BEAM_WIDTH;
    int local_max_states = LRB_DEFAULT_MAX_TOTAL_EXPLORED_STATES;

    if (k < 41) {
        local_max_depth = 3; local_beam_width = 7; local_max_states = 800;
    } else if (k < 101) {
    } else {
        local_max_depth = 5; local_beam_width = 4; local_max_states = 600;
    }

    if (enable_logging) {
        logger << "[LoopResolvingBeamAssembler] Strategy: " << strategy_name
               << ", Color: " << color_id << ", k: " << k << std::endl;
        logger << "  Adaptive Beam Params: MaxDepth=" << local_max_depth
               << ", BeamWidth=" << local_beam_width << ", MaxTotalStates=" << local_max_states << std::endl;
        logger << "  Loop Unrolling: MaxCount=" << LRB_MAX_LOOP_UNROLL_COUNT << ", MinCoverageRatioForUnroll=" << LRB_MIN_COVERAGE_RATIO_FOR_UNROLL << std::endl;
    }

    // Pre-analysis for high-coverage candidates
    std::unordered_map<std::string, size_t> unitig_target_kmer_counts;
    std::vector<size_t> all_target_kmer_counts_for_stats;
    for(const auto& ucm : graph) {
        if(unitigHasTargetColorLRB(ucm, color_id)){
            size_t count = getUnitigTargetColorKmerCountLRB(ucm, color_id);
            unitig_target_kmer_counts[ucm.getUnitigHead().rep().toString()] = count;
            if (count > 0) all_target_kmer_counts_for_stats.push_back(count);
        }
    }
    double overall_avg_target_kmer_count = 0.0;
    if(!all_target_kmer_counts_for_stats.empty()){
        overall_avg_target_kmer_count = static_cast<double>(std::accumulate(all_target_kmer_counts_for_stats.begin(), all_target_kmer_counts_for_stats.end(), 0ULL))
                                       / static_cast<double>(all_target_kmer_counts_for_stats.size());
    }
    std::unordered_map<std::string, bool> high_coverage_candidates_canonical;
    if (overall_avg_target_kmer_count > 0.1) {
        for(const auto& ucm : graph) {
            std::string can_id = ucm.getUnitigHead().rep().toString();
            auto it = unitig_target_kmer_counts.find(can_id);
            if (it != unitig_target_kmer_counts.end()){
                 if (static_cast<double>(it->second) > LRB_HIGH_COVERAGE_FACTOR * overall_avg_target_kmer_count) {
                    high_coverage_candidates_canonical[can_id] = true;
                } else {
                    high_coverage_candidates_canonical[can_id] = false;
                }
            } else {
                 high_coverage_candidates_canonical[can_id] = false;
            }
        }
    }
     if (enable_logging) {
         size_t hc_count = 0;
         for(const auto& entry : high_coverage_candidates_canonical){ if(entry.second) hc_count++;}
         logger << "  Pre-analysis: Avg target kmer count for color " << color_id << ": " << std::fixed << std::setprecision(2) << overall_avg_target_kmer_count
               << ". High-Coverage candidates (target color): " << hc_count << std::endl;
    }


    std::vector<DetailedContig> generated_contigs;
    std::unordered_set<std::string> visited_unitigs_globally_canonical;
    int contig_id_counter = 0;

    std::vector<MyConstUnitigMap> all_initial_starts;
    for (const auto& ucm : graph) {
        if (unitigHasTargetColorLRB(ucm, color_id)) {
            all_initial_starts.push_back(ucm);
        }
    }
    // Optional: Sort all_initial_starts
    if (enable_logging) logger << "Found " << all_initial_starts.size() << " potential starting unitigs." << std::endl;

    for (const auto& start_node : all_initial_starts) {
        if (visited_unitigs_globally_canonical.count(start_node.getUnitigHead().rep().toString())) {
            continue;
        }

        if (enable_logging) logger << "  Starting new component search from: "
                                   << start_node.getUnitigHead().rep().toString() << (start_node.strand ? "+" : "-") << std::endl;

        std::string current_component_sequence;
        std::vector<MyConstUnitigMap> current_component_unitigs;
        std::unordered_set<std::string> visited_in_current_component_path_strands;
        double sum_target_kmers_for_comp = 0.0;
        size_t unitig_count_for_comp_metric = 0;
        bool component_involved_unrolling = false;

        MyConstUnitigMap current_main_ucm = start_node;
        int path_steps_safety = 0;
        const int MAX_COMPONENT_PATH_STEPS = local_max_states * 3; // Safety break

        while (path_steps_safety++ < MAX_COMPONENT_PATH_STEPS) {
            std::string ucm_id_canonical = current_main_ucm.getUnitigHead().rep().toString();
            std::string ucm_id_strand = ucm_id_canonical + (current_main_ucm.strand ? "+" : "-");

            if (current_main_ucm.isEmpty) {
                 if (enable_logging) logger << "    Path broken: current unitig " << ucm_id_strand << " is empty." << std::endl;
                 break;
            }
            if ((!current_component_sequence.empty() && visited_unitigs_globally_canonical.count(ucm_id_canonical)) ||
                visited_in_current_component_path_strands.count(ucm_id_strand)) {
                // Log path break
                break;
            }

            std::string u_seq = current_main_ucm.mappedSequenceToString();
            if (u_seq.empty() && !current_main_ucm.isEmpty) {
                if (current_component_sequence.empty() && current_component_unitigs.empty()) {
                     if (enable_logging) logger << "    Warning: Initial unitig " << ucm_id_strand << " has empty sequence. Checking successors." << std::endl;
                } else {
                    if (enable_logging) logger << "    Warning: Unitig " << ucm_id_strand << " has empty mapped sequence. Ending path." << std::endl;
                    break;
                }
            }

            if (!u_seq.empty() || current_component_unitigs.empty()) {
                if (current_component_sequence.empty()) {
                    current_component_sequence = u_seq;
                } else {
                    if (k > 0 && u_seq.length() >= (k - 1)) {
                        current_component_sequence += u_seq.substr(k - 1);
                    } else if (u_seq.length() > 0) {
                        current_component_sequence += u_seq;
                    }
                }
            }


            current_component_unitigs.push_back(current_main_ucm);
            visited_in_current_component_path_strands.insert(ucm_id_strand);

            sum_target_kmers_for_comp += getUnitigTargetColorKmerCountLRB(current_main_ucm, color_id);
            unitig_count_for_comp_metric++;

            std::vector<MyConstUnitigMap> valid_successors;
            for (const auto& succ : current_main_ucm.getSuccessors()) {
                if (succ.isEmpty) continue;
                std::string succ_can_id = succ.getUnitigHead().rep().toString();
                std::string succ_str_id = succ_can_id + (succ.strand ? "+" : "-");
                if (visited_unitigs_globally_canonical.count(succ_can_id) ||
                    visited_in_current_component_path_strands.count(succ_str_id) ||
                    !unitigHasTargetColorLRB(succ, color_id) ) {
                    continue;
                }
                valid_successors.push_back(succ);
            }

            if (valid_successors.empty()) {
                if (enable_logging) logger << "    Path ended: No valid successors for " << ucm_id_strand << "." << std::endl;
                break;
            } else if (valid_successors.size() == 1) {
                MyConstUnitigMap next_ucm = valid_successors[0];
                std::string next_ucm_canon_id = next_ucm.getUnitigHead().rep().toString();
                if (visited_unitigs_globally_canonical.count(next_ucm_canon_id) &&
                    !visited_in_current_component_path_strands.count(next_ucm_canon_id + (next_ucm.strand ? "+" : "-"))) {
                     if (enable_logging) logger << "    Path ended: Single successor " << next_ucm_canon_id << (next_ucm.strand ? "+" : "-")
                            << " is globally visited. Preventing merge." << std::endl;
                     break;
                }
                current_main_ucm = next_ucm;
            } else { // Branch
                if (enable_logging) logger << "    Branch at " << ucm_id_strand << " (" << valid_successors.size() << " choices). Invoking Loop Resolving Beam Search..." << std::endl;

                LoopResolvingBeam_FinalPath best_segment = explore_paths_with_loop_resolving_beam(
                    valid_successors, color_id, k,
                    visited_unitigs_globally_canonical,
                    high_coverage_candidates_canonical,
                    overall_avg_target_kmer_count,
                    graph, // Pass the graph object itself
                    local_max_depth, local_beam_width, local_max_states,
                    logger, enable_logging
                );

                if (best_segment.unitigs_in_path.empty() || best_segment.total_bp_length == 0) {
                    if (enable_logging) logger << "    Beam Search from " << ucm_id_strand << " failed or yielded empty segment. Ending path." << std::endl;
                    break;
                }
                 if(best_segment.unrolled_a_loop) component_involved_unrolling = true;

                if (enable_logging) logger << "    Beam Search resolved branch. Chosen segment: " << best_segment.unitigs_in_path.size() << " unitigs, "
                                           << best_segment.total_bp_length << "bp. Unrolled: " << (best_segment.unrolled_a_loop ? "Yes" : "No") << std::endl;

                if (!best_segment.assembled_sequence.empty()){
                    size_t overlap = (k > 0 ? k - 1 : 0);
                     if (current_component_sequence.empty() && current_component_unitigs.size() == 1 && current_component_unitigs[0] == start_node && start_node.mappedSequenceToString().empty()){
                        current_component_sequence = best_segment.assembled_sequence;
                    } else if (best_segment.assembled_sequence.length() > overlap) {
                         current_component_sequence += best_segment.assembled_sequence.substr(overlap);
                    } else if (best_segment.assembled_sequence.length() > 0) {
                        current_component_sequence += best_segment.assembled_sequence;
                    }
                }

                for (const auto& ucm_in_segment : best_segment.unitigs_in_path) {
                    current_component_unitigs.push_back(ucm_in_segment);
                    visited_in_current_component_path_strands.insert(ucm_in_segment.getUnitigHead().rep().toString() + (ucm_in_segment.strand ? "+" : "-"));
                    sum_target_kmers_for_comp += getUnitigTargetColorKmerCountLRB(ucm_in_segment, color_id);
                    unitig_count_for_comp_metric++;
                }
                current_main_ucm = best_segment.last_unitig;
            }
        }

        if (path_steps_safety >= MAX_COMPONENT_PATH_STEPS && enable_logging) {
             logger << "    Warning: Component construction for start " << start_node.getUnitigHead().rep().toString()
                   << " reached safety step limit (" << MAX_COMPONENT_PATH_STEPS <<")." << std::endl;
        }


        if (!current_component_sequence.empty() && !current_component_unitigs.empty()) {
            contig_id_counter++;
            std::string contig_name = strategy_name + "_Contig" + std::to_string(contig_id_counter) +
                                      "_c" + std::to_string(color_id) + "_k" + std::to_string(k) +
                                      (component_involved_unrolling ? "_unrolled" : "");
            double avg_kmers = (unitig_count_for_comp_metric == 0) ? 0.0 : sum_target_kmers_for_comp / static_cast<double>(unitig_count_for_comp_metric);

            DetailedContig new_contig(
                contig_id_counter, contig_name, current_component_sequence,
                current_component_unitigs, avg_kmers);

            generated_contigs.push_back(new_contig);

            if (enable_logging) {
                logger << "  Finalized Contig ID " << contig_id_counter << " (Name: " << new_contig.name
                       << ", Length: " << new_contig.total_bp_length << ", Unitigs: " << new_contig.unitig_maps.size()
                       << ", AvgKmers: " << std::fixed << std::setprecision(2) << new_contig.avg_target_color_kmers << ")." << std::endl;
            }
            for(const auto& um_final : current_component_unitigs) {
                visited_unitigs_globally_canonical.insert(um_final.getUnitigHead().rep().toString());
            }
        } else {
            if (enable_logging) logger << "  Component starting from " << start_node.getUnitigHead().rep().toString() << (start_node.strand ? "+" : "-")
                                       << " did not result in a valid contig." << std::endl;
        }
    }

    if (enable_logging) logger << strategy_name << " finished. Total contigs generated: " << generated_contigs.size() << std::endl;
    return generated_contigs;
}

namespace {
    struct LoopResolvingBeamAssemblerRegistration {
        LoopResolvingBeamAssemblerRegistration() {
            StrategyRegistry::register_assembler("beam_loop", generateContigsLoopResolvingBeam);
        }
    };
    static LoopResolvingBeamAssemblerRegistration loop_resolving_beam_registration_instance;
}

} // namespace assemblypipeline