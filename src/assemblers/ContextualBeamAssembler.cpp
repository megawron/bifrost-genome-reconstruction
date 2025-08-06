#include "ContextualBeamAssembler.hpp"
#include <vector>
#include <string>
#include <deque>
#include <unordered_set>
#include <unordered_map>
#include <algorithm> // For std::sort, std::max_element, std::accumulate
#include <map>
#include <cmath>
#include <numeric>   // For std::accumulate
#include <iomanip>   // For std::fixed, std::setprecision

// Anonymous namespace for helper structures and functions internal to this assembler
namespace {

// --- Parameters for the Contextual Beam Search strategy ---
const int CONTEXTUAL_BEAM_MAX_DEPTH = 6;
const int CONTEXTUAL_BEAM_WIDTH = 10;
const int CONTEXTUAL_BEAM_MAX_TOTAL_STATES = 1000;
const double CONTEXTUAL_BEAM_KMER_DENSITY_SMOOTHING = 1.0;
const double CONTEXTUAL_BEAM_HIGH_COVERAGE_FACTOR = 2.5;

// --- Scoring weights for final path selection ---
const double FINAL_SCORE_AVG_KMERS_WEIGHT = 100.0;
const double FINAL_SCORE_BP_LENGTH_WEIGHT = 0.15;
const double FINAL_SCORE_COVERAGE_VARIANCE_PENALTY = -80.0;
const double FINAL_SCORE_EXIT_QUALITY_WEIGHT = 35.0;
const double FINAL_SCORE_BONUS_EXITED_REPEAT = 300.0;
const double FINAL_SCORE_PENALTY_STUCK_IN_REPEAT = -450.0;
const double FINAL_SCORE_PENALTY_ENDED_IN_REPEAT = -180.0;
const double FINAL_SCORE_PENALTY_VERY_SHORT_PATH = -200.0;

// --- Scoring weights for heuristic score within the beam ---
const double BEAM_HEURISTIC_AVG_KMERS_WEIGHT = 50.0;
const double BEAM_HEURISTIC_BP_LENGTH_WEIGHT = 0.05;
const double BEAM_HEURISTIC_COVERAGE_VARIANCE_PENALTY = -40.0;
const double BEAM_HEURISTIC_CURRENT_IS_HC_PENALTY = -25.0;
const double BEAM_HEURISTIC_EXITING_HC_BONUS = 60.0;

// Helper to check if a unitig has the target color.
bool unitigHasTargetColorCB(const MyConstUnitigMap& ucm, size_t target_color_id) {
    const UnitigColors* cols = ucm.getData()->getUnitigColors(ucm);
    return cols && (cols->size(ucm, target_color_id) > 0);
}

// Helper to get the k-mer count of the target color in a unitig.
size_t getUnitigTargetColorKmerCountCB(const MyConstUnitigMap& ucm, size_t target_color_id) {
    const UnitigColors* cols = ucm.getData()->getUnitigColors(ucm);
    return cols ? cols->size(ucm, target_color_id) : 0;
}

// Calculates average k-mer density for the target color in a unitig.
double getUnitigAvgTargetKmerDensityCB(const MyConstUnitigMap& ucm, size_t target_color_id, size_t k_val) {
    if (ucm.isEmpty || ucm.size < k_val) return 0.0;
    size_t num_kmers_in_unitig = ucm.size - k_val + 1;
    if (num_kmers_in_unitig == 0) return 0.0;
    return static_cast<double>(getUnitigTargetColorKmerCountCB(ucm, target_color_id)) / static_cast<double>(num_kmers_in_unitig + CONTEXTUAL_BEAM_KMER_DENSITY_SMOOTHING);
}

// Accumulator for calculating variance.
struct ContextualBeam_VarianceAccumulator {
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
struct ContextualBeam_PathState {
    MyConstUnitigMap current_ucm;
    std::string current_id_strand;
    std::string parent_id_strand_in_bfs_tree;
    int depth; // Number of expansion steps in the beam search
    double sum_target_kmers_on_path;
    size_t count_unitigs_on_path_metric; // For calculating averages
    size_t total_bp_length_on_path;
    ContextualBeam_VarianceAccumulator kmer_density_variance_acc;
    int high_coverage_unitigs_traversed;
    bool prev_unitig_was_high_coverage; // Was the unitig before current_ucm a high-coverage one?
    double heuristic_score_for_beam; // Score used to rank paths within the beam

    ContextualBeam_PathState() : depth(0), sum_target_kmers_on_path(0.0), count_unitigs_on_path_metric(0),
                                 total_bp_length_on_path(0), high_coverage_unitigs_traversed(0),
                                 prev_unitig_was_high_coverage(false), heuristic_score_for_beam(0.0) {}

    double getAverageTargetKmersPerUnitig() const {
        if (count_unitigs_on_path_metric == 0) return 0.0;
        return sum_target_kmers_on_path / static_cast<double>(count_unitigs_on_path_metric);
    }

    // Calculates the heuristic score for keeping this path state in the beam.
    void calculate_beam_heuristic_score(const std::unordered_map<std::string, bool>& high_coverage_candidates) {
        heuristic_score_for_beam = getAverageTargetKmersPerUnitig() * BEAM_HEURISTIC_AVG_KMERS_WEIGHT;
        heuristic_score_for_beam += static_cast<double>(total_bp_length_on_path) * BEAM_HEURISTIC_BP_LENGTH_WEIGHT;
        heuristic_score_for_beam += kmer_density_variance_acc.get_variance() * BEAM_HEURISTIC_COVERAGE_VARIANCE_PENALTY;

        bool current_is_hc = high_coverage_candidates.count(current_ucm.getUnitigHead().rep().toString()) &&
                             high_coverage_candidates.at(current_ucm.getUnitigHead().rep().toString());

        if(prev_unitig_was_high_coverage && !current_is_hc) {
            heuristic_score_for_beam += BEAM_HEURISTIC_EXITING_HC_BONUS; // Bonus for exiting a HC region
        } else if (current_is_hc) {
            // Penalty for being in/entering a HC region, slightly increased if already traversed many
            heuristic_score_for_beam += BEAM_HEURISTIC_CURRENT_IS_HC_PENALTY * (1.0 + static_cast<double>(high_coverage_unitigs_traversed) * 0.1);
        }
    }

    // Comparison for sorting states in the beam (higher score is better).
    bool operator<(const ContextualBeam_PathState& other) const {
        return heuristic_score_for_beam < other.heuristic_score_for_beam;
    }
};

// Represents a fully explored path segment, evaluated for final selection.
struct ContextualBeam_FinalPath {
    std::vector<MyConstUnitigMap> unitigs_in_path;
    std::string assembled_sequence;
    MyConstUnitigMap first_unitig;
    MyConstUnitigMap last_unitig;
    int depth_unitigs; // Total number of unitigs in this path
    double avg_target_kmers_per_unitig;
    size_t total_bp_length;
    double coverage_variance;
    int num_exit_successors; // How many ways out from the end of this path?
    bool starts_with_high_cov_repeat;
    bool ends_with_high_cov_repeat;
    int high_coverage_unitigs_in_path; // Count of HC unitigs
    size_t k_mer_size_config; // k-mer size used for assembly

    ContextualBeam_FinalPath() : depth_unitigs(0), avg_target_kmers_per_unitig(0.0), total_bp_length(0),
                                 coverage_variance(0.0), num_exit_successors(-1),
                                 starts_with_high_cov_repeat(false), ends_with_high_cov_repeat(false),
                                 high_coverage_unitigs_in_path(0), k_mer_size_config(0) {}

    // Calculates the final score for this path, used to select the best among completed paths.
    double calculate_final_score() const {
        double score = 0.0;
        score += avg_target_kmers_per_unitig * FINAL_SCORE_AVG_KMERS_WEIGHT;
        score += static_cast<double>(total_bp_length) * FINAL_SCORE_BP_LENGTH_WEIGHT;
        score += coverage_variance * FINAL_SCORE_COVERAGE_VARIANCE_PENALTY;

        if (num_exit_successors != -1) { // Fewer exits are preferred (less ambiguity)
            score += (5.0 - std::min(5, num_exit_successors)) * FINAL_SCORE_EXIT_QUALITY_WEIGHT;
        }

        if (starts_with_high_cov_repeat && !ends_with_high_cov_repeat && total_bp_length > k_mer_size_config * 2 && depth_unitigs > 1) {
            score += FINAL_SCORE_BONUS_EXITED_REPEAT;
        } else if (starts_with_high_cov_repeat && ends_with_high_cov_repeat && depth_unitigs >= CONTEXTUAL_BEAM_MAX_DEPTH -1 && high_coverage_unitigs_in_path > 1) {
            score += FINAL_SCORE_PENALTY_STUCK_IN_REPEAT;
        } else if (!starts_with_high_cov_repeat && ends_with_high_cov_repeat && high_coverage_unitigs_in_path > 0){
            score += FINAL_SCORE_PENALTY_ENDED_IN_REPEAT;
        }

        if (depth_unitigs <= 1 && total_bp_length < k_mer_size_config * 3 && total_bp_length > 0 && k_mer_size_config > 0) {
             score += FINAL_SCORE_PENALTY_VERY_SHORT_PATH;
        }
        return score;
    }

    // Comparison for std::max_element (higher score is better).
    bool operator<(const ContextualBeam_FinalPath& other) const {
       return calculate_final_score() < other.calculate_final_score();
    }
};

// Reconstructs the path of unitigs from BFS parent tracking information.
std::vector<MyConstUnitigMap> reconstruct_bfs_path_for_cb(
    const std::string& end_node_id_strand,
    const std::unordered_map<std::string, MyConstUnitigMap>& ucm_map,
    const std::unordered_map<std::string, std::string>& parent_map
) {
    std::vector<MyConstUnitigMap> path;
    std::string current = end_node_id_strand;
    int safety_count = 0;
    // Safety limit related to max depth and beam width
    while (!current.empty() && ucm_map.count(current) && safety_count++ < (CONTEXTUAL_BEAM_MAX_DEPTH + CONTEXTUAL_BEAM_WIDTH + 20)) {
        path.push_back(ucm_map.at(current));
        auto it = parent_map.find(current);
        if (it == parent_map.end() || it->second.empty() || it->second == current ) break;
        current = it->second;
    }
    std::reverse(path.begin(), path.end());
    return path;
}

// Converts a PathState from the beam search into a FinalPath for evaluation.
// This is called when a path in the beam terminates or reaches max depth.
void finalize_and_add_beam_path_for_cb(
    const ContextualBeam_PathState& beam_state,
    size_t k_val, size_t target_color_id,
    const std::unordered_map<std::string, MyConstUnitigMap>& ucm_cache_for_bfs,
    const std::unordered_map<std::string, std::string>& bfs_parent_tracker,
    const std::unordered_set<std::string>& visited_globally_canonical,
    const std::unordered_set<std::string>& visited_in_this_beam_search_strands, // Visited within the current beam search call
    const std::unordered_map<std::string, bool>& high_coverage_candidates,
    std::vector<ContextualBeam_FinalPath>& completed_paths
) {
    ContextualBeam_FinalPath final_path;
    final_path.k_mer_size_config = k_val;
    final_path.unitigs_in_path = reconstruct_bfs_path_for_cb(beam_state.current_id_strand, ucm_cache_for_bfs, bfs_parent_tracker);

    if (final_path.unitigs_in_path.empty()) {
        final_path.depth_unitigs = 0;
    } else {
        final_path.first_unitig = final_path.unitigs_in_path.front();
        final_path.last_unitig = final_path.unitigs_in_path.back();
        // Assemble sequence for the final path
        final_path.assembled_sequence = final_path.unitigs_in_path[0].mappedSequenceToString();
        for(size_t i=1; i < final_path.unitigs_in_path.size(); ++i){
            std::string seg = final_path.unitigs_in_path[i].mappedSequenceToString();
            size_t overlap_len = (k_val > 0 ? k_val - 1 : 0);
            if (seg.length() >= overlap_len) final_path.assembled_sequence += seg.substr(overlap_len);
            else if (seg.length() > 0) final_path.assembled_sequence += seg;
        }
        final_path.depth_unitigs = static_cast<int>(final_path.unitigs_in_path.size());
    }

    final_path.avg_target_kmers_per_unitig = beam_state.getAverageTargetKmersPerUnitig();
    final_path.total_bp_length = beam_state.total_bp_length_on_path; // Use length from state for consistency with heuristic
    final_path.coverage_variance = beam_state.kmer_density_variance_acc.get_variance();
    final_path.high_coverage_unitigs_in_path = beam_state.high_coverage_unitigs_traversed;

    if(!final_path.unitigs_in_path.empty()){
         final_path.starts_with_high_cov_repeat = high_coverage_candidates.count(final_path.first_unitig.getUnitigHead().rep().toString()) &&
                                                 high_coverage_candidates.at(final_path.first_unitig.getUnitigHead().rep().toString());
         final_path.ends_with_high_cov_repeat = high_coverage_candidates.count(final_path.last_unitig.getUnitigHead().rep().toString()) &&
                                                high_coverage_candidates.at(final_path.last_unitig.getUnitigHead().rep().toString());
        // Calculate number of valid exit successors
        final_path.num_exit_successors = 0;
        for(const auto& succ : final_path.last_unitig.getSuccessors()){
            std::string succ_can_id = succ.getUnitigHead().rep().toString();
            // An exit is valid if it has target color, is not globally part of another contig,
            // and was not already explored exhaustively in *this specific beam search run*.
            if(!succ.isEmpty && unitigHasTargetColorCB(succ, target_color_id) &&
               !visited_globally_canonical.count(succ_can_id) &&
               !visited_in_this_beam_search_strands.count(succ_can_id + (succ.strand ? "+" : "-"))
            ){
                final_path.num_exit_successors++;
            }
        }
    }
    if (final_path.depth_unitigs > 0) { // Only add paths with at least one unitig
       completed_paths.push_back(final_path);
    }
}

// This function performs the beam search exploration from a set of initial successor unitigs.
// It's called when the main contig-building process encounters a branch.
ContextualBeam_FinalPath explore_paths_with_beam_search_cb(
    const std::vector<MyConstUnitigMap>& initial_successors,
    size_t target_color_id, size_t k_val,
    const std::unordered_set<std::string>& visited_globally_canonical,
    const std::unordered_map<std::string, bool>& high_coverage_candidates_canonical,
    std::ostream& logger,
    bool enable_logging
) {
    if (enable_logging) {
        logger << "      [ContextualBeam_Explore] Starting Beam Search. BeamWidth=" << CONTEXTUAL_BEAM_WIDTH
               << ", MaxDepth=" << CONTEXTUAL_BEAM_MAX_DEPTH << ", MaxStates=" << CONTEXTUAL_BEAM_MAX_TOTAL_STATES
               << ", InitialBranches=" << initial_successors.size() << std::endl;
    }

    std::vector<ContextualBeam_FinalPath> completed_exploration_paths;
    std::vector<ContextualBeam_PathState> current_beam;

    std::unordered_map<std::string, MyConstUnitigMap> ucm_cache_for_this_bfs;
    std::unordered_map<std::string, std::string> bfs_parent_tracker;
    std::unordered_set<std::string> visited_in_this_beam_search_strands; // Tracks unitig+strand within this beam search call

    // Initialize the first beam with initial successors
    for (const auto& succ : initial_successors) {
        std::string succ_id_canonical = succ.getUnitigHead().rep().toString();
        std::string succ_id_strand = succ_id_canonical + (succ.strand ? "+" : "-");

        if (visited_globally_canonical.count(succ_id_canonical) || visited_in_this_beam_search_strands.count(succ_id_strand)) {
            continue;
        }

        ContextualBeam_PathState initial_state;
        initial_state.current_ucm = succ;
        initial_state.current_id_strand = succ_id_strand;
        initial_state.depth = 1; // First step of expansion
        initial_state.sum_target_kmers_on_path = getUnitigTargetColorKmerCountCB(succ, target_color_id);
        initial_state.count_unitigs_on_path_metric = 1;
        initial_state.total_bp_length_on_path = succ.size;
        initial_state.kmer_density_variance_acc.add(getUnitigAvgTargetKmerDensityCB(succ, target_color_id, k_val));
        initial_state.prev_unitig_was_high_coverage = false; // No predecessor in this exploration context
        if(high_coverage_candidates_canonical.count(succ_id_canonical) && high_coverage_candidates_canonical.at(succ_id_canonical)){
            initial_state.high_coverage_unitigs_traversed = 1;
        }
        initial_state.calculate_beam_heuristic_score(high_coverage_candidates_canonical);

        ucm_cache_for_this_bfs[initial_state.current_id_strand] = succ;
        visited_in_this_beam_search_strands.insert(initial_state.current_id_strand);
        current_beam.push_back(initial_state);
    }

    // Sort initial beam and prune to beam width
    if (!current_beam.empty()) {
        std::sort(current_beam.rbegin(), current_beam.rend()); // Sort descending by heuristic_score
        if (current_beam.size() > static_cast<size_t>(CONTEXTUAL_BEAM_WIDTH)) {
            current_beam.resize(CONTEXTUAL_BEAM_WIDTH);
        }
    }

    int total_states_expanded_this_call = 0;

    // Beam search iterations (depth-limited)
    for (int d_loop = 1; d_loop < CONTEXTUAL_BEAM_MAX_DEPTH && !current_beam.empty() && total_states_expanded_this_call < CONTEXTUAL_BEAM_MAX_TOTAL_STATES; ++d_loop) {
        std::vector<ContextualBeam_PathState> next_beam_candidates;
        if (enable_logging) {
            logger << "        [ContextualBeam_BeamIter] Depth " << d_loop + 1 << ", Current Beam Size: " << current_beam.size()
                   << ", Total States Expanded: " << total_states_expanded_this_call << std::endl;
        }

        for (const auto& current_path_in_beam : current_beam) {
            if (total_states_expanded_this_call >= CONTEXTUAL_BEAM_MAX_TOTAL_STATES) break;
            total_states_expanded_this_call++;

            bool was_extended_in_iteration = false;
            bool current_ucm_is_hc = high_coverage_candidates_canonical.count(current_path_in_beam.current_ucm.getUnitigHead().rep().toString()) &&
                                     high_coverage_candidates_canonical.at(current_path_in_beam.current_ucm.getUnitigHead().rep().toString());

            for (const auto& succ_explore : current_path_in_beam.current_ucm.getSuccessors()) {
                if (succ_explore.isEmpty) continue;
                std::string succ_explore_id_canonical = succ_explore.getUnitigHead().rep().toString();
                std::string succ_explore_id_strand = succ_explore_id_canonical + (succ_explore.strand ? "+" : "-");

                if (visited_globally_canonical.count(succ_explore_id_canonical) ||
                    visited_in_this_beam_search_strands.count(succ_explore_id_strand) || // Cycle within this beam search call
                    !unitigHasTargetColorCB(succ_explore, target_color_id)) {
                    continue;
                }

                was_extended_in_iteration = true;
                ContextualBeam_PathState next_state;
                next_state.parent_id_strand_in_bfs_tree = current_path_in_beam.current_id_strand;
                next_state.current_ucm = succ_explore;
                next_state.current_id_strand = succ_explore_id_strand;
                next_state.depth = current_path_in_beam.depth + 1;

                next_state.sum_target_kmers_on_path = current_path_in_beam.sum_target_kmers_on_path + getUnitigTargetColorKmerCountCB(succ_explore, target_color_id);
                next_state.count_unitigs_on_path_metric = current_path_in_beam.count_unitigs_on_path_metric + 1;

                size_t u_seq_len = succ_explore.size;
                size_t overlap = (k_val > 0 ? k_val - 1 : 0);
                next_state.total_bp_length_on_path = current_path_in_beam.total_bp_length_on_path;
                if (u_seq_len > 0) {
                     next_state.total_bp_length_on_path += (u_seq_len > overlap ? u_seq_len - overlap : u_seq_len);
                }

                next_state.kmer_density_variance_acc = current_path_in_beam.kmer_density_variance_acc; // Copy accumulator
                next_state.kmer_density_variance_acc.add(getUnitigAvgTargetKmerDensityCB(succ_explore, target_color_id, k_val));

                next_state.prev_unitig_was_high_coverage = current_ucm_is_hc;
                next_state.high_coverage_unitigs_traversed = current_path_in_beam.high_coverage_unitigs_traversed;
                if(high_coverage_candidates_canonical.count(succ_explore_id_canonical) && high_coverage_candidates_canonical.at(succ_explore_id_canonical)){
                    next_state.high_coverage_unitigs_traversed++;
                }
                next_state.calculate_beam_heuristic_score(high_coverage_candidates_canonical);

                ucm_cache_for_this_bfs[next_state.current_id_strand] = succ_explore;
                bfs_parent_tracker[next_state.current_id_strand] = current_path_in_beam.current_id_strand;
                visited_in_this_beam_search_strands.insert(next_state.current_id_strand);
                next_beam_candidates.push_back(next_state);
            } // End for successors

            if (!was_extended_in_iteration) { // Path terminated
                finalize_and_add_beam_path_for_cb(current_path_in_beam, k_val, target_color_id, ucm_cache_for_this_bfs, bfs_parent_tracker,
                                                  visited_globally_canonical, visited_in_this_beam_search_strands, high_coverage_candidates_canonical, completed_exploration_paths);
            }
        } // End for current_beam

        if (total_states_expanded_this_call >= CONTEXTUAL_BEAM_MAX_TOTAL_STATES && d_loop < CONTEXTUAL_BEAM_MAX_DEPTH -1 && enable_logging ) {
             logger << "        [ContextualBeam_BeamIter] Reached max total explored states (" << CONTEXTUAL_BEAM_MAX_TOTAL_STATES <<") during depth " << d_loop+1 << " expansion." << std::endl;
        }

        current_beam.assign(next_beam_candidates.begin(), next_beam_candidates.end());
        if (!current_beam.empty()) {
            std::sort(current_beam.rbegin(), current_beam.rend()); // Sort descending
            if (current_beam.size() > static_cast<size_t>(CONTEXTUAL_BEAM_WIDTH)) {
                current_beam.resize(CONTEXTUAL_BEAM_WIDTH); // Prune to beam width
            }
        }
    } // End for depth d_loop

    // Add any remaining paths in the beam (those that reached max depth) to completed explorations
    for (const auto& final_beam_state : current_beam) {
        finalize_and_add_beam_path_for_cb(final_beam_state, k_val, target_color_id, ucm_cache_for_this_bfs, bfs_parent_tracker,
                                          visited_globally_canonical, visited_in_this_beam_search_strands, high_coverage_candidates_canonical, completed_exploration_paths);
    }

    if (completed_exploration_paths.empty()) {
         if (enable_logging) logger << "      [ContextualBeam_Explore] No valid exploration paths found after Beam Search." << std::endl;
         return ContextualBeam_FinalPath(); // Return empty path
    }

    // Select the best path from all completed explorations using the final scoring metric
    auto best_exploration_it = std::max_element(completed_exploration_paths.begin(), completed_exploration_paths.end());

    if (enable_logging) {
        logger << "      [ContextualBeam_Explore] Evaluation: Considered " << completed_exploration_paths.size() << " completed exploration paths." << std::endl;
        if (best_exploration_it != completed_exploration_paths.end() && best_exploration_it->depth_unitigs > 0) {
             logger << "      [ContextualBeam_Explore] Chosen best explored path (ending with "
                   << (best_exploration_it->last_unitig.isEmpty ? "N/A" : best_exploration_it->last_unitig.getUnitigHead().rep().toString())
                   << (best_exploration_it->last_unitig.isEmpty ? "" : (best_exploration_it->last_unitig.strand ? "+" : "-"))
                   << "): FinalScore=" << std::fixed << std::setprecision(2) << best_exploration_it->calculate_final_score()
                   << ", AvgKmers=" << best_exploration_it->avg_target_kmers_per_unitig
                   << ", BP_Len=" << best_exploration_it->total_bp_length
                   << ", CovVar=" << std::fixed << std::setprecision(4) << best_exploration_it->coverage_variance
                   << ", ExitSucc=" << best_exploration_it->num_exit_successors
                   << ", HCInPath=" << best_exploration_it->high_coverage_unitigs_in_path
                   << ", StartsHC=" << best_exploration_it->starts_with_high_cov_repeat
                   << ", EndsHC=" << best_exploration_it->ends_with_high_cov_repeat
                   << ")" << std::endl;
            return *best_exploration_it;
        }
        logger << "      [ContextualBeam_Explore] No best path could be determined from completed explorations." << std::endl;
    }
    return (best_exploration_it != completed_exploration_paths.end() && best_exploration_it->depth_unitigs > 0) ? *best_exploration_it : ContextualBeam_FinalPath();
}

} // End anonymous namespace

namespace assemblypipeline {

// Main function for the "ContextualBeamAssembler" strategy.
std::vector<DetailedContig> generateContigsContextualBeam(
    MyGraph& graph,
    size_t color_id,
    size_t k, // k-mer size
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    // This assembler, "ContextualBeamAssembler", utilizes a beam search algorithm
    // to traverse the de Bruijn graph and construct contigs. The beam search maintains
    // a set of the most promising paths at each step, guided by a heuristic score
    // that considers contextual information such as k-mer coverage of the target color,
    // path length, coverage variance, and the presence of high-coverage unitigs.
    // When a path terminates or a branch is resolved by the beam search, the resulting
    // segment contributes to a `DetailedContig`. The process iterates through potential
    // starting unitigs to identify multiple contigs for the target color.

    if (enable_logging) {
        logger << "[ContextualBeamAssembler] Strategy: " << strategy_name
               << ", Color: " << color_id << ", k: " << k << std::endl;
        logger << "  Beam Search Params: MaxDepth=" << CONTEXTUAL_BEAM_MAX_DEPTH << ", BeamWidth=" << CONTEXTUAL_BEAM_WIDTH
               << ", MaxTotalStates=" << CONTEXTUAL_BEAM_MAX_TOTAL_STATES << std::endl;
    }

    // Pre-analysis for high-coverage candidates
    std::unordered_map<std::string, size_t> unitig_target_kmer_counts;
    std::vector<size_t> all_target_kmer_counts_for_stats;
    for(const auto& ucm : graph) {
        if(unitigHasTargetColorCB(ucm, color_id)){
            size_t count = getUnitigTargetColorKmerCountCB(ucm, color_id);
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
                 if (static_cast<double>(it->second) > CONTEXTUAL_BEAM_HIGH_COVERAGE_FACTOR * overall_avg_target_kmer_count) {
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
        if (unitigHasTargetColorCB(ucm, color_id)) {
            all_initial_starts.push_back(ucm);
        }
    }
    // Optional: Sort all_initial_starts, e.g., by unitigs with fewer incoming edges or higher coverage.
    if (enable_logging) logger << "Found " << all_initial_starts.size() << " potential starting unitigs." << std::endl;

    for (const auto& start_node : all_initial_starts) {
        if (visited_unitigs_globally_canonical.count(start_node.getUnitigHead().rep().toString())) {
            continue; // Already processed as part of another contig
        }

        if (enable_logging) logger << "  Starting new component/contig search from: "
                                   << start_node.getUnitigHead().rep().toString() << (start_node.strand ? "+" : "-") << std::endl;

        std::string current_component_sequence;
        std::vector<MyConstUnitigMap> current_component_unitigs;
        std::unordered_set<std::string> visited_in_current_component_path_strands;
        double sum_target_kmers_for_comp = 0.0;
        size_t unitig_count_for_comp_metric = 0;

        MyConstUnitigMap current_main_ucm = start_node;
        int path_steps_safety = 0; // Safety break for very complex components

        while (path_steps_safety++ < CONTEXTUAL_BEAM_MAX_TOTAL_STATES * 2) { // Heuristic safety limit
            std::string ucm_id_canonical = current_main_ucm.getUnitigHead().rep().toString();
            std::string ucm_id_strand = ucm_id_canonical + (current_main_ucm.strand ? "+" : "-");

            if (current_main_ucm.isEmpty) {
                 if (enable_logging) logger << "    Path broken: current unitig " << ucm_id_strand << " is empty." << std::endl;
                 break;
            }
            if ((!current_component_sequence.empty() && visited_unitigs_globally_canonical.count(ucm_id_canonical)) ||
                visited_in_current_component_path_strands.count(ucm_id_strand)) {
                // Logging for path break reason
                break;
            }

            std::string u_seq = current_main_ucm.mappedSequenceToString();
            if (u_seq.empty() && !current_main_ucm.isEmpty) {
                 // Allow starting with an empty unitig only if it's the very first step and no sequence yet
                if (current_component_sequence.empty() && current_component_unitigs.empty()) {
                     if (enable_logging) logger << "    Warning: Initial unitig " << ucm_id_strand << " has empty sequence. Proceeding to check successors." << std::endl;
                } else {
                    if (enable_logging) logger << "    Warning: Unitig " << ucm_id_strand << " has empty mapped sequence. Ending path for this component." << std::endl;
                    break;
                }
            }

            // Append sequence and unitig info
            if (!u_seq.empty() || current_component_unitigs.empty()) { // Append if sequence is not empty OR it's the first unitig
                if (current_component_sequence.empty()) {
                    current_component_sequence = u_seq;
                } else {
                    if (k > 0 && u_seq.length() >= (k - 1)) {
                        current_component_sequence += u_seq.substr(k - 1);
                    } else if (u_seq.length() > 0) {
                        current_component_sequence += u_seq;
                    }
                    // If u_seq is empty here, it means it was not the first unitig and had an empty sequence; path should break.
                }
            }

            current_component_unitigs.push_back(current_main_ucm);
            visited_in_current_component_path_strands.insert(ucm_id_strand);
            // Global visit marking is deferred until contig finalization

            sum_target_kmers_for_comp += getUnitigTargetColorKmerCountCB(current_main_ucm, color_id);
            unitig_count_for_comp_metric++;

            // Find valid successors
            std::vector<MyConstUnitigMap> valid_successors;
            for (const auto& succ : current_main_ucm.getSuccessors()) {
                if (succ.isEmpty) continue;
                std::string succ_can_id = succ.getUnitigHead().rep().toString();
                std::string succ_str_id = succ_can_id + (succ.strand ? "+" : "-");
                if (visited_unitigs_globally_canonical.count(succ_can_id) ||
                    visited_in_current_component_path_strands.count(succ_str_id) ||
                    !unitigHasTargetColorCB(succ, color_id) ) {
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
                // Prevent trivial merge if the single successor is already part of a different finalized component
                if (visited_unitigs_globally_canonical.count(next_ucm_canon_id) &&
                    !visited_in_current_component_path_strands.count(next_ucm_canon_id + (next_ucm.strand ? "+" : "-"))) {
                     if (enable_logging) logger << "    Path ended: Single successor " << next_ucm_canon_id << (next_ucm.strand ? "+" : "-")
                            << " is globally visited. Preventing merge." << std::endl;
                     break;
                }
                current_main_ucm = next_ucm;
            } else { // Branch: Use Beam Search
                if (enable_logging) logger << "    Branch at " << ucm_id_strand << " (" << valid_successors.size() << " choices). Invoking Beam Search..." << std::endl;

                ContextualBeam_FinalPath best_segment_from_beam = explore_paths_with_beam_search_cb(
                    valid_successors, color_id, k,
                    visited_unitigs_globally_canonical,
                    high_coverage_candidates_canonical,
                    logger, enable_logging
                );

                if (best_segment_from_beam.unitigs_in_path.empty() || best_segment_from_beam.total_bp_length == 0) {
                    if (enable_logging) logger << "    Beam Search from " << ucm_id_strand << " failed or yielded empty segment. Ending path." << std::endl;
                    break;
                }

                if (enable_logging) logger << "    Beam Search resolved branch. Chosen segment: " << best_segment_from_beam.unitigs_in_path.size() << " unitigs, "
                                           << best_segment_from_beam.total_bp_length << "bp." << std::endl;

                // Append the chosen segment's sequence
                // The assembled_sequence in best_segment_from_beam starts with its first unitig.
                // Overlap with current_main_ucm needs to be handled.
                if (!best_segment_from_beam.assembled_sequence.empty()){
                    size_t overlap = (k > 0 ? k - 1 : 0);
                    // If current_component_sequence is empty (e.g. start_node had empty seq but valid successors for beam)
                    if (current_component_sequence.empty() && current_component_unitigs.size() == 1 && current_component_unitigs[0] == start_node && start_node.mappedSequenceToString().empty()){
                        current_component_sequence = best_segment_from_beam.assembled_sequence;
                    } else if (best_segment_from_beam.assembled_sequence.length() > overlap) {
                         current_component_sequence += best_segment_from_beam.assembled_sequence.substr(overlap);
                    } else if (best_segment_from_beam.assembled_sequence.length() > 0) {
                        current_component_sequence += best_segment_from_beam.assembled_sequence;
                    }
                }

                for (const auto& ucm_in_segment : best_segment_from_beam.unitigs_in_path) {
                    current_component_unitigs.push_back(ucm_in_segment);
                    visited_in_current_component_path_strands.insert(ucm_in_segment.getUnitigHead().rep().toString() + (ucm_in_segment.strand ? "+" : "-"));
                    sum_target_kmers_for_comp += getUnitigTargetColorKmerCountCB(ucm_in_segment, color_id);
                    unitig_count_for_comp_metric++;
                }
                current_main_ucm = best_segment_from_beam.last_unitig;
            }
        } // End while for current component path

        if (path_steps_safety >= CONTEXTUAL_BEAM_MAX_TOTAL_STATES * 2 && enable_logging) {
            logger << "    Warning: Component construction for start " << start_node.getUnitigHead().rep().toString()
                   << " reached safety step limit." << std::endl;
        }

        if (!current_component_sequence.empty() && !current_component_unitigs.empty()) {
            contig_id_counter++;
            std::string contig_name = strategy_name + "_Contig" + std::to_string(contig_id_counter) +
                                      "_c" + std::to_string(color_id) + "_k" + std::to_string(k);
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
    struct ContextualBeamAssemblerRegistration {
        ContextualBeamAssemblerRegistration() {
            StrategyRegistry::register_assembler("beam_context", generateContigsContextualBeam);
        }
    };
    static ContextualBeamAssemblerRegistration contextual_beam_registration_instance;
}

} // namespace assemblypipeline