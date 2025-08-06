#ifndef BEST_SCORE_PATH_ASSEMBLER_HPP
#define BEST_SCORE_PATH_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"
#include "ReconstructionStrategy.hpp"

namespace assemblypipeline {

/**
 * @brief Generates contigs by greedily extending paths based on a scoring metric.
 *
 * This assembler iterates through potential starting unitigs that match the target color.
 * From each start, it greedily extends a path by selecting the successor unitig
 * that maximizes a scoring function. The scoring prioritizes:
 * 1. Highest k-mer coverage of the target color in the successor.
 * 2. (Tie-breaker) Highest total number of distinct colors in the successor.
 * 3. (Tie-breaker) Greater length (in base pairs) of the successor unitig.
 * 4. (Tie-breaker) Lexicographically smaller unitig ID of the successor.
 * Paths are extended until no valid, unvisited successor with the target color is found,
 * or a cycle is detected. Each such maximal path is output as a DetailedContig.
 *
 * @param graph The input colored compacted de Bruijn graph.
 * @param color_id The target color ID for reconstruction.
 * @param k The k-mer size used in graph construction.
 * @param enable_logging If true, detailed logs are written to the logger.
 * @param logger An output stream for logging.
 * @param strategy_name The name of this assembler strategy.
 * @return A vector of DetailedContig objects.
 */
std::vector<DetailedContig> generateContigsBestScorePath(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // BEST_SCORE_PATH_ASSEMBLER_HPP