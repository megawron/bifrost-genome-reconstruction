#ifndef EXPLORING_ASSEMBLER_HPP
#define EXPLORING_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"     // For DetailedContig, MyGraph, MyConstUnitigMap
#include "ReconstructionStrategy.hpp" // For StrategyRegistry and AssemblerFunction type

namespace assemblypipeline {

/**
 * @brief Generates contigs using a foundational exploration strategy at branches.
 *
 * This assembler resolves paths in the de Bruijn graph. When branches are
 * encountered, it employs an exploration mechanism (explore_and_evaluate_paths_for_exploring)
 * to score and select the most promising path segment. Each resolved path or component
 * originating from an unvisited starting unitig is output as a DetailedContig.
 * This serves as a fundamental version of exploration-based assembly.
 *
 * @param graph The input colored compacted de Bruijn graph.
 * @param color_id The target color ID for reconstruction.
 * @param k The k-mer size used in graph construction.
 * @param enable_logging If true, detailed logs are written to the logger.
 * @param logger An output stream for logging.
 * @param strategy_name The name of this assembler strategy, used for naming output contigs.
 * @return A vector of DetailedContig objects representing the assembled contigs.
 */
std::vector<DetailedContig> generateContigsExploring(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // EXPLORING_ASSEMBLER_HPP