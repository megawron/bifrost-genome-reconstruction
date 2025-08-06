#ifndef GUIDED_LINEAR_ASSEMBLER_HPP
#define GUIDED_LINEAR_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"     // For DetailedContig, MyGraph, MyConstUnitigMap
#include "ReconstructionStrategy.hpp" // For StrategyRegistry and AssemblerFunction type

namespace assemblypipeline {

/**
 * @brief Generates contigs by forming guided linear chains of unitigs.
 *
 * This assembler identifies starting unitigs with the target color and extends them
 * linearly. At each step, if multiple successors are available, it chooses the
 * 'best' one based on target color k-mer count and downstream ambiguity (preferring
 * successors with fewer of their own successors). It also employs a heuristic to stop
 * extension at ambiguous branches with low coverage. Generated chains are then filtered
 * based on minimum length and minimum average target k-mer count per unitig before
 * being output as DetailedContig objects. This strategy aims for higher quality
 * linear contigs compared to a basic linear assembler.
 *
 * @param graph The input colored compacted de Bruijn graph.
 * @param color_id The target color ID for reconstruction.
 * @param k The k-mer size used in graph construction.
 * @param enable_logging If true, detailed logs are written to the logger.
 * @param logger An output stream for logging.
 * @param strategy_name The name of this assembler strategy.
 * @return A vector of DetailedContig objects.
 */
std::vector<DetailedContig> generateContigsGuidedLinear(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // GUIDED_LINEAR_ASSEMBLER_HPP