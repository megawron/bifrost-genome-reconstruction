#ifndef EXPLORING_HC_ASSEMBLER_HPP
#define EXPLORING_HC_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"     // For DetailedContig, MyGraph, MyConstUnitigMap
#include "ReconstructionStrategy.hpp" // For StrategyRegistry and AssemblerFunction type

namespace assemblypipeline {

/**
 * @brief Generates contigs using an advanced exploration strategy with high-coverage awareness.
 *
 * This assembler extends the basic exploration approach by specifically identifying
 * and considering high-coverage unitigs during path evaluation. It employs more
 * sophisticated heuristics, including k-mer density variance and refined scoring
 * for path segments chosen during exploration at branch points. Each resolved
 * component, with consideration for high-coverage regions, is output as a DetailedContig.
 *
 * @param graph The input colored compacted de Bruijn graph.
 * @param color_id The target color ID for reconstruction.
 * @param k The k-mer size used in graph construction.
 * @param enable_logging If true, detailed logs are written to the logger.
 * @param logger An output stream for logging.
 * @param strategy_name The name of this assembler strategy.
 * @return A vector of DetailedContig objects.
 */
std::vector<DetailedContig> generateContigsExploringHC(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // EXPLORING_HC_ASSEMBLER_HPP