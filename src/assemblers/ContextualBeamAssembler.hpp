#ifndef CONTEXTUAL_BEAM_ASSEMBLER_HPP
#define CONTEXTUAL_BEAM_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"     // For DetailedContig, MyGraph, MyConstUnitigMap
#include "ReconstructionStrategy.hpp" // For StrategyRegistry and AssemblerFunction type

namespace assemblypipeline {

/**
 * @brief Generates contigs using a beam search algorithm with contextual scoring.
 *
 * This assembler employs a beam search to navigate the de Bruijn graph.
 * At each step, a limited number of most promising paths (the "beam") are extended.
 * Path evaluation uses contextual information, including k-mer coverage, path length,
 * and coverage variance. High-coverage regions are identified and influence scoring.
 * Paths chosen at branches by the beam search or complete paths from initial unitigs
 * are output as DetailedContig objects.
 *
 * @param graph The input colored compacted de Bruijn graph.
 * @param color_id The target color ID for reconstruction.
 * @param k The k-mer size used in graph construction.
 * @param enable_logging If true, detailed logs are written to the logger.
 * @param logger An output stream for logging.
 * @param strategy_name The name of this assembler strategy.
 * @return A vector of DetailedContig objects.
 */
std::vector<DetailedContig> generateContigsContextualBeam(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // CONTEXTUAL_BEAM_ASSEMBLER_HPP