#ifndef ADAPTIVE_LOOKAHEAD_BEAM_ASSEMBLER_HPP
#define ADAPTIVE_LOOKAHEAD_BEAM_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"     // For DetailedContig, MyGraph, MyConstUnitigMap
#include "ReconstructionStrategy.hpp" // For StrategyRegistry and AssemblerFunction type

namespace assemblypipeline {

/**
 * @brief Generates contigs using a beam search with adaptive parameters and lookahead scoring.
 *
 * This assembler employs a beam search where key parameters like beam width and
 * exploration depth are adapted based on the k-mer size of the input graph.
 * The heuristic score for paths within the beam incorporates a lookahead mechanism
 * to evaluate the quality of potential next steps. Contextual information such as
 * k-mer coverage, path length, coverage variance, and high-coverage unitigs
 * also influence the scoring. Paths chosen at branches or complete paths are
 * output as DetailedContig objects.
 *
 * @param graph The input colored compacted de Bruijn graph.
 * @param color_id The target color ID for reconstruction.
 * @param k The k-mer size used in graph construction.
 * @param enable_logging If true, detailed logs are written to the logger.
 * @param logger An output stream for logging.
 * @param strategy_name The name of this assembler strategy.
 * @return A vector of DetailedContig objects.
 */
std::vector<DetailedContig> generateContigsAdaptiveLookaheadBeam(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // ADAPTIVE_LOOKAHEAD_BEAM_ASSEMBLER_HPP