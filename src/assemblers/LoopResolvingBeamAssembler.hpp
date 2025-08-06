#ifndef LOOP_RESOLVING_BEAM_ASSEMBLER_HPP
#define LOOP_RESOLVING_BEAM_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"     // For DetailedContig, MyGraph, MyConstUnitigMap
#include "ReconstructionStrategy.hpp" // For StrategyRegistry and AssemblerFunction type

namespace assemblypipeline {

/**
 * @brief Generates contigs using a beam search algorithm with explicit loop resolution.
 *
 * This assembler enhances the beam search approach by incorporating mechanisms
 * to detect and "unroll" simple loops in the graph based on k-mer coverage heuristics.
 * It maintains a beam of promising paths, evaluates them contextually (considering
 * coverage, length, variance, high-coverage regions), and attempts to resolve
 * short tandem repeats by estimating copy numbers. Paths chosen at branches or
 * complete paths from initial starting points, potentially with unrolled loops,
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
std::vector<DetailedContig> generateContigsLoopResolvingBeam(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // LOOP_RESOLVING_BEAM_ASSEMBLER_HPP