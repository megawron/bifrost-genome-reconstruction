#ifndef TEMPLATE_ASSEMBLER_HPP
#define TEMPLATE_ASSEMBLER_HPP

#include <vector>
#include <string>
#include <ostream>
#include "ReconstructionCommon.hpp"      // Provides DetailedContig and MyGraph
#include "ReconstructionStrategy.hpp"  // Required for the registration mechanism

namespace assemblypipeline {

/**
 * @brief Generates contigs using a template strategy.
 *
 * This function serves as a template for new assembler algorithms.
 * It must accept the graph as a non-const reference because the assembler
 * needs to modify the state of unitigs during traversal.
 *
 * @param graph The de Bruijn graph.
 * @param color_id The ID of the target color (genome).
 * @param k The k-mer size used to build the graph.
 * @param enable_logging A flag to enable detailed log output.
 * @param logger The output stream for log messages.
 * @param strategy_name The name of the strategy, used for naming contigs.
 * @return A vector of the generated DetailedContig objects.
 */

std::vector<DetailedContig> generateContigsTemplate(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // TEMPLATE_ASSEMBLER_HPP