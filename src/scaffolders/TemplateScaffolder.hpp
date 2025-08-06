#ifndef TEMPLATE_SCAFFOLDER_HPP
#define TEMPLATE_SCAFFOLDER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"
#include "ReconstructionStrategy.hpp"

namespace assemblypipeline {

/**
 * @brief Creates a scaffold using a template strategy.
 *
 * This function serves as a template for new scaffolding algorithms.
 * It must match the ScaffoldingFunction signature defined in the strategy registry.
 *
 * @param graph The de Bruijn graph. Can be used for more advanced strategies.
 * @param color_id The ID of the target color (genome).
 * @param k The k-mer size of the graph.
 * @param contigs The vector of contigs produced by the assembler (will be modified).
 * @param enable_logging A flag to enable detailed log output.
 * @param logger The output stream for log messages.
 * @param assembler_name The name of the assembler that produced the contigs.
 * @param scaffolder_name The name of this scaffolder strategy.
 * @return A string containing the final, scaffolded sequence.
 */
std::string scaffoldTemplate(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    std::vector<DetailedContig>& contigs,
    bool enable_logging,
    std::ostream& logger,
    const std::string& assembler_name,
    const std::string& scaffolder_name
);

} // namespace assemblypipeline

#endif // TEMPLATE_SCAFFOLDER_HPP