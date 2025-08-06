#ifndef FORK_AWARE_ASSEMBLER_HPP
#define FORK_AWARE_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"
#include "ReconstructionStrategy.hpp"

namespace assemblypipeline {

// An assembler that prioritizes starting paths from forks in the graph.
std::vector<assemblycomponent::DetailedContig> generateContigsForkAware(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif