#ifndef BASIC_ASSEMBLER_HPP
#define BASIC_ASSEMBLER_HPP

#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"
#include "ReconstructionStrategy.hpp"

namespace assemblypipeline {

/*
 * This function implements a basic contig generation algorithm. It iterates through
 * unitigs in the provided graph (`MyGraph`) that possess a specified `color_id`.
 * Starting from such unitigs, it extends paths (contigs) as long as an unambiguous
 * path with the target `color_id` exists.
 *
 * A path is extended only if the current unitig has exactly one valid successor
 *
 * The generated contigs are returned as a vector of `DetailedContig` objects,
 * each containing the sequence, constituent unitigs, and other relevant metadata.
 */
std::vector<DetailedContig> generateContigsBasic(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
);

} // namespace assemblypipeline

#endif // BASIC_ASSEMBLER_HPP