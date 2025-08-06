// --- SimpleConcatScaffolder ---
// A basic scaffolding strategy.
// This scaffolder implements a straightforward approach to creating a scaffold.
// It sorts the provided contigs by their unique ID to ensure a deterministic
// order and then concatenates them into a single sequence, separated by a
// standard gap of 500 'N' characters.

#ifndef SIMPLE_CONCAT_SCAFFOLDER_HPP
#define SIMPLE_CONCAT_SCAFFOLDER_HPP

#include <string>
#include <vector>
#include <ostream> 
#include "ReconstructionCommon.hpp"
#include "ReconstructionStrategy.hpp"

namespace assemblypipeline {


std::string scaffoldSimpleConcat(
    const MyGraph& graph, 
    size_t color_id,    
    size_t k,        
    std::vector<DetailedContig>& contigs,
    bool enable_logging,
    std::ostream& logger,
    const std::string& assembler_name, 
    const std::string& scaffolder_name
);

} // namespace assemblypipeline

#endif // SIMPLE_CONCAT_SCAFFOLDER_HPP