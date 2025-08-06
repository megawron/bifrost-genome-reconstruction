// --- SimpleConcatScaffolder ---
// A basic scaffolding strategy.
// This scaffolder implements a straightforward approach to creating a scaffold.
// It sorts the provided contigs by their unique ID to ensure a deterministic
// order and then concatenates them into a single sequence, separated by a
// standard gap of 500 'N' characters.

#include "SimpleConcatScaffolder.hpp"

#include <vector>
#include <string>
#include <algorithm> // For std::sort
#include <iostream>  // For std::ostream (used by the logger)

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

namespace { // Anonymous namespace to keep implementation details private to this file.

// The core logic of the scaffolder.
std::string scaffoldSimpleConcatImpl(
    std::vector<DetailedContig>& contigs,
    bool enable_logging,
    std::ostream& logger,
    const std::string& scaffolder_name,
    const std::string& assembler_name)
{
    if (enable_logging) {
        logger << "Strategy Execution: " << scaffolder_name
               << " (after Assembler: " << assembler_name << ")" << std::endl;
        logger << "Starting simple concatenation of " << contigs.size() << " contigs." << std::endl;
    }

    if (contigs.empty()) {
        if (enable_logging) {
            logger << "No contigs to scaffold. Returning empty sequence." << std::endl;
        }
        return "";
    }

    // To ensure the output is always the same for the same input contigs,
    // we sort them by their ID before joining. This provides stable, repeatable results.
    std::sort(contigs.begin(), contigs.end(), [](const DetailedContig& a, const DetailedContig& b) {
        return a.id < b.id;
    });

    std::string final_sequence;
    const std::string gap(500, 'N'); // Define the standard gap between contigs.

    for (size_t i = 0; i < contigs.size(); ++i) {
        if (i > 0) {
            final_sequence += gap;
        }
        final_sequence += contigs[i].sequence;
    }

    if (enable_logging) {
        logger << "Finished simple concatenation. Final sequence length: " << final_sequence.length() << std::endl;
    }
    return final_sequence;
}

} // End of anonymous namespace

namespace assemblypipeline {

// This is the public interface function that gets registered with the strategy registry.
std::string scaffoldSimpleConcat(
    const MyGraph& graph,
    size_t color_id,
    size_t k,
    std::vector<DetailedContig>& contigs,
    bool enable_logging,
    std::ostream& logger,
    const std::string& assembler_name,
    const std::string& scaffolder_name)
{
    // This simple scaffolder does not use the graph, color, or k-mer size.
    // These parameters exist for compatibility with more advanced scaffolding strategies.
    // Casting them to void prevents "unused parameter" compiler warnings.
    (void)graph;
    (void)color_id;
    (void)k;

    return scaffoldSimpleConcatImpl(contigs, enable_logging, logger, scaffolder_name, assembler_name);
}

namespace {
    // This struct uses its constructor to register the scaffolding function
    // with the global strategy registry when the program starts.
    struct SimpleConcatScaffolderRegistration {
        SimpleConcatScaffolderRegistration() {
            StrategyRegistry::register_scaffolder("simple_concat", scaffoldSimpleConcat);
        }
    };

    // The static instance ensures the constructor is called automatically, registering the strategy.
    static SimpleConcatScaffolderRegistration simple_concat_scaffolder_registration_instance;
}

} // namespace assemblypipeline