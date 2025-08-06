#include "TemplateScaffolder.hpp"

#include <vector>
#include <string>
#include <algorithm>
#include <iostream>

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

namespace { // Anonymous namespace for private implementation details

// The core logic of the scaffolder.
std::string scaffoldTemplateImpl(
    std::vector<DetailedContig>& contigs,
    bool enable_logging,
    std::ostream& logger)
{
    if (enable_logging) {
        logger << "Executing template scaffolder with " << contigs.size() << " contigs." << std::endl;
    }

    if (contigs.empty()) {
        return ""; // Return empty if there's nothing to scaffold.
    }

    // YOUR SCAFFOLDING ALGORITHM GOES HERE

    // This template demonstrates the simplest possible action:
    // returning the sequence of the very first contig.
    std::string final_sequence = contigs[0].sequence;

    if (enable_logging) {
        logger << "Template scaffolder finished. Final sequence length: " << final_sequence.length() << std::endl;
    }

    return final_sequence;
}

} // End of anonymous namespace

namespace assemblypipeline {

// This is the public interface function registered with the strategy registry.
std::string scaffoldTemplate(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    std::vector<DetailedContig>& contigs,
    bool enable_logging,
    std::ostream& logger,
    const std::string& assembler_name,
    const std::string& scaffolder_name
) {
    // This template scaffolder does not use the graph, color, or k-mer size.
    // They exist for compatibility with advanced strategies that might need them.
    // Casting to void prevents "unused parameter" compiler warnings.
    (void)graph;
    (void)color_id;
    (void)k;

    return scaffoldTemplateImpl(contigs, enable_logging, logger);
}

namespace {
    // This struct registers the scaffolding function with the global
    // strategy registry when the program starts.
    struct TemplateScaffolderRegistration {
        TemplateScaffolderRegistration() {
            StrategyRegistry::register_scaffolder("template", scaffoldTemplate);
        }
    };

    // This static instance ensures the constructor is called automatically.
    static TemplateScaffolderRegistration template_scaffolder_registration_instance;
}

} // namespace assemblypipeline

// For Last the assembler need to be added to the CMakeLists.txt

