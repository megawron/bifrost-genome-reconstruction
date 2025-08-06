#include "TemplateAssembler.hpp"

// Add any other headers you need for your implementation
#include <iostream>

// Namespaces for the types we use
using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

namespace { // Start of anonymous namespace for internal implementation details

// The implementation function that does the actual work.
// It is called by the public-facing wrapper function.
std::vector<DetailedContig> generateContigsTemplateImpl(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    if (enable_logging) {
        logger << "Executing template assembler strategy for color " << color_id << std::endl;
    }

    std::vector<DetailedContig> generated_contigs;
    // YOUR ASSEMBLER ALGORITHM GOES HERE

    // When Using Custom Data (TraversalState)
    // Mark unitigs as visited (`ucm.getData()->getData(ucm)->set_visited()`) to avoid using them again.

    // Then create a `DetailedContig` object and add it to the `generated_contigs` vector.
    // Example: Create a single, simple contig for demonstration purposes
    if (enable_logging) {
        logger << "Template assembler created an example contig." << std::endl;
    }
    std::string template_sequence = "ACGT";
    std::vector<MyConstUnitigMap> template_unitigs; // You would normally add the real unitigs here
    
    DetailedContig template_contig(
        1, // Contig ID
        strategy_name + "_Contig1", // Name
        template_sequence, // Sequence
        template_unitigs, // Path of unitigs
        100.0 // Average k-mer coverage
    );
    generated_contigs.push_back(template_contig);


    if (enable_logging) {
        logger << "Template assembler finished. Generated " << generated_contigs.size() << " contigs." << std::endl;
    }

    return generated_contigs;
}

} // End of anonymous namespace

namespace assemblypipeline {

// This is the public-facing wrapper function declared in the header file.
std::vector<DetailedContig> generateContigsTemplate(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name
) {
    // STEP 1: Reset the state of the entire graph.
    // This is critical for the pipeline to work correctly when running multiple assemblers.
    for (auto& ucm : graph) {
        ucm.getData()->getData(ucm)->reset();
    }

    // STEP 2: Call the actual implementation.
    return generateContigsTemplateImpl(graph, color_id, k, enable_logging, logger, strategy_name);
}

namespace { // Anonymous namespace for the registration logic

// This struct ensures that the strategy registers itself when the program starts.
struct TemplateAssemblerRegistration {
    TemplateAssemblerRegistration() {
        // REGISTRATION: Give the strategy a name ("template") and link it
        // to the public-facing wrapper function.
        StrategyRegistry::register_assembler("template", generateContigsTemplate);
    }
};

// This static instance ensures the constructor above is called.
static TemplateAssemblerRegistration template_registration_instance;

} // End of registration's anonymous namespace

} // namespace assemblypipeline

// For Last the assembler need to be added to the CMakeLists.txt