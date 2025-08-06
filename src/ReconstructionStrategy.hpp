#ifndef RECONSTRUCTION_STRATEGY_HPP
#define RECONSTRUCTION_STRATEGY_HPP

#include <functional>
#include <map>
#include <string>
#include <vector>
#include <ostream>
#include "ReconstructionCommon.hpp"

namespace assemblypipeline {

using DetailedContig = assemblycomponent::DetailedContig;

// Function type for Assemblers
using AssemblerFunction = std::function<std::vector<DetailedContig>(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    bool enable_logging,
    std::ostream& logger,
    const std::string& strategy_name 
)>;

// Function type for Scaffolders
using ScaffoldingFunction = std::function<std::string(
    MyGraph& graph,
    size_t color_id,
    size_t k,
    std::vector<DetailedContig>& contigs,
    bool enable_logging,
    std::ostream& logger,
    const std::string& assembler_name, 
    const std::string& scaffolder_name 
)>;

class StrategyRegistry {
public:
    static void register_assembler(const std::string& name, AssemblerFunction func);
    static AssemblerFunction get_assembler(const std::string& name);
    static std::vector<std::string> available_assemblers();

    static void register_scaffolder(const std::string& name, ScaffoldingFunction func);
    static ScaffoldingFunction get_scaffolder(const std::string& name);
    static std::vector<std::string> available_scaffolders();
private:
    static std::map<std::string, AssemblerFunction>& assembler_registry();
    static std::map<std::string, ScaffoldingFunction>& scaffolder_registry();
};

} // namespace assemblypipeline

#endif // RECONSTRUCTION_STRATEGY_HPP