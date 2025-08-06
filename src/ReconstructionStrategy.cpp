#include "ReconstructionStrategy.hpp"
#include <stdexcept>

// This file implements the StrategyRegistry, which acts as a central
// repository for different genome assembly and scaffolding algorithms.
// It allows for registering new strategies at runtime by associating a
// string key with a function pointer. This decouples the core pipeline
// from the concrete algorithm implementations, making it easy to extend.

namespace assemblypipeline {

// --- Internal helpers to manage the static registry maps ---
namespace {
    // Provides a single, static instance of the assembler map.
    auto& internal_assembler_map() {
        static std::map<std::string, AssemblerFunction> assembler_map;
        return assembler_map;
    }

    // Provides a single, static instance of the scaffolder map.
    auto& internal_scaffolder_map() {
        static std::map<std::string, ScaffoldingFunction> scaffolder_map;
        return scaffolder_map;
    }
}

// --- Assembler Strategy Management ---

void StrategyRegistry::register_assembler(const std::string& name, AssemblerFunction func) {
    internal_assembler_map()[name] = func;
}

AssemblerFunction StrategyRegistry::get_assembler(const std::string& name) {
    try {
        return internal_assembler_map().at(name);
    } catch (const std::out_of_range&) {
        throw std::runtime_error("Unknown assembler strategy: " + name);
    }
}

std::vector<std::string> StrategyRegistry::available_assemblers() {
    std::vector<std::string> names;
    names.reserve(internal_assembler_map().size());
    for (const auto& [name, func] : internal_assembler_map()) {
        names.push_back(name);
    }
    return names;
}

// --- Scaffolder Strategy Management ---

void StrategyRegistry::register_scaffolder(const std::string& name, ScaffoldingFunction func) {
    internal_scaffolder_map()[name] = func;
}

ScaffoldingFunction StrategyRegistry::get_scaffolder(const std::string& name) {
    try {
        return internal_scaffolder_map().at(name);
    } catch (const std::out_of_range&) {
        throw std::runtime_error("Unknown scaffolder strategy: " + name);
    }
}

std::vector<std::string> StrategyRegistry::available_scaffolders() {
    std::vector<std::string> names;
    names.reserve(internal_scaffolder_map().size());
    for (const auto& [name, func] : internal_scaffolder_map()) {
        names.push_back(name);
    }
    return names;
}

// --- Direct Registry Access (for advanced use) ---

std::map<std::string, AssemblerFunction>& StrategyRegistry::assembler_registry() {
    return internal_assembler_map();
}

std::map<std::string, ScaffoldingFunction>& StrategyRegistry::scaffolder_registry() {
    return internal_scaffolder_map();
}

} // namespace assemblypipeline