/*
 * =====================================================================================
 *
 * Filename:  main.cpp
 *
 * Description:  Main entry point for the assembly and scaffolding pipeline.
 * This program drives the reconstruction of genomes from a given
 * colored de Bruijn graph (Bifrost). It parses command-line arguments
 * to select assembler and scaffolder strategies, locate graph files,
 * identify target genomes (colors), and manage output paths.
 *
 * The core workflow is as follows:
 * 1. Parse user arguments for strategies, inputs, and outputs.
 * 2. Discover and validate all specified graph files.
 * 3. For each graph:
 * a. Load the Bifrost graph and its color data.
 * b. Identify which colors (genomes) match the user's query.
 * c. For each matched color and for each selected assembler:
 * i. Run the assembler to generate contigs.
 * ii. If contigs are generated, proceed to scaffolding.
 * d. For each selected scaffolder:
 * i. Run the scaffolder on the generated contigs.
 * ii. Write the final reconstructed sequence to a gzipped FASTA file.
 * e. Optionally, save intermediate contigs and metadata.
 *
 * =====================================================================================
 */

#include <iostream>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <thread>
#include <sstream>
#include <iomanip>
#include <getopt.h>
#include <zlib.h>

#include "bifrost/ColoredCDBG.hpp"
#include "ReconstructionStrategy.hpp"
#include "ReconstructionCommon.hpp"

// Use a shorter alias for the filesystem namespace
namespace fs = std::filesystem;

using namespace assemblypipeline;
using assemblycomponent::DetailedContig;

// Cleans a given string (typically a filename) to create a valid, clean basename for output files.
// It removes common genomic file extensions and path information.
std::string clean_color_name_for_filename(const std::string& original_name) {
    if (original_name.empty()) {
        return "unknown_empty_name";
    }

    // Extract the filename part from a potential full path
    std::string clean_stem = fs::path(original_name).filename().string();

    // List of extensions to be stripped from the name
    const std::vector<std::string> extensions_to_remove = {
        ".gz", ".fna", ".fasta", ".fa", ".fastq", ".fq", ".genome", "_genomic",
        ".assembly", ".seq", ".txt", ".contigs", ".scaffolds"
    };

    // Repeatedly strip extensions until none are found
    bool changed;
    do {
        changed = false;
        for (const auto& ext : extensions_to_remove) {
            // Case-insensitive check if the stem ends with the extension
            if (clean_stem.length() >= ext.length() &&
                strcasecmp(clean_stem.c_str() + clean_stem.length() - ext.length(), ext.c_str()) == 0)
            {
                clean_stem.erase(clean_stem.length() - ext.length());
                changed = true; // An extension was removed, so we might need another pass
                break;
            }
        }
    } while (changed);

    if (clean_stem.empty()) {
        static int unknown_counter = 0;
        return "unknown_cleaned_name_" + std::to_string(unknown_counter++);
    }

    return clean_stem;
}

// Prints the command-line usage instructions and available strategies.
void print_usage_main(const char* prog) {
    std::cerr << "Usage: " << prog
              << " --assembler <name|*> --scaffolder <name|*|none>"
              << " -g <graph_prefix_or_dir>... -q <query_name>... -o <output_dir>\n\n"
              << "Required arguments:\n"
              << "  --assembler <name|*>      : Assembler strategy. Use '*' for all.\n"
              << "  --scaffolder <name|*|none>: Scaffolding strategy. '*' for all, 'none' for raw contigs.\n"
              << "  -g, --graph <path>        : Path to graph file(s) or directory.\n"
              << "  -q, --query <name>        : Name of the genome/color to reconstruct.\n"
              << "  -o, --output <dir>        : Base directory for output.\n\n"
              << "Optional arguments:\n"
              << "  --output-contigs-dir <dir>: Directory for intermediate contigs. Overrides default.\n"
              << "  -l, --log                   : Enable detailed logging to files in a 'logs/' directory.\n"
              << "  -t, --threads <num>         : Number of threads for graph loading (default: auto).\n"
              << "  -h, --help                  : Print this help message.\n\n"
              << "Available Assemblers (--assembler):\n";
    for (const auto& s : StrategyRegistry::available_assemblers()) { std::cerr << "  " << s << "\n"; }
    std::cerr << "\nAvailable Scaffolders (--scaffolder):\n";
    for (const auto& s : StrategyRegistry::available_scaffolders()) { std::cerr << "  " << s << "\n"; }
    std::cerr << "  none (to skip scaffolding and output only contigs)\n" << std::endl;
}

// Writes the final reconstructed sequence to a gzipped FASTA file.
void writeReconstructed(
    const std::string& base_output_dir, const std::string& original_color_name, size_t k,
    const std::string& assembler_name, const std::string& scaffolder_name, const std::string& seq)
{
    std::string clean_color_name = clean_color_name_for_filename(original_color_name);
    fs::path output_path = fs::path(base_output_dir) / clean_color_name;
    fs::create_directories(output_path); // Ensure the target directory exists

    std::string filename_stem = clean_color_name + "_" + assembler_name + "_" + scaffolder_name + "_k" + std::to_string(k);
    fs::path full_filepath = output_path / (filename_stem + ".fasta.gz");

    std::cerr << "  [WRITE_FINAL] Writing to: " << full_filepath.string() << std::endl;
    if (seq.empty()) {
        std::cerr << "  [WRITE_FINAL] Warning: Sequence is empty for " << filename_stem << std::endl;
    }

    gzFile gz_out = gzopen(full_filepath.string().c_str(), "wb");
    if (!gz_out) {
        throw std::runtime_error("Failed to open gzip file: " + full_filepath.string());
    }

    // Write header
    std::string header = ">" + filename_stem + "\n";
    gzwrite(gz_out, header.c_str(), header.length());

    // Write sequence in lines of 80 characters
    for (size_t i = 0; i < seq.length(); i += 80) {
        std::string line = seq.substr(i, 80) + "\n";
        gzwrite(gz_out, line.c_str(), line.length());
    }

    gzclose(gz_out);
}

// Saves detailed contig information to a FASTA file and a TSV metadata file.
void saveDetailedContigs(
    const std::vector<DetailedContig>& contigs, const std::string& output_dir,
    const std::string& color_name, size_t k_val, const std::string& assembler_name, std::ostream& logger)
{
    if (contigs.empty()) {
        logger << "  [SAVE_CONTIGS] No contigs to save for " << color_name << std::endl;
        return;
    }

    fs::create_directories(output_dir);
    std::string base_filename = color_name + "_" + assembler_name + "_k" + std::to_string(k_val);

    // Setup file paths
    fs::path fasta_filepath = fs::path(output_dir) / (base_filename + "_contigs.fna");
    fs::path tsv_filepath = fs::path(output_dir) / (base_filename + "_contigs_metadata.tsv");

    // Write FASTA file
    std::ofstream fasta_out(fasta_filepath);
    if (!fasta_out) {
        logger << "  [SAVE_CONTIGS] ERROR: Could not open FASTA file: " << fasta_filepath << std::endl;
        return;
    }
    logger << "  [SAVE_CONTIGS] Writing FASTA to: " << fasta_filepath << std::endl;
    for (const auto& contig : contigs) {
        fasta_out << ">" << contig.name << " len=" << contig.total_bp_length
                  << " avg_kmers=" << std::fixed << std::setprecision(2) << contig.avg_target_color_kmers
                  << (contig.is_circular ? " circular=true" : "") << "\n";
        for (size_t i = 0; i < contig.sequence.length(); i += 80) {
            fasta_out << contig.sequence.substr(i, 80) << "\n";
        }
    }
    fasta_out.close();

    // Write TSV metadata file
    std::ofstream tsv_out(tsv_filepath);
    if (!tsv_out) {
        logger << "  [SAVE_CONTIGS] ERROR: Could not open TSV file: " << tsv_filepath << std::endl;
        return;
    }
    logger << "  [SAVE_CONTIGS] Writing TSV metadata to: " << tsv_filepath << std::endl;
    tsv_out << "ContigName\tLength\tAvgTargetKmers\tIsCircular\tNumUnitigs\tUnitigPath\n";
    for (const auto& contig : contigs) {
        tsv_out << contig.name << "\t" << contig.total_bp_length << "\t"
                << std::fixed << std::setprecision(3) << contig.avg_target_color_kmers << "\t"
                << (contig.is_circular ? "yes" : "no") << "\t" << contig.unitig_maps.size() << "\t";
        for (size_t i = 0; i < contig.unitig_maps.size(); ++i) {
            const auto& um = contig.unitig_maps[i];
            tsv_out << (um.isEmpty ? "EMPTY_UM" : (um.getUnitigHead().rep().toString() + (um.strand ? "+" : "-")));
            if (i < contig.unitig_maps.size() - 1) tsv_out << ",";
        }
        tsv_out << "\n";
    }
    tsv_out.close();
}


int main(int argc, char* argv[]) {
    std::vector<std::string> graph_inputs;
    std::vector<std::string> query_names;
    std::string output_dir;
    std::string assembler_arg;
    std::string scaffolder_arg;
    std::string contig_dir;
    bool enable_logging = false;
    unsigned int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 1; // Default to 1 thread if detection fails

    // Command-line argument parsing setup
    static struct option long_options[] = {
        {"assembler", required_argument, 0, 'a'},
        {"scaffolder", required_argument, 0, 's'},
        {"graph", required_argument, 0, 'g'},
        {"query", required_argument, 0, 'q'},
        {"output", required_argument, 0, 'o'},
        {"output-contigs-dir", required_argument, 0, 1}, // Custom index for long-only option
        {"log", no_argument, 0, 'l'},
        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int opt_char;
    while ((opt_char = getopt_long(argc, argv, "a:s:g:q:o:lt:h", long_options, nullptr)) != -1) {
        switch (opt_char) {
            case 'a': assembler_arg = optarg; break;
            case 's': scaffolder_arg = optarg; break;
            case 'g': graph_inputs.push_back(optarg); break;
            case 'q': query_names.push_back(optarg); break;
            case 'o': output_dir = optarg; break;
            case 1: contig_dir = optarg; break;
            case 'l': enable_logging = true; break;
            case 't': num_threads = std::stoul(optarg); break;
            case 'h': print_usage_main(argv[0]); return 0;
            case '?': return 1; // getopt_long already printed an error
            default: return 1;
        }
    }

    if (assembler_arg.empty() || scaffolder_arg.empty() || graph_inputs.empty() || query_names.empty() || output_dir.empty()) {
        std::cerr << "Error: Missing one or more required arguments.\n\n";
        print_usage_main(argv[0]);
        return 1;
    }

    // Resolve which assembler and scaffolder strategies to run
    auto assemblers = (assembler_arg == "*") ? StrategyRegistry::available_assemblers() : std::vector<std::string>{assembler_arg};
    auto scaffolders = (scaffolder_arg == "*") ? StrategyRegistry::available_scaffolders() : std::vector<std::string>{scaffolder_arg};

    // Find and validate graph files from the provided paths/directories
    std::vector<std::string> graph_prefixes;
    for (const auto& input : graph_inputs) {
        fs::path input_path(input);
        if (fs::is_directory(input_path)) {
            // Scan directory for graph files
            for (const auto& entry : fs::directory_iterator(input_path)) {
                if (entry.is_regular_file()) {
                    std::string filename = entry.path().filename().string();
                    std::string prefix_str;
                    if (filename.ends_with(".gfa.gz")) prefix_str = filename.substr(0, filename.rfind(".gfa.gz"));
                    else if (filename.ends_with(".bfg") && !filename.ends_with(".color.bfg")) prefix_str = filename.substr(0, filename.rfind(".bfg"));
                    else continue;

                    fs::path full_prefix = entry.path().parent_path() / prefix_str;
                    if (fs::exists(full_prefix.string() + ".color.bfg")) {
                         graph_prefixes.push_back(full_prefix.string());
                    }
                }
            }
        } else {
            // Process a single file path to derive the prefix
            std::string prefix = input;
            if (input.ends_with(".gfa.gz")) prefix = input.substr(0, input.length() - 7);
            else if (input.ends_with(".bfg")) prefix = input.substr(0, input.length() - 4);
            else if (input.ends_with(".color.bfg")) prefix = input.substr(0, input.length() - 10);

            if (fs::exists(prefix + ".color.bfg") && (fs::exists(prefix + ".bfg") || fs::exists(prefix + ".gfa.gz"))) {
                graph_prefixes.push_back(prefix);
            } else {
                 std::cerr << "Warning: Could not find valid graph files for prefix: '" << prefix << "'. Skipping." << std::endl;
            }
        }
    }
    std::sort(graph_prefixes.begin(), graph_prefixes.end());
    graph_prefixes.erase(std::unique(graph_prefixes.begin(), graph_prefixes.end()), graph_prefixes.end());

    if (graph_prefixes.empty()) {
        std::cerr << "Error: No valid Bifrost graphs found in the specified paths." << std::endl;
        return 1;
    }

    std::cout << "[INFO] Found " << graph_prefixes.size() << " unique graph(s) to process." << std::endl;
    std::cout << "[INFO] Using " << num_threads << " threads for graph loading." << std::endl;

    // A dummy stream to discard log messages when logging is disabled
    std::ostringstream dummy_log_stream;

    // --- Main Processing Loop ---
    for (const auto& prefix : graph_prefixes) {
        std::cout << "\n>>>>>>>> Processing Graph: " << prefix << " <<<<<<<<" << std::endl;

        // Load the Bifrost graph
        MyGraph ccdbg;
        std::string graph_file = fs::exists(prefix + ".bfg") ? prefix + ".bfg" : prefix + ".gfa.gz";
        std::string color_file = prefix + ".color.bfg";
        
        if (!ccdbg.read(graph_file, color_file, num_threads)) {
            std::cerr << "Error: Failed to load graph for prefix: " << prefix << std::endl;
            continue;
        }

        const size_t k_val = ccdbg.getK();
        Kmer::set_k(k_val);
        const auto color_names = ccdbg.getColorNames();
        std::cout << "[INFO] Graph loaded (k=" << k_val << ", colors=" << ccdbg.getNbColors() << ")." << std::endl;

        // Iterate through all colors in the graph to find matches with query names
        for (size_t c_idx = 0; c_idx < ccdbg.getNbColors(); ++c_idx) {
            std::string original_color_name = (c_idx < color_names.size() && !color_names[c_idx].empty()) ? color_names[c_idx] : "unknown_color_" + std::to_string(c_idx);
            std::string clean_graph_color = clean_color_name_for_filename(original_color_name);

            bool match = false;
            for (const auto& query_name : query_names) {
                if (clean_graph_color == clean_color_name_for_filename(query_name)) {
                    match = true;
                    break;
                }
            }

            if (!match) continue; // Skip colors that don't match the query

            std::cout << "\n--- Processing Target: '" << original_color_name << "' (Color " << c_idx << ") ---" << std::endl;

            for (const auto& asm_name : assemblers) {
                std::cout << "  Step 1: Running Assembler '" << asm_name << "'..." << std::endl;
                auto assembler_func = StrategyRegistry::get_assembler(asm_name);

                // Set up logger for the strategy
                std::ofstream asm_log_file;
                std::ostream* asm_logger = &dummy_log_stream;
                if (enable_logging) {
                    fs::create_directories("logs");
                    std::string log_fn = "logs/" + clean_graph_color + "_k" + std::to_string(k_val) + "_" + asm_name + ".log";
                    asm_log_file.open(log_fn);
                    if (asm_log_file.is_open()) asm_logger = &asm_log_file;
                }

                std::vector<DetailedContig> contigs;
                try {
                    // CORRECTED: Pass all required arguments to the assembler function
                    contigs = assembler_func(ccdbg, c_idx, k_val, enable_logging, *asm_logger, asm_name);
                } catch (const std::exception& e) {
                    std::cerr << "  ERROR during assembly with '" << asm_name << "': " << e.what() << std::endl;
                    continue; // Skip to next assembler
                }

                std::cout << "  Assembler '" << asm_name << "' finished, generated " << contigs.size() << " contigs." << std::endl;
                if (contigs.empty()) continue; // Skip scaffolding if no contigs were made

                // Save contigs if a dedicated directory is provided
                if (!contig_dir.empty()) {
                    saveDetailedContigs(contigs, contig_dir, clean_graph_color, k_val, asm_name, std::cout);
                }

                for (const auto& scf_name : scaffolders) {
                    if (scf_name == "none") {
                        std::cout << "    Step 2: Scaffolding skipped ('none')." << std::endl;
                        // If no dedicated contig dir was given, save raw contigs to the main output dir.
                        if (contig_dir.empty()) {
                            saveDetailedContigs(contigs, output_dir, clean_graph_color, k_val, asm_name, std::cout);
                        }
                    } else {
                        std::cout << "    Step 2: Running Scaffolder '" << scf_name << "'..." << std::endl;
                        auto scaffolder_func = StrategyRegistry::get_scaffolder(scf_name);

                        std::ofstream scf_log_file;
                        std::ostream* scf_logger = &dummy_log_stream;
                        if (enable_logging) {
                            fs::create_directories("logs");
                            std::string log_fn = "logs/" + clean_graph_color + "_k" + std::to_string(k_val) + "_" + asm_name + "_" + scf_name + ".log";
                            scf_log_file.open(log_fn);
                            if (scf_log_file.is_open()) scf_logger = &scf_log_file;
                        }

                        std::string final_sequence;
                        try {
                             // CORRECTED: Pass all required arguments to the scaffolder function
                             final_sequence = scaffolder_func(ccdbg, c_idx, k_val, contigs, enable_logging, *scf_logger, asm_name, scf_name);
                        } catch (const std::exception& e) {
                             std::cerr << "    ERROR during scaffolding with '" << scf_name << "': " << e.what() << std::endl;
                             continue; // Skip to next scaffolder
                        }

                        std::cout << "    Scaffolder '" << scf_name << "' finished. Final length: " << final_sequence.length() << std::endl;
                        writeReconstructed(output_dir, original_color_name, k_val, asm_name, scf_name, final_sequence);
                    }
                }
            }
        }
        std::cout << "\n--- Finished processing graph " << prefix << " ---" << std::endl;
    }
    std::cout << "\n--- Pipeline finished successfully. ---" << std::endl;
    return 0;
}