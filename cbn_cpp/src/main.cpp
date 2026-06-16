#include <iostream>
#include <string>
#include <vector>
#include <memory>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <sys/resource.h>
#include "cbnetwork/cbnetwork.hpp"
#include "cbnetwork/experiment_strategies.hpp"
#include "cbnetwork/network_factory.hpp"
#include "cbnetwork/path_utils.hpp"
#include "nlohmann/json.hpp"

using namespace cbnetwork;
using namespace std::chrono;
namespace fs = std::filesystem;
using json = nlohmann::json;

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " --mode <generator|normal> [OPTIONS]\n\n"
              << "Mode: generator\n"
              << "  --topology <int>      Topology type (1-10)\n"
              << "  --networks <int>      Number of local networks\n"
              << "  --vars <int>          Number of variables per network\n"
              << "  --inputs <int>        Number of input variables per network\n"
              << "  --outputs <int>       Number of output variables per network\n"
              << "  --edges <int>         Number of edges (optional, depends on topology)\n"
              << "  --coupling <str>      Coupling type (OR, AND, XOR, CONSTANT, THRESHOLD)\n"
              << "  --param <int>         Coupling parameter\n"
              << "  --output-topo <path>  Path to save the generated topology\n\n"
              << "Mode: normal\n"
              << "  --input-topo <path>   Path to the input topology JSON\n"
              << "  --strategy <str>      Execution strategy (Traditional, SimpleParallel, AdvancedParallel)\n"
              << "  --output-prefix <str> Prefix for output dynamics files\n"
              << std::endl;
}

int main(int argc, char** argv) {
    std::string mode = "";

    // Generator options
    int topology = 1;
    int n_networks = 6;
    int n_vars = 10;
    int n_inputs = 1;
    int n_outputs = 1;
    int n_edges = -1;
    std::string coupling = "OR";
    int coupling_param = 0;
    std::string output_topo = "topology.json";

    // Normal options
    std::string input_topo = "";
    std::string strategy_name = "AdvancedParallel";
    std::string output_prefix = "cbn_dynamics";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (arg == "--topology" && i + 1 < argc) topology = std::stoi(argv[++i]);
        else if (arg == "--networks" && i + 1 < argc) n_networks = std::stoi(argv[++i]);
        else if (arg == "--vars" && i + 1 < argc) n_vars = std::stoi(argv[++i]);
        else if (arg == "--inputs" && i + 1 < argc) n_inputs = std::stoi(argv[++i]);
        else if (arg == "--outputs" && i + 1 < argc) n_outputs = std::stoi(argv[++i]);
        else if (arg == "--edges" && i + 1 < argc) n_edges = std::stoi(argv[++i]);
        else if (arg == "--coupling" && i + 1 < argc) coupling = argv[++i];
        else if (arg == "--param" && i + 1 < argc) coupling_param = std::stoi(argv[++i]);
        else if (arg == "--output-topo" && i + 1 < argc) output_topo = argv[++i];
        else if (arg == "--input-topo" && i + 1 < argc) input_topo = argv[++i];
        else if (arg == "--strategy" && i + 1 < argc) strategy_name = argv[++i];
        else if (arg == "--output-prefix" && i + 1 < argc) output_prefix = argv[++i];
        else if (arg == "--help") { print_usage(argv[0]); return 0; }
    }

    if (mode == "generator") {
        ExperimentConfig config;
        config.topology_type = topology;
        config.n_local_networks = n_networks;
        config.n_vars_network = n_vars;
        config.n_input_variables = n_inputs;
        config.n_output_variables = n_outputs;
        config.n_max_of_clauses = 2;
        config.n_max_of_literals = 3;
        config.n_edges = n_edges;
        config.coupling_type = coupling;
        config.coupling_param = coupling_param;

        auto cbn = NetworkFactory::create_from_config(config);
        cbn->save_network_to_json(output_topo);
        std::cout << "Topology generated and saved to: " << output_topo << std::endl;
    }
    else if (mode == "normal") {
        if (input_topo.empty()) {
            std::cerr << "Error: --input-topo is required in normal mode." << std::endl;
            return 1;
        }

        auto cbn = NetworkFactory::load_from_json(input_topo);
        if (!cbn) {
            std::cerr << "Error: Failed to load topology from " << input_topo << std::endl;
            return 1;
        }

        std::unique_ptr<ExperimentStrategy> strategy;
        if (strategy_name == "Traditional") strategy = std::make_unique<TraditionalExperiment>();
        else if (strategy_name == "SimpleParallel") strategy = std::make_unique<SimpleParallelExperiment>();
        else strategy = std::make_unique<AdvancedParallelExperiment>();

        auto results = strategy->run(cbn);

        // Export split dynamics
        cbn->save_attractors_json(output_prefix + "_attractors.json");
        cbn->save_pairs_json(output_prefix + "_pairs.json");
        cbn->save_fields_json(output_prefix + "_fields.json");

        // Print performance metrics as JSON
        json metrics;
        metrics["p1_ms"] = results.p1_ms;
        metrics["p2_ms"] = results.p2_ms;
        metrics["p3_ms"] = results.p3_ms;
        metrics["total_ms"] = results.total_ms;
        metrics["max_rss_kb"] = results.max_rss_kb;
        metrics["fields_count"] = results.global_attractors_count;

        std::cout << metrics.dump(4) << std::endl;
    }
    else {
        print_usage(argv[0]);
        return 1;
    }

    return 0;
}
