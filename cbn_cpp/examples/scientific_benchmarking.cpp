#include "cbnetwork/cbnetwork.hpp"
#include "cbnetwork/experiment_strategies.hpp"
#include "nlohmann/json.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream> // Necesario para construir la cadena
#include <stdexcept>
#include <string>
#include <iomanip>
#include <filesystem>
#include <stdexcept>
#include "cbnetwork/cbnetwork.hpp"
#include "cbnetwork/experiment_strategies.hpp"
#include "cbnetwork/path_utils.hpp"
#include "nlohmann/json.hpp"

using namespace cbnetwork;
namespace fs = std::filesystem;
using json = nlohmann::json;

/**
 * Logs metrics to a global CSV file.
 */
void log_to_csv(const std::string& filename, const ExperimentResults& res, int sample_id, int topology, int networks, int vars) {
    bool file_exists = fs::exists(filename);
    std::ofstream out(filename, std::ios_base::app);
    if (!out.is_open()) {
        std::cerr << "[Error] Could not open log file: " << filename << std::endl;
        return;
    }

    if (!file_exists) {
        out << "sample_id,strategy,topology,n_networks,n_vars,p1_ms,p2_ms,p3_ms,total_ms,max_rss_kb,fields\n";
    }

    out << sample_id << "," << res.strategy_name << "," << topology << "," << networks << "," << vars << ","
        << std::fixed << std::setprecision(4) << res.p1_ms << ","
        << std::fixed << std::setprecision(4) << res.p2_ms << ","
        << std::fixed << std::setprecision(4) << res.p3_ms << ","
        << std::fixed << std::setprecision(4) << res.total_ms << ","
        << res.max_rss_kb << "," << res.global_attractors_count << "\n";

    out.flush();
    out.close();
  } else {
    std::cerr << "[Error] Could not write to " << filepath << std::endl;
  }
}

/**
 * Logs metrics to an individual CSV file per sample.
 */
void log_sample_metrics(int sample_id, const ExperimentResults& res, const std::string& output_dir) {
    fs::path out_path = fs::path(output_dir) / ("cbn_sample_" + std::to_string(sample_id) + "_" + res.strategy_name + "_metrics.csv");
    std::ofstream out(out_path);
    if (!out.is_open()) {
        std::cerr << "[Error] Could not open individual metrics file: " << out_path << std::endl;
        return;
    }

    out << "sample_id,strategy,p1_ms,p2_ms,p3_ms,total_ms,max_rss_kb,fields\n";
    out << sample_id << "," << res.strategy_name << ","
        << std::fixed << std::setprecision(4) << res.p1_ms << ","
        << std::fixed << std::setprecision(4) << res.p2_ms << ","
        << std::fixed << std::setprecision(4) << res.p3_ms << ","
        << std::fixed << std::setprecision(4) << res.total_ms << ","
        << res.max_rss_kb << "," << res.global_attractors_count << "\n";
    out.close();
}

/**
 * Persists sample data (dynamics, topology, and structure) to specific files.
 */
void persist_sample(int sample_id, std::shared_ptr<CBN> cbn, const ExperimentResults& res, const std::string& output_dir) {
    fs::create_directories(output_dir);

    // 1. Persist Structure JSON: cbn_sample_{ID}_structure.json
    fs::path struct_file = fs::path(output_dir) / ("cbn_sample_" + std::to_string(sample_id) + "_structure.json");
    if (!fs::exists(struct_file)) {
        cbn->save_network_to_json(struct_file.string());
    }

    // 2. Persist Dynamics JSON: cbn_sample_{ID}_{STRATEGIA}_dynamics.json
    // Includes local attractors, compatible pairs, and global attractor fields
    fs::path dynamics_file = fs::path(output_dir) / ("cbn_sample_" + std::to_string(sample_id) + "_" + res.strategy_name + "_dynamics.json");

    json j_dynamics;
    j_dynamics["sample_id"] = sample_id;
    j_dynamics["strategy"] = res.strategy_name;

    // Local Attractors
    json j_local_attractors = json::array();
    for (const auto& net : cbn->l_local_networks) {
        json j_net_attractors;
        j_net_attractors["network_index"] = net->index;
        json j_attrs = json::array();
        for (const auto& scene : net->local_scenes) {
            for (const auto& attr : scene->l_attractors) {
                json j_attr;
                j_attr["global_index"] = attr->g_index;
                j_attr["local_index"] = attr->l_index;
                j_attr["scene_index"] = scene->index;

                json j_states = json::array();
                for (const auto& state : attr->l_states) {
                    j_states.push_back(state->l_variable_values);
                }
                j_attr["states"] = j_states;
                j_attrs.push_back(j_attr);
            }
        }
        j_net_attractors["attractors"] = j_attrs;
        j_local_attractors.push_back(j_net_attractors);
    }
    j_dynamics["local_attractors"] = j_local_attractors;

    // Compatible Pairs (from edges)
    json j_edges_pairs = json::array();
    for (const auto& edge : cbn->l_directed_edges) {
        json j_edge;
        j_edge["edge_index"] = edge->index;
        json j_vals = json::array();
        for (int val : {0, 1}) {
            json j_val_pairs;
            j_val_pairs["signal_value"] = val;
            j_val_pairs["pairs"] = edge->d_comp_pairs_attractors_by_value[val];
            j_vals.push_back(j_val_pairs);
        }
        j_edge["compatible_pairs"] = j_vals;
        j_edges_pairs.push_back(j_edge);
    }
    j_dynamics["compatible_pairs_by_edge"] = j_edges_pairs;

    // Global Attractor Fields
    json j_fields = json::array();
    for (auto const& [id, field] : cbn->d_attractor_fields) {
        json j_field;
        j_field["field_id"] = id;
        j_field["attractor_indices"] = field;
        j_fields.push_back(j_field);
    }
    j_dynamics["global_attractor_fields"] = j_fields;

    std::ofstream d_out(dynamics_file);
    if (d_out.is_open()) {
        d_out << j_dynamics.dump(4) << std::endl;
        d_out.close();
    } else {
        std::cerr << "[Error] Could not write to " << dynamics_file << std::endl;
    }

    // 3. Persist Topology CSV: cbn_sample_{ID}_{STRATEGIA}_topology.csv
    fs::path topo_file = fs::path(output_dir) / ("cbn_sample_" + std::to_string(sample_id) + "_" + res.strategy_name + "_topology.csv");
    std::ofstream t_out(topo_file);
    if (t_out.is_open()) {
        t_out << "source,target\n";
        for (auto& edge : cbn->l_directed_edges) {
            t_out << edge->output_local_network << "," << edge->input_local_network << "\n";
        }
        t_out.close();
    } else {
        std::cerr << "[Error] Could not write to " << topo_file << std::endl;
    }
}

int main(int argc, char** argv) {
    // Default values
    int n_samples = 3;
    int n_networks = 6;
    int n_vars = 10;
    int topology = 1;
    std::string output_file = ""; // Will be determined dynamically
    std::string output_dir = "";  // Will be determined dynamically

    // CLI Parsing
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        try {
            if (arg == "--samples" && i + 1 < argc) n_samples = std::stoi(argv[++i]);
            else if ((arg == "--networks" || arg == "--nodes") && i + 1 < argc) n_networks = std::stoi(argv[++i]);
            else if (arg == "--vars" && i + 1 < argc) n_vars = std::stoi(argv[++i]);
            else if (arg == "--topology" && i + 1 < argc) topology = std::stoi(argv[++i]);
            else if (arg == "--output" && i + 1 < argc) output_file = argv[++i];
            else if (arg == "--dir" && i + 1 < argc) output_dir = argv[++i];
        } catch (const std::exception& e) {
            std::cerr << "[Error] Parsing argument " << arg << ": " << e.what() << std::endl;
            return 1;
        }
    }
  }

    // Dynamic output directory creation
    if (output_dir.empty()) {
        output_dir = create_output_directory(topology, n_networks, n_vars, n_samples);
    } else {
        fs::create_directories(output_dir);
    }

    // Dynamic output file setting (Global CSV)
    if (output_file.empty()) {
        output_file = (fs::path(output_dir) / "benchmark_results.csv").string();
    } else {
        fs::path p_out(output_file);
        if (p_out.is_relative()) {
            output_file = (fs::path(output_dir) / p_out).string();
        }
    }

    std::cout << "==========================================================" << std::endl;
    std::cout << " SCIENTIFIC BENCHMARKING PIPELINE " << std::endl;
    std::cout << "==========================================================" << std::endl;
    std::cout << " Samples:   " << n_samples << std::endl;
    std::cout << " Networks:  " << n_networks << std::endl;
    std::cout << " Variables: " << n_vars << std::endl;
    std::cout << " Topology:  " << topology << std::endl;
    std::cout << " Output:    " << output_file << std::endl;
    std::cout << " Dir:       " << output_dir << std::endl;
    std::cout << "==========================================================" << std::endl;

    // Define strategies to test
    struct StrategyInfo {
        std::string name;
        std::unique_ptr<ExperimentStrategy> strat;
    };
    std::vector<StrategyInfo> strategies;
    strategies.push_back({"Traditional", std::make_unique<TraditionalExperiment>()});
    strategies.push_back({"SimpleParallel", std::make_unique<SimpleParallelExperiment>()});
    strategies.push_back({"AdvancedParallel", std::make_unique<AdvancedParallelExperiment>()});

    for (int s = 0; s < n_samples; ++s) {
        int sample_id = s + 1;
        std::cout << "\n[*] Processing Sample " << sample_id << "/" << n_samples << "..." << std::endl;

        // Generate the base network for this sample
        auto base_cbn = CBN::cbn_generator(topology, n_networks, n_vars, 1, 1);
        if (!base_cbn) {
            std::cerr << "  [!] Error: CBN Generator returned null for sample " << sample_id << std::endl;
            continue;
        }

        // Persist the structure once per sample
        fs::path struct_file = fs::path(output_dir) / ("cbn_sample_" + std::to_string(sample_id) + "_structure.json");
        base_cbn->save_network_to_json(struct_file.string());

        for (auto& s_info : strategies) {
            try {
                // For scientific parity, we should use the same network.
                // Since we don't have a clone() method in the current CBN API,
                // and the instructions mention parity, we will clear dynamics if we reuse,
                // BUT the strategies might modify the physical structure if not careful.
                // However, since we need isolation and clone() is missing in the header I read,
                // I will regenerate the network with the same parameters,
                // OR better: I'll check if I can implement a simple clone or if I should just use the same object and clear it.
                // Wait, if I use the same object, I must call clear_dynamics().

                base_cbn->clear_dynamics();
                auto results = s_info.strat->run(base_cbn);

                // Logging and Persistence
                log_to_csv(output_file, results, sample_id, topology, n_networks, n_vars);
                log_sample_metrics(sample_id, results, output_dir);
                persist_sample(sample_id, base_cbn, results, output_dir);

                std::cout << "  - " << std::left << std::setw(20) << results.strategy_name
                          << " | Fields: " << std::setw(5) << results.global_attractors_count
                          << " | Total: " << std::fixed << std::setprecision(2) << results.total_ms << " ms [OK]" << std::endl;

            } catch (const std::exception& e) {
                std::cerr << "  [!] Error in Sample " << sample_id << " (" << s_info.name << "): " << e.what() << std::endl;
            } catch (...) {
                std::cerr << "  [!] Unknown error in Sample " << sample_id << " (" << s_info.name << ")" << std::endl;
            }
        }
    }
  }

    std::cout << "\n==========================================================" << std::endl;
    std::cout << " Benchmarking completed. Results saved to " << output_dir << std::endl;
    std::cout << "==========================================================" << std::endl;

    return 0;
}
