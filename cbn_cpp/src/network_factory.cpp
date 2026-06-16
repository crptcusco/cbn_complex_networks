#include "cbnetwork/network_factory.hpp"
#include "cbnetwork/coupling.hpp"
#include "cbnetwork/localnetwork.hpp"
#include "cbnetwork/directededge.hpp"
#include "cbnetwork/internalvariable.hpp"
#include "nlohmann/json.hpp"
#include <algorithm>
#include <fstream>

namespace cbnetwork {

std::shared_ptr<CBN> NetworkFactory::create_from_config(const ExperimentConfig& config) {
    std::shared_ptr<CouplingStrategy> coupling;
    std::string type = config.coupling_type;
    std::transform(type.begin(), type.end(), type.begin(), ::toupper);

    if (type == "OR") {
        coupling = std::make_shared<OrCoupling>();
    } else if (type == "AND") {
        coupling = std::make_shared<AndCoupling>();
    } else if (type == "XOR") {
        coupling = std::make_shared<XorCoupling>();
    } else if (type == "CONSTANT") {
        coupling = std::make_shared<ConstantCoupling>(config.coupling_param);
    } else if (type == "THRESHOLD") {
        coupling = std::make_shared<ThresholdCoupling>(config.coupling_param);
    } else {
        // Default to OR
        coupling = std::make_shared<OrCoupling>();
    }

    return CBN::cbn_generator(
        config.topology_type,
        config.n_local_networks,
        config.n_vars_network,
        config.n_input_variables,
        config.n_output_variables,
        config.n_max_of_clauses,
        config.n_max_of_literals,
        config.n_edges,
        coupling
    );
}

std::shared_ptr<CBN> NetworkFactory::load_from_json(const std::string& filepath) {
    using json = nlohmann::json;
    std::ifstream i(filepath);
    if (!i.is_open()) return nullptr;

    json j;
    try {
        i >> j;
    } catch (...) {
        return nullptr;
    }

    std::vector<std::shared_ptr<LocalNetwork>> networks;
    if (j.contains("local_networks")) {
        for (auto& net_j : j["local_networks"]) {
            int idx = net_j["index"];
            std::vector<int> internal_vars = net_j["internal_variables"].get<std::vector<int>>();
            auto net = std::make_shared<LocalNetwork>(idx, internal_vars);

            std::string logic_key = net_j.contains("descriptive_function_variables") ? "descriptive_function_variables" : "logic";
            for (auto& var_j : net_j[logic_key]) {
                int v_idx = var_j["index"];
                std::vector<std::vector<int>> cnf = var_j["cnf"].get<std::vector<std::vector<int>>>();
                auto var = std::make_shared<InternalVariable>(v_idx, cnf);
                net->descriptive_function_variables.push_back(var);
            }
            networks.push_back(net);
        }
    }

    std::vector<std::shared_ptr<DirectedEdge>> edges;
    if (j.contains("directed_edges")) {
        for (auto& edge_j : j["directed_edges"]) {
            int idx = edge_j["index"];
            int idx_var = edge_j.contains("index_variable") ? edge_j["index_variable"].get<int>() : edge_j["signal_var"].get<int>();
            int in_net = edge_j.contains("input_local_network") ? edge_j["input_local_network"].get<int>() : edge_j["target"].get<int>();
            int out_net = edge_j.contains("output_local_network") ? edge_j["output_local_network"].get<int>() : edge_j["source"].get<int>();
            std::vector<int> out_vars = edge_j.contains("output_variables") ? edge_j["output_variables"].get<std::vector<int>>() : edge_j["output_vars"].get<std::vector<int>>();
            std::string coup_func = edge_j.contains("coupling_function") ? edge_j["coupling_function"].get<std::string>() : edge_j["function"].get<std::string>();

            auto edge = std::make_shared<DirectedEdge>(idx, idx_var, in_net, out_net, out_vars, coup_func);
            if (edge_j.contains("true_table")) {
                edge->true_table = edge_j["true_table"].get<std::map<std::string, std::string>>();
            }
            edges.push_back(edge);
        }
    }

    for (auto& net : networks) {
        std::vector<std::shared_ptr<DirectedEdge>> inputs;
        for (auto& edge : edges) {
            if (edge->input_local_network == net->index) {
                inputs.push_back(edge);
            }
        }
        net->process_input_signals(inputs);
    }

    auto cbn = std::make_shared<CBN>(networks, edges);
    cbn->process_output_signals();
    return cbn;
}

} // namespace cbnetwork
