// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "JoSIM/DrivenInductors.hpp"
#include "JoSIM/Matrix.hpp"
#include <algorithm>
#include <numeric>
#include <unordered_map>

using namespace JoSIM;

void DrivenInductors::build(const Matrix& matrix, const std::vector<size_t>& retained, bool enabled) {
    *this = DrivenInductors{};
    if (!enabled || matrix.components.inductorIndices.empty()) { return; }
    const auto n = static_cast<int64_t>(matrix.nm.size());
    // Node zero in a SPICE deck is represented here by the extra graph vertex n.
    struct Edge { int64_t other, device; };
    std::vector<std::vector<Edge>> graph(n + 1);
    std::vector<bool> blocked(n, false);
    for (const auto& variant : matrix.components.devices) {
        std::visit([&](const auto& device) {
            using T = std::decay_t<decltype(device)>;
            if constexpr (!std::is_same_v<T, Inductor>) {
                for (auto column : device.matrixInfo.columnIndex_) {
                    if (column >= 0 && column < n) { blocked[column] = true; }
                }
                if constexpr (std::is_same_v<T, JJ>) {
                    if (device.gateIndex_) { blocked[*device.gateIndex_] = true; }
                }
            }
        }, variant);
    }
    for (auto index : matrix.components.inductorIndices) {
        const auto& device = std::get<Inductor>(matrix.components.devices[index]);
        const auto p = device.indexInfo.posIndex_.value_or(n), q = device.indexInfo.negIndex_.value_or(n);
        graph[p].push_back({q, index});
        graph[q].push_back({p, index});
        if (device.alpha_ != 0) {
            if (p < n) { blocked[p] = true; }
            if (q < n) { blocked[q] = true; }
        }
    }
    std::vector<bool> visited(n, false), removed(matrix.branchIndex, false), requested(matrix.branchIndex, false);
    for (auto index : retained) { requested.at(index) = true; }
    for (int64_t start = 0; start < n; ++start) {
        if (visited[start] || graph[start].empty()) { continue; }
        std::vector<int64_t> group, pending{start};
        bool eligible = true;
        size_t edgeEnds = 0, grounds = 0;
        while (!pending.empty()) {
            const auto node = pending.back(); pending.pop_back();
            if (visited[node]) { continue; }
            visited[node] = true; group.push_back(node);
            eligible = eligible && !blocked[node];
            for (const auto& edge : graph[node]) {
                if (edge.other == n) { ++grounds; }
                else { ++edgeEnds; if (!visited[edge.other]) { pending.push_back(edge.other); } }
            }
        }
        // One ground edge and N-1 internal edges: unique currents from KCL.
        // Multiple ground connections or cycles are deliberately left in KLU.
        if (!eligible || grounds != 1 || edgeEnds / 2 + grounds != group.size()) { continue; }
        int64_t root = -1, rootDevice = -1;
        for (auto node : group) {
            for (const auto& edge : graph[node]) {
                if (edge.other == n) { root = node; rootDevice = edge.device; }
            }
        }
        struct Pending { int64_t node, device, parent, previous; };
        std::vector<Pending> order{{root, rootDevice, -1, n}};
        for (size_t k = 0; k < order.size(); ++k) {
            const auto current = order[k];
            const auto& inductor = std::get<Inductor>(matrix.components.devices[current.device]);
            const auto branch = *inductor.indexInfo.currentIndex_;
            const auto position = static_cast<int64_t>(nodes_.size());
            Node node{current.node, branch, current.parent,
                      inductor.indexInfo.posIndex_ == int_o(current.node) ? 1.0 : -1.0,
                      terms_.size(), 0, requested[current.node]};
            for (auto j = matrix.rp[branch]; j < matrix.rp[branch + 1]; ++j) {
                if (matrix.ci[j] >= n) { terms_.push_back({matrix.ci[j], matrix.nz[j]}); }
            }
            node.end = terms_.size();
            nodes_.push_back(node);
            removed[current.node] = removed[branch] = true;
            for (const auto& edge : graph[current.node]) {
                if (edge.other != current.previous && edge.other != n) {
                    order.push_back({edge.other, edge.device, position, current.node});
                }
            }
        }
    }
    if (nodes_.empty()) { return; }
    // Avoid a zero-dimensional KLU system; the full solver handles pure I/L decks.
    if (std::all_of(removed.begin(), removed.end(), [](bool value) { return value; })) {
        *this = DrivenInductors{}; return;
    }
    for (size_t k = nodes_.size(); k-- > 0;) {
        if (nodes_[k].reconstruct && nodes_[k].parent >= 0) { nodes_[nodes_[k].parent].reconstruct = true; }
    }
    std::vector<int64_t> map(matrix.branchIndex, -1);
    for (int64_t i = 0; i < matrix.branchIndex; ++i) {
        if (!removed[i]) { map[i] = retained_.size(); retained_.push_back(i); }
    }
    rp.push_back(0);
    for (size_t row = 0; row < retained_.size(); ++row) {
        const auto original = retained_[row];
        for (auto k = matrix.rp[original]; k < matrix.rp[original + 1]; ++k) {
            const auto column = matrix.ci[k];
            if (removed[column]) {
                // All remaining dependencies on eliminated variables must be
                // known branch currents, never a removed node potential.
                if (column < n) { *this = DrivenInductors{}; return; }
                injections_.push_back({row, column, matrix.nz[k]});
            } else {
                ci.push_back(map[column]); nz.push_back(matrix.nz[k]); originalNz_.push_back(k);
            }
        }
        rp.push_back(nz.size());
    }
    subtree_.resize(nodes_.size()); rhs.resize(retained_.size());
}

void DrivenInductors::refresh(const Matrix& matrix) {
    for (size_t i = 0; i < nz.size(); ++i) { nz[i] = matrix.nz[originalNz_[i]]; }
}

void DrivenInductors::project(const std::vector<double>& b, std::vector<double>& full) {
    for (size_t k = 0; k < nodes_.size(); ++k) { subtree_[k] = b[nodes_[k].node]; }
    for (size_t k = nodes_.size(); k-- > 0;) {
        const auto& node = nodes_[k];
        full[node.branch] = node.sign * subtree_[k];
        if (node.parent >= 0) { subtree_[node.parent] += subtree_[k]; }
    }
    for (size_t row = 0; row < retained_.size(); ++row) { rhs[row] = b[retained_[row]]; }
    for (const auto& term : injections_) { rhs[term.row] -= term.value * full[term.column]; }
}

void DrivenInductors::expand(const std::vector<double>& b, std::vector<double>& full) const {
    for (size_t row = 0; row < retained_.size(); ++row) { full[retained_[row]] = rhs[row]; }
    // Original inductor rows retain self/mutual flux and voltage history terms.
    // Reconstruct only observed potentials and their ancestors. Other removed
    // potentials cannot feed any remaining device or equation by construction.
    for (const auto& node : nodes_) {
        if (!node.reconstruct) { continue; }
        double difference = b[node.branch];
        for (auto k = node.begin; k < node.end; ++k) { difference -= terms_[k].value * full[terms_[k].column]; }
        full[node.node] = (node.parent >= 0 ? full[nodes_[node.parent].node] : 0.0) + node.sign * difference;
    }
}
