// SPDX-License-Identifier: MIT
#ifndef JOSIM_SEPARATOR_ORDERING_HPP
#define JOSIM_SEPARATOR_ORDERING_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace JoSIM::detail {

// A breadth-first layer separates earlier layers from later ones. For a
// long, thin graph, postpone narrow layers to the end of each subproblem.
// The interiors then eliminate independently, exposing wider LDL sweeps.
inline bool order_by_separators(const std::vector<int64_t>& offsets,
                                const std::vector<int64_t>& columns,
                                std::vector<int64_t>& order) {
    const size_t n = order.size();
    if (n < 512) { return false; }
    std::vector<size_t> queue, depth(n);
    queue.reserve(n);
    const auto layers_from = [&](size_t root) {
        std::fill(depth.begin(), depth.end(), n);
        queue.clear();
        queue.push_back(root);
        depth[root] = 0;
        for (size_t next=0; next<queue.size(); ++next) {
            const auto row=queue[next];
            for (auto k=offsets[row]; k<offsets[row+1]; ++k) {
                const size_t neighbor=columns[k];
                if (depth[neighbor] != n) { continue; }
                depth[neighbor] = depth[row]+1;
                queue.push_back(neighbor);
            }
        }
    };
    std::vector<uint8_t> seen(n,0);
    size_t largestRoot=0, largestSize=0;
    for (size_t start=0; start<n; ++start) {
        if (seen[start]) { continue; }
        queue.clear(); queue.push_back(start); seen[start]=1;
        for (size_t next=0; next<queue.size(); ++next) {
            const auto row=queue[next];
            for (auto k=offsets[row]; k<offsets[row+1]; ++k) {
                const size_t neighbor=columns[k];
                if (!seen[neighbor]) { seen[neighbor]=1; queue.push_back(neighbor); }
            }
        }
        if (queue.size()>largestSize) { largestSize=queue.size(); largestRoot=start; }
    }
    // A dominant connected component can use the separator ordering; small
    // independent components are left in their incoming AMD order behind it.
    if (largestSize*4 < n*3) { return false; }
    layers_from(largestRoot);
    layers_from(queue.back());
    const size_t layers = depth[queue.back()]+1;
    if (layers < 64 || largestSize > 8*layers) { return false; }

    std::vector<size_t> width(layers,0), group(layers);
    for (size_t node=0; node<n; ++node) { if (depth[node]<n) { ++width[depth[node]]; } }
    size_t nextGroup=0, separators=0;
    const auto order_layers = [&](const auto& recurse, size_t begin, size_t end) -> void {
        const size_t length=end-begin, middle=begin+length/2;
        size_t cut=end, bestDistance=length;
        if (length >= 32) {
            for (size_t level=begin+length/4; level<end-length/4; ++level) {
                const size_t distance=level<middle ? middle-level : level-middle;
                if (width[level]<=4 && distance<bestDistance) {
                    cut=level;
                    bestDistance=distance;
                }
            }
        }
        if (cut==end) {
            std::fill(group.begin()+begin, group.begin()+end, nextGroup++);
            return;
        }
        recurse(recurse, begin, cut);
        recurse(recurse, cut+1, end);
        group[cut]=nextGroup++;
        ++separators;
    };
    order_layers(order_layers, 0, layers);
    if (separators < 7) { return false; }
    // Keep the fill-reducing AMD order within each interior and separator.
    std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) {
        const auto ga=depth[a]<n?group[depth[a]]:nextGroup;
        const auto gb=depth[b]<n?group[depth[b]]:nextGroup;
        return ga < gb;
    });
    return true;
}

} // namespace JoSIM::detail

#endif
