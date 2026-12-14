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
    layers_from(0);
    if (queue.size() != n) { return false; }
    layers_from(queue.back());
    const size_t layers = depth[queue.back()]+1;
    if (layers < 64 || n > 8*layers) { return false; }

    std::vector<size_t> width(layers), group(layers);
    for (auto level : depth) { ++width[level]; }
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
        return group[depth[a]] < group[depth[b]];
    });
    return true;
}

} // namespace JoSIM::detail

#endif
