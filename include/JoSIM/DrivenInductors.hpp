// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_DRIVENINDUCTORS_HPP
#define JOSIM_DRIVENINDUCTORS_HPP
#include <cstdint>
#include <vector>

namespace JoSIM {
class Matrix;

// Exact elimination of grounded linear-inductor trees whose only electrical
// injections are independent current sources. The original matrix stays intact.
class DrivenInductors {
    struct Node {
        int64_t node, branch, parent;
        double sign;
        size_t begin, end;
        bool reconstruct;
    };
    struct Term { int64_t column; double value; };
    struct Injection { size_t row; int64_t column; double value; };
    std::vector<Node> nodes_;
    std::vector<Term> terms_;
    std::vector<Injection> injections_;
    std::vector<size_t> originalNz_;
    std::vector<int64_t> retained_;
    std::vector<double> subtree_;
  public:
    std::vector<int64_t> rp, ci;
    std::vector<double> nz, rhs;
    bool active() const { return !nodes_.empty(); }
    size_t branches() const { return nodes_.size(); }
    void build(const Matrix& matrix, const std::vector<size_t>& retained, bool enabled);
    const std::vector<int64_t>& retained() const { return retained_; }
    void refresh(const Matrix& matrix);
    void project(const std::vector<double>& b, std::vector<double>& full);
    void expand(const std::vector<double>& b, std::vector<double>& full) const;
};
}
#endif
