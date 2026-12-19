// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_INDIRECTFUNCTION_HPP
#define JOSIM_INDIRECTFUNCTION_HPP

#include "JoSIM/Function.hpp"

#include <memory>
#include <utility>

namespace JoSIM {

// Optional Function stored out of line. Most components have no noise
// function, so keeping an inline std::optional<Function> would charge every
// component for the rare colored-noise state. Deep copies preserve the old
// optional semantics while the object itself is only one pointer.
class IndirectFunction {
  private:
    std::unique_ptr<Function> value_;

  public:
    IndirectFunction() = default;
    IndirectFunction(const IndirectFunction& other) {
        if (other.value_) { value_ = std::make_unique<Function>(*other.value_); }
    }
    IndirectFunction(IndirectFunction&&) noexcept = default;
    IndirectFunction& operator=(const IndirectFunction& other) {
        if (this != &other) {
            value_ = other.value_ ? std::make_unique<Function>(*other.value_) : nullptr;
        }
        return *this;
    }
    IndirectFunction& operator=(IndirectFunction&&) noexcept = default;
    IndirectFunction& operator=(const Function& value) {
        value_ = std::make_unique<Function>(value);
        return *this;
    }
    IndirectFunction& operator=(Function&& value) {
        value_ = std::make_unique<Function>(std::move(value));
        return *this;
    }

    explicit operator bool() const { return value_ != nullptr; }
    bool has_value() const { return value_ != nullptr; }
    Function& value() { return *value_; }
    const Function& value() const { return *value_; }
    Function* operator->() { return value_.get(); }
    const Function* operator->() const { return value_.get(); }
    Function& operator*() { return *value_; }
    const Function& operator*() const { return *value_; }
    Function* get() { return value_.get(); }
    const Function* get() const { return value_.get(); }
    void reset() { value_.reset(); }
    template <typename... Args> Function& emplace(Args&&... args) {
        value_ = std::make_unique<Function>(std::forward<Args>(args)...);
        return *value_;
    }
};

} // namespace JoSIM
#endif
