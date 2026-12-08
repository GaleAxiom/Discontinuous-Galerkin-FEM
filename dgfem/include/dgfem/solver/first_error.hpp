/**
 * @file first_error.hpp
 * @brief Exception capture for Kokkos parallel loop bodies.
 *
 * An exception must not escape a Kokkos::OpenMP parallel region (std::terminate). Each loop body
 * wraps its work in try/catch and calls capture(idx); after the loop, rethrow() rethrows the
 * exception of the LOWEST iteration index (deterministic, and the same exception the sequential
 * loop would have thrown first).
 */
#pragma once

#include <cstddef>

#include <exception>
#include <limits>
#include <mutex>

namespace dgfem {

class FirstError {
public:
    void capture(std::size_t idx) {
        const std::lock_guard<std::mutex> lock(mutex_);
        if (idx < idx_) {
            idx_ = idx;
            error_ = std::current_exception();
        }
    }
    void rethrow() {
        if (error_) {
            std::exception_ptr e = error_;
            error_ = nullptr;
            idx_ = std::numeric_limits<std::size_t>::max();
            std::rethrow_exception(e);
        }
    }

private:
    std::mutex mutex_;
    std::size_t idx_ = std::numeric_limits<std::size_t>::max();
    std::exception_ptr error_;
};

}  // namespace dgfem
