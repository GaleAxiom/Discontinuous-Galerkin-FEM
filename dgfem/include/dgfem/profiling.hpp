/**
 * @file profiling.hpp
 * @brief Compile-time-gated (NOT runtime-gated) wall-clock profiling instrumentation, for finding
 * bottlenecks in hot paths (e.g. ImplicitEulerNewtonTimeIntegrator's FD Jacobian assembly) without
 * hand-adding/removing std::chrono instrumentation every time -- that ad-hoc pattern was used
 * repeatedly this session and is exactly what this header replaces.
 *
 * Toggle via the CMake option `DGFEM_ENABLE_PROFILING` (OFF by default): when off,
 * DGFEM_SCOPED_TIMER expands to nothing and dgfem::profiling::report() is a no-op -- genuinely
 * zero overhead (not a runtime `if (enabled)` branch) in normal builds. When on
 * (`cmake -DDGFEM_ENABLE_PROFILING=ON`), every DGFEM_SCOPED_TIMER("name") call accumulates
 * elapsed time and call count into a global-by-name registry; call dgfem::profiling::report() to
 * print a table sorted by total time descending.
 *
 * Not thread-safe -- fine, this codebase's Kokkos backend is Serial-only (see kokkos_math.hpp),
 * so there is never more than one thread touching the registry.
 *
 * Usage:
 * @code
 *   #include "dgfem/profiling.hpp"
 *   ...
 *   {
 *       DGFEM_SCOPED_TIMER("jacobian_assembly");
 *       ... code to time ...
 *   }
 *   // at the end of main() or wherever a report is wanted:
 *   dgfem::profiling::report();
 * @endcode
 */
#pragma once

#ifdef DGFEM_ENABLE_PROFILING

#include <algorithm>
#include <chrono>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace dgfem::profiling {

struct Entry {
    double total_seconds = 0.0;
    long long calls = 0;
};

// Meyer's-singleton pattern (function-local static) so the registry is default-constructed on
// first use regardless of static-initialization-order across translation units.
inline std::map<std::string, Entry>& registry() {
    static std::map<std::string, Entry> r;
    return r;
}

class ScopedTimer {
public:
    explicit ScopedTimer(const char* name)
        : name_(name), start_(std::chrono::steady_clock::now()) {}

    ~ScopedTimer() {
        const double dt =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
        Entry& e = registry()[name_];
        e.total_seconds += dt;
        e.calls += 1;
    }

    ScopedTimer(const ScopedTimer&) = delete;
    ScopedTimer& operator=(const ScopedTimer&) = delete;

private:
    const char* name_;
    std::chrono::steady_clock::time_point start_;
};

// Prints a table of every DGFEM_SCOPED_TIMER-instrumented section, sorted by total time
// descending -- no implicit atexit hook, so output ordering relative to the rest of a program's
// output stays under the caller's control; call this explicitly wherever a report is wanted.
inline void report(std::ostream& os = std::cout) {
    std::vector<std::pair<std::string, Entry>> rows(registry().begin(), registry().end());
    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
        return a.second.total_seconds > b.second.total_seconds;
    });
    os << "\n=== dgfem::profiling report (DGFEM_ENABLE_PROFILING) ===\n";
    for (const auto& [name, e] : rows) {
        const double avg = e.calls > 0 ? e.total_seconds / static_cast<double>(e.calls) : 0.0;
        os << "  " << name << ": total=" << e.total_seconds << "s calls=" << e.calls
           << " avg=" << avg << "s\n";
    }
}

}  // namespace dgfem::profiling

#define DGFEM_PROFILING_CONCAT_(a, b) a##b
#define DGFEM_PROFILING_CONCAT(a, b) DGFEM_PROFILING_CONCAT_(a, b)
#define DGFEM_SCOPED_TIMER(name)                                                                   \
    ::dgfem::profiling::ScopedTimer DGFEM_PROFILING_CONCAT(dgfem_scoped_timer_, __LINE__)(name)

#else  // !DGFEM_ENABLE_PROFILING

#include <iostream>

namespace dgfem::profiling {
inline void report(std::ostream& = std::cout) {}
}  // namespace dgfem::profiling

#define DGFEM_SCOPED_TIMER(name)                                                                   \
    do {                                                                                           \
    } while (0)

#endif  // DGFEM_ENABLE_PROFILING
