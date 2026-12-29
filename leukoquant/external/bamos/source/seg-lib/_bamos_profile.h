// [leukoquant] Minimal section profiler for Seg_BiASM.
//
// Off by default. With the environment variable BAMOS_PROFILE set (to any
// non-empty value), every BAMOS_PROFILE_SECTION("name") records the wall time
// spent in the enclosing scope, and a table is printed to stderr when the
// program exits: calls, total seconds, and share of the time since the first
// timed section started. The last column is how much the memory peak of the process
// rose inside the section, which shows where the peak is made.
//
// Many TreeEM functions recurse over the tree (a node calls the same function
// on its children). Only the OUTERMOST entry into a section is timed, so a
// recursive call is never counted twice. Different sections may nest (e.g.
// "e_step" contains "gaussian"), so shares of different sections can add up
// to more than 100%.
//
// Timing is wall time (std::chrono::steady_clock).
//
// Not thread-safe by design: sections are placed only in code that runs on
// the main thread (outside OpenMP parallel regions).
#ifndef BAMOS_PROFILE_H
#define BAMOS_PROFILE_H

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <sys/resource.h>

namespace bamos_profile {

// Highest resident memory of the process so far, in MiB (Linux counts in KiB, macOS in bytes).
inline double PeakMiB() {
    struct rusage u;
    if (getrusage(RUSAGE_SELF, &u) != 0) return 0;
#ifdef __APPLE__
    return u.ru_maxrss / 1048576.0;
#else
    return u.ru_maxrss / 1024.0;
#endif
}

struct Stat {
    double seconds = 0.0;   // total time of outermost entries
    long calls = 0;         // number of outermost entries
    int depth = 0;          // current nesting depth (recursion guard)
    double peak_growth = 0; // MiB by which the memory peak of the process rose inside this section
};

class Registry {
public:
    // Never destroyed on purpose: the exit-time report must run after every
    // other static object may already be gone, so the registry outlives them.
    static Registry& instance() {
        static Registry* r = new Registry();
        return *r;
    }
    bool enabled() const { return enabled_; }
    Stat& stat(const char* name) { return stats_[name]; }
    std::chrono::steady_clock::time_point start() const { return start_; }

private:
    Registry() {
        const char* env = std::getenv("BAMOS_PROFILE");
        enabled_ = (env != nullptr && env[0] != '\0');
        start_ = std::chrono::steady_clock::now();
        if (enabled_) std::atexit(&Registry::report);
    }
    static void report() {
        Registry& r = instance();
        const double total = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - r.start_).count();
        std::fprintf(stderr, "[bamos-profile] %-14s %10s %12s %8s %12s\n",
                     "section", "calls", "seconds", "share", "peak +MiB");
        for (const auto& kv : r.stats_) {
            std::fprintf(stderr, "[bamos-profile] %-14s %10ld %12.2f %7.1f%% %12.0f\n",
                         kv.first.c_str(), kv.second.calls, kv.second.seconds,
                         total > 0 ? 100.0 * kv.second.seconds / total : 0.0, kv.second.peak_growth);
        }
        std::fprintf(stderr, "[bamos-profile] %-14s %10s %12.2f %7.1f%% %12.0f\n",
                     "total", "", total, 100.0, PeakMiB());
    }
    bool enabled_ = false;
    std::chrono::steady_clock::time_point start_;
    std::map<std::string, Stat> stats_;
};

// RAII timer for one section; does nothing when profiling is off.
class ScopedSection {
public:
    explicit ScopedSection(const char* name) {
        Registry& r = Registry::instance();
        if (!r.enabled()) return;
        stat_ = &r.stat(name);
        if (stat_->depth++ == 0) {
            peak0_ = PeakMiB();
            t0_ = std::chrono::steady_clock::now();
        }
    }
    ~ScopedSection() {
        if (stat_ == nullptr) return;
        if (--stat_->depth == 0) {
            stat_->seconds += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t0_).count();
            stat_->calls++;
            stat_->peak_growth += PeakMiB() - peak0_;
        }
    }
    ScopedSection(const ScopedSection&) = delete;
    ScopedSection& operator=(const ScopedSection&) = delete;

private:
    Stat* stat_ = nullptr;
    std::chrono::steady_clock::time_point t0_;
    double peak0_ = 0;
};

}  // namespace bamos_profile

#define BAMOS_PROFILE_CONCAT2(a, b) a##b
#define BAMOS_PROFILE_CONCAT(a, b) BAMOS_PROFILE_CONCAT2(a, b)
// Times the rest of the enclosing scope under `name` (a string literal).
#define BAMOS_PROFILE_SECTION(name) \
    ::bamos_profile::ScopedSection BAMOS_PROFILE_CONCAT(bamos_profile_section_, __LINE__)(name)

#endif  // BAMOS_PROFILE_H
