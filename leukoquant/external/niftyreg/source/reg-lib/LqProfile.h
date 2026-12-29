#pragma once
// [leukoquant patch] Section profiler shared by NiftyReg and GIF.
//
// GIF_PROFILE=1 makes seg_GIF print, at the end of the run, how long each stage took. Sections nest: `self` is the time
// spent in a section outside its children, so the `self` column adds up to the total and any time nobody claimed shows
// as the `self` of the enclosing section instead of disappearing.
//
// Without GIF_PROFILE a section costs one branch.
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <map>
#include <mutex>
#include <ostream>
#include <string>

namespace LqProfile {

struct Entry { double inclusive = 0, self = 0; long calls = 0; };

namespace Detail {
struct State {
    bool enabled = std::getenv("GIF_PROFILE") != nullptr && std::string(std::getenv("GIF_PROFILE")) != "0";
    std::mutex mutex;                    // guards `entries`: worker threads record too
    std::map<std::string, Entry> entries; // key: path of nested section names, e.g. "total/nrr/optimise"
};
inline State& GetState() { static State state; return state; }
} // namespace Detail

inline bool Enabled() { return Detail::GetState().enabled; }
inline void SetEnabled(bool enabled) { Detail::GetState().enabled = enabled; }

class Section {
public:
    explicit Section(const char *name) {
        if (!Enabled()) return;
        active = true;
        parent = Current();
        path = parent ? parent->path + "/" + name : name;
        Current() = this;
        start = Clock::now();
    }
    ~Section() {
        if (!active) return;
        const double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
        Current() = parent;
        if (parent) parent->children += elapsed;
        auto& state = Detail::GetState();
        std::lock_guard<std::mutex> lock(state.mutex);
        Entry& entry = state.entries[path];
        entry.inclusive += elapsed;
        entry.self += elapsed - children;
        ++entry.calls;
    }
    Section(const Section&) = delete;
    Section& operator=(const Section&) = delete;

private:
    using Clock = std::chrono::steady_clock;
    static Section*& Current() { thread_local Section *current = nullptr; return current; }
    bool active = false;
    Section *parent = nullptr;
    std::string path;
    Clock::time_point start;
    double children = 0;
};

inline std::map<std::string, Entry> Snapshot() {
    auto& state = Detail::GetState();
    std::lock_guard<std::mutex> lock(state.mutex);
    return state.entries;
}

// One line per section: "[profile] <self s> <inclusive s> <calls> <path>", in path order (children after their parent).
inline void Report(std::ostream& out) {
    out << "[profile] self_s inclusive_s calls section\n" << std::fixed << std::setprecision(3);
    for (const auto& [path, entry] : Snapshot())
        out << "[profile] " << entry.self << " " << entry.inclusive << " " << entry.calls << " " << path << "\n";
    out.flush();
}

} // namespace LqProfile

#define LQ_PROFILE_JOIN2(a, b) a##b
#define LQ_PROFILE_JOIN(a, b) LQ_PROFILE_JOIN2(a, b)
// Times the rest of the enclosing scope.
#define LQ_PROFILE(name) LqProfile::Section LQ_PROFILE_JOIN(lqProfileSection, __LINE__)(name)
