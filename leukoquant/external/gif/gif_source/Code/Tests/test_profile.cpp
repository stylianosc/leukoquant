// Tests of the section profiler (LqProfile.h): exclusive times must add up to the run time, whatever the nesting, so
// a report never hides time; and the profiler must be inert when it is not enabled.
#include "LqProfile.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <thread>

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d: %s\n", __LINE__, #cond); ++failures; } } while (0)

static void SleepMs(int ms) { std::this_thread::sleep_for(std::chrono::milliseconds(ms)); }

int main() {
    using namespace LqProfile;

    // Disabled: nothing is recorded.
    SetEnabled(false);
    { Section a("ignored"); SleepMs(2); }
    CHECK(Snapshot().empty());

    // Nested sections: the parent's own time excludes its child's.
    SetEnabled(true);
    {
        Section total("total");
        SleepMs(20);
        for (int i = 0; i < 3; ++i) { Section child("child"); SleepMs(10); }
    }
    auto s = Snapshot();
    CHECK(s.size() == 2);
    CHECK(s["total"].calls == 1 && s["total/child"].calls == 3);
    CHECK(std::fabs(s["total"].self + s["total/child"].self - s["total"].inclusive) < 1e-6);
    CHECK(s["total"].self >= 0.019 && s["total/child"].self >= 0.029);
    CHECK(s["total"].self < s["total"].inclusive);

    // Another thread has its own stack: its sections are roots of their own, not children of this thread's section.
    {
        Section a("main");
        std::thread([] { Section b("worker"); SleepMs(1); }).join();
    }
    s = Snapshot();
    CHECK(s.count("worker") == 1 && s.count("main/worker") == 0);

    std::ostringstream report;
    Report(report);
    CHECK(report.str().find("total/child") != std::string::npos);

    std::printf(failures ? "%d check(s) failed\n" : "test_profile: all checks passed\n", failures);
    return failures != 0;
}
