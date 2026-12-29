// ReadAhead: every item arrives, is loaded once, on another thread and at most one ahead; also when items are skipped or
// the class is switched off. WriteBehind: every task runs, in order, one at a time, and is over after Finish() or when the
// object goes; an exception reaches Finish().
#include "ReadAhead.h"
#include "WriteBehind.h"

#include <atomic>
#include <chrono>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <thread>
#include <vector>

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d: %s\n", __LINE__, #cond); ++failures; } } while (0)

static void Run(bool enabled, size_t step) {
    const size_t count = 20;
    std::vector<std::atomic<int>> loads(count);
    std::atomic<int> running{0};
    std::atomic<bool> overlap{false};
    std::atomic<int> elsewhere{0};
    const auto caller = std::this_thread::get_id();
    {
        ReadAhead<std::unique_ptr<size_t>> items(count, [&](size_t i) {
            if (++running > 1) overlap = true;
            ++loads[i];
            if (std::this_thread::get_id() != caller) ++elsewhere;
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
            --running;
            return std::make_unique<size_t>(i * i);
        }, enabled);
        for (size_t i = 0; i < count; i += step) {
            items.Start(i);
            items.Start(i);     // a second request changes nothing
            const auto item = items.Take(i);
            CHECK(item && *item == i * i);
            items.Start(i + 1); // out of range for the last one; never taken when step > 1
        }
    }
    for (size_t i = 0; i < count; i += step) CHECK(loads[i] == 1);
    CHECK(!overlap);
    CHECK((elsewhere > 0) == enabled);
}

static void RunWrites(bool enabled, bool finish) {
    std::vector<int> done;      // no lock: only one task at a time may touch it
    std::atomic<int> running{0}, elsewhere{0};
    const auto caller = std::this_thread::get_id();
    {
        WriteBehind writer(enabled);
        for (int i = 0; i < 6; ++i)
            writer.Start([&, i] {
                CHECK(++running == 1);
                if (std::this_thread::get_id() != caller) ++elsewhere;
                std::this_thread::sleep_for(std::chrono::milliseconds(i % 2 ? 1 : 4));
                done.push_back(i);
                --running;
            });
        if (finish) {
            writer.Finish();
            CHECK(done.size() == 6);
            writer.Finish();    // nothing left to wait for
            writer.Start([&] { done.push_back(6); });
        }
    }
    CHECK(done.size() == (finish ? 7u : 6u));
    for (size_t i = 0; i < done.size(); ++i) CHECK(done[i] == int(i));
    CHECK(elsewhere == (enabled ? 6 : 0));
}

static void RunFailingWrite() {
    WriteBehind writer(true);
    bool after = false, caught = false;
    writer.Start([] { throw std::runtime_error("disk full"); });
    writer.Start([&] { after = true; });
    try { writer.Finish(); } catch (const std::runtime_error&) { caught = true; }
    CHECK(caught && !after);
}

int main() {
    for (const bool enabled : { true, false }) for (const bool finish : { true, false }) RunWrites(enabled, finish);
    RunFailingWrite();
    Run(true, 1);
    Run(true, 2);
    Run(false, 1);
    std::printf(failures ? "test_readahead: %d FAILED\n" : "test_readahead: all passed\n", failures);
    return failures != 0;
}
