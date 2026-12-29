// [leukoquant] Runs tasks one after the other on a second thread while the caller goes on. GIF compresses and writes its
// result images this way during the tissue segmentation that follows the first of them.
#pragma once

#include <functional>
#include <future>
#include <utility>

class WriteBehind {
    bool enabled;
    std::future<void> last;     // ends when all tasks so far have ended

public:
    // With enabled = false every task runs in Start(), on the calling thread.
    explicit WriteBehind(bool enabled) : enabled(enabled) {}
    // Never leaves a task running.
    ~WriteBehind() { if (last.valid()) last.wait(); }

    // Run the task after those before it. What it uses must neither change nor go before Finish().
    void Start(std::function<void()> task) {
        if (!enabled) { task(); return; }
        last = std::async(std::launch::async, [previous = std::move(last), task = std::move(task)]() mutable {
            if (previous.valid()) previous.get();
            task();
        });
    }

    // Wait for all tasks. An exception in one of them is thrown here; the tasks after it are then left out.
    void Finish() { if (last.valid()) last.get(); }
};
