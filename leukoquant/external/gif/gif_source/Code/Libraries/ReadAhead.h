// [leukoquant] Loads the next item on a second thread while the caller works on the current one. GIF reads (and
// decompresses) an atlas this way while it registers the one before it. At most one item is loaded ahead, so memory
// does not grow with the number of atlases.
#pragma once

#include <cstddef>
#include <functional>
#include <future>
#include <utility>

template <class Item>
class ReadAhead {
    std::function<Item(size_t)> load;
    size_t count;
    bool enabled;
    std::future<Item> next;
    size_t nextIndex = 0;

public:
    // load(i) makes item i, 0 <= i < count. It runs on another thread: it must not touch anything the caller changes
    // meanwhile. With enabled = false everything happens in Take(), on the calling thread.
    ReadAhead(size_t count, std::function<Item(size_t)> load, bool enabled) : load(std::move(load)), count(count), enabled(enabled) {}

    // Begin to load item i, unless it is loaded or being loaded already. Does nothing for i >= count.
    void Start(size_t i) {
        if (!enabled || i >= count || (next.valid() && nextIndex == i)) return;
        if (next.valid()) next.wait();      // an item nobody took: never two loads at once
        nextIndex = i;
        next = std::async(std::launch::async, load, i);
    }

    // Item i: waits for it if it is on its way, loads it now if it was not started.
    Item Take(size_t i) {
        if (next.valid() && nextIndex == i) return next.get();
        return load(i);
    }
};
