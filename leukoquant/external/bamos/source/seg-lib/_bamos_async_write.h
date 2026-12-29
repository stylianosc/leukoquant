// [leukoquant] Write-behind for the big nifti outputs (header-only).
//
// Seg_BiASM writes the class responsibilities (about 1 GB for a full-size subject, gzip-compressed) after every
// accepted split/merge, as a recovery checkpoint, and once more at the end. The compression and the disk write
// need nothing from the model, so a background thread does them while the next trial runs. The arrays are
// already copies owned by the nifti image handed over, so there is no sharing with the running model.
//
// Rules that keep the output exactly what a synchronous write would have left:
//   - a second write to the same file waits for the first one (the later content wins, as before);
//   - at most kMaxPending images are held at once (bounds the extra memory to a few GB);
//   - the destructor of the singleton, which runs at normal exit and on exit(), waits for every write, so no
//     file is cut short when the program ends. flush() does the same on demand.
#ifndef _BAMOS_ASYNC_WRITE_H
#define _BAMOS_ASYNC_WRITE_H

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <future>
#include <list>
#include <string>
#include "nifti1_io.h"

namespace bamos_io {

class WriteBehind {
public:
    static WriteBehind & instance() {
        static WriteBehind W;  // destroyed at exit: joins what is still running
        return W;
    }

    // Takes ownership of Image (freed after the write). GzLevel: 1..9 for the zlib level of a .gz file, or
    // -1 for the library default (the bytes a plain nifti_image_write would give).
    void submit(nifti_image * Image, int GzLevel) {
        const std::string Name(Image->fname);
        wait_for(Name);
        // forget the writes that have already finished (their image is freed): only running ones count
        for (std::list<Job>::iterator it = Jobs.begin(); it != Jobs.end();) {
            if (it->Done.wait_for(std::chrono::seconds(0)) == std::future_status::ready) { it->Done.get(); it = Jobs.erase(it); }
            else ++it;
        }
        while ((int)Jobs.size() >= kMaxPending) {  // bound the memory: wait for the oldest
            static const bool Report = (getenv("BAMOS_PROFILE") != NULL && getenv("BAMOS_PROFILE")[0] != '\0');
            if (Report) {  // diagnostic only: which writes hold a slot while this one waits
                fprintf(stderr, "[bamos-writer] %s waits for a free slot; running:", Name.c_str());
                for (std::list<Job>::iterator it = Jobs.begin(); it != Jobs.end(); ++it) fprintf(stderr, " %s", it->Name.c_str());
                fprintf(stderr, "\n");
            }
            Jobs.front().Done.get();
            Jobs.pop_front();
        }
        Job J;
        J.Name = Name;
        J.Done = std::async(std::launch::async, [Image, GzLevel]() {
            if (GzLevel > 0) nifti_image_write_level(Image, GzLevel);
            else nifti_image_write(Image);
            nifti_image_free(Image);
        });
        Jobs.push_back(std::move(J));
    }

    void wait_for(const std::string & Name) {
        for (std::list<Job>::iterator it = Jobs.begin(); it != Jobs.end();) {
            if (it->Name == Name) { it->Done.get(); it = Jobs.erase(it); }
            else ++it;
        }
    }

    void flush() {
        while (!Jobs.empty()) { Jobs.front().Done.get(); Jobs.pop_front(); }
    }

    ~WriteBehind() { flush(); }

private:
    // The end of a run hands over up to six images at once (class responsibilities, up to three general-class
    // files with the outlier model, MRF image, corrected data; about 3 GB together for a full-size subject), and the
    // compression of the first should not stall the calls that queue the others, so six are held. Memory stays bounded.
    static const int kMaxPending = 6;
    struct Job { std::string Name; std::future<void> Done; };
    std::list<Job> Jobs;  // only the main thread touches the list
    WriteBehind() {}
    WriteBehind(const WriteBehind &);
    WriteBehind & operator=(const WriteBehind &);
};

}  // namespace bamos_io
#endif
