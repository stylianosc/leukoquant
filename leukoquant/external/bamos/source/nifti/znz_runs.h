/* [leukoquant] A very fast writer of .gz files, for images that another program reads once and that are then deleted.

   The large images of BaMoS are mostly background: long runs of one value, with float data in between that gzip hardly
   makes smaller. This writer looks for the runs only. The result is a normal gzip file (RFC 1952) that every program
   reads as usual, and its content is the same; it is somewhat larger than one made by zlib.
     - A run (one 4-byte value repeated, e.g. 0.0f) becomes a deflate block with the fixed Huffman code: the value once,
       then "copy 258 bytes from 1 (or 4) bytes back" as often as needed.
     - Everything else is stored as it is.  */
#ifndef BAMOS_ZNZ_RUNS_H
#define BAMOS_ZNZ_RUNS_H

#include <stddef.h>

struct znz_runs;

/* NULL if the file cannot be created. */
struct znz_runs *znz_runs_open(const char *path);
/* Number of bytes taken: size, or 0 if the file could not be written. */
size_t znz_runs_write(struct znz_runs *out, const void *data, size_t size);
/* Appends zeros (a seek forward in a file being written). 0 if it failed. */
int znz_runs_write_zeros(struct znz_runs *out, size_t size);
/* Number of bytes of content so far. */
size_t znz_runs_length(const struct znz_runs *out);
/* Completes the file and releases `out`. 0 if everything was written. */
int znz_runs_close(struct znz_runs *out);

#endif
