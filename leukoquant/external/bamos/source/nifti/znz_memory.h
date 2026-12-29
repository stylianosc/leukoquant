/* [leukoquant] The settings of znzlib.c that znzlib.h of other projects does not have, on their own so that a program built
   with another znzlib.h can use them (seg_maths of LeukoQuant is). */
#ifndef BAMOS_ZNZ_MEMORY_H
#define BAMOS_ZNZ_MEMORY_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* [leukoquant] Two settings for a program that spends its time in gzip. Both are off by default and neither changes
   what a reader sees. Not thread-safe: for programs that read and write their images from one thread.

   znz_set_write_level: zlib level (1 fastest ... 9 smallest) of the .gz files opened for writing without a level in
   the mode; 0 is the zlib default (6).

   znz_set_read_cache: keeps the uncompressed data of the .gz files read, up to max_bytes in total (least recently
   used dropped first), so that reading a file again costs a copy. A file that changed on disk is read again.
   0 turns the cache off and releases it. */
void znz_set_write_level(int level);
void znz_set_read_cache(size_t max_bytes);

/* [leukoquant] With the read cache: files of up to max_bytes are unpacked at once with libdeflate, three times faster than
   zlib, also if they are larger than the cache; such a file is released when its last reader closes it. While it is read
   the program holds it twice. 0, the default: only the files that fit in the cache. */
void znz_set_unpack_whole(size_t max_bytes);

/* [leukoquant] Write-back, for a program that writes some files several times or reads them back: the .gz files written
   are kept uncompressed, up to max_bytes in total, and compressed when room is needed (oldest first) or at normal exit.
   A file written again before that is compressed once, with its last content. One that is read before that comes from
   memory if the read cache is on and has room for it, and is written first otherwise. The file is created (empty) at
   once, so a path that cannot be written fails at opening, as without write-back. If a kept file cannot be written at
   exit, the program ends with an error message and exit status 1. A program killed by a signal leaves the files still
   kept empty. 0 writes everything now and turns this off. Not thread-safe. */
void znz_set_write_back(size_t max_bytes);

/* [leukoquant] Files that nobody reads after the program: those whose name (without its folder) starts with one of the
   prefixes, separated by commas. With write-back, a kept file of this kind is removed at normal exit instead of being
   compressed. It is still written if the program reads it without the read cache, or if the other kept files do not
   leave room for it; in the second case it is removed at normal exit too. NULL or "" for none, the default. */
void znz_set_temporary(const char *prefixes);

/* [leukoquant] Whether the name of this file starts with one of the prefixes of znz_set_temporary: a program can then skip
   the work for an image that nobody reads. */
int znz_is_temporary(const char *path);

/* [leukoquant] For a program that is one step of a pipeline: the .gz files whose names (without the folder) start with one
   of these prefixes, separated by commas, are kept and are compressed as usual. All others are only read by the next
   steps, so they are written with the fast writer of znz_runs.h, unless the mode has a level: larger files with the
   same content. NULL, the default: all files are compressed as usual; "" : none is kept. */
void znz_set_kept(const char *prefixes);

#ifdef __cplusplus
}
#endif

#endif /* BAMOS_ZNZ_MEMORY_H */
