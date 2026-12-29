/** \file znzlib.c
    \brief Low level i/o interface to compressed and noncompressed files.
        Written by Mark Jenkinson, FMRIB

This library provides an interface to both compressed (gzip/zlib) and
uncompressed (normal) file IO.  The functions are written to have the
same interface as the standard file IO functions.

To use this library instead of normal file IO, the following changes
are required:
 - replace all instances of FILE* with znzFile
 - change the name of all function calls, replacing the initial character
   f with the znz  (e.g. fseek becomes znzseek)
   one exception is rewind() -> znzrewind()
 - add a third parameter to all calls to znzopen (previously fopen)
   that specifies whether to use compression (1) or not (0)
 - use znz_isnull rather than any (pointer == NULL) comparisons in the code
   for znzfile types (normally done after a return from znzopen)
 
NB: seeks for writable files with compression are quite restricted

 */

#include "znzlib.h"
#include "libdeflate.h"   /* [leukoquant] whole .gz files at once, faster than zlib */
#include "znz_runs.h"     /* [leukoquant] the fastest writer, for files that are read once */
#include <sys/stat.h>
#include <sys/time.h>
#include <unistd.h>

/*
znzlib.c  (zipped or non-zipped library)

*****            This code is released to the public domain.            *****

*****  Author: Mark Jenkinson, FMRIB Centre, University of Oxford       *****
*****  Date:   September 2004                                           *****

*****  Neither the FMRIB Centre, the University of Oxford, nor any of   *****
*****  its employees imply any warranty of usefulness of this software  *****
*****  for any purpose, and do not assume any liability for damages,    *****
*****  incidental or otherwise, caused by any use of this document.     *****

*/


#ifdef HAVE_ZLIB
/* [leukoquant] Diagnostic: with BAMOS_PROFILE set, closing a .gz file reports its size and the time spent on it. */
static double znz_seconds(void)
{
  struct timeval now;
  gettimeofday(&now, NULL);
  return (double) now.tv_sec + 1e-6 * (double) now.tv_usec;
}

static void znz_profile_open(znzFile file, const char *path)
{
  const char *wanted = getenv("BAMOS_PROFILE");
  if (file == NULL || wanted == NULL || wanted[0] == '\0') return;
  if ((file->profile_name = (char *) malloc(strlen(path) + 1)) != NULL) strcpy(file->profile_name, path);
}

static void znz_profile_close(znzFile file, double closing_seconds)
{
  if (file->profile_name == NULL) return;
  fprintf(stderr, "[bamos-gzip] %.3f s %.1f MB %s\n", file->profile_seconds + closing_seconds, file->profile_bytes * 1e-6,
          file->profile_name);
  free(file->profile_name);
}

/* ---- [leukoquant] fast write level and cache of the files read (see znzlib.h) ---- */

struct znz_cached {
  char *path;
  struct stat id;             /* the file this is the content of */
  char *data;                 /* the first `length` uncompressed bytes */
  size_t length, capacity;
  gzFile stream;              /* open while there may be more to read; NULL otherwise */
  int complete;               /* data holds the whole file */
  int whole_tried;            /* znz_cache_load_whole has been called */
  int users;                  /* znzFiles open on it */
  unsigned long last_use;
  struct znz_cached *next;
};

static int znz_write_level = 0;
static size_t znz_cache_max = 0;
static size_t znz_whole_max = 0;    /* znz_set_unpack_whole */
static unsigned long znz_cache_clock = 0;
static struct znz_cached *znz_cache = NULL;

void znz_set_write_level(int level) { znz_write_level = (level >= 1 && level <= 9) ? level : 0; }

static int znz_same_file(const struct stat *a, const struct stat *b)
{
  return a->st_dev == b->st_dev && a->st_ino == b->st_ino && a->st_size == b->st_size && a->st_mtime == b->st_mtime
#ifdef __linux__
         && a->st_mtim.tv_nsec == b->st_mtim.tv_nsec
#endif
         ;
}

/* Unlinks and releases an entry that nobody has open. */
static void znz_cache_drop(struct znz_cached *entry)
{
  struct znz_cached **link = &znz_cache;
  while (*link != entry) link = &(*link)->next;
  *link = entry->next;
  if (entry->stream != NULL) gzclose(entry->stream);
  free(entry->data);
  free(entry->path);
  free(entry);
}

/* Drops the entries larger than the cache that nobody has open (they were unpacked for one reader, see
   znz_set_unpack_whole), then the least recently used ones until the total is within the limit. */
static void znz_cache_trim(void)
{
  for (;;) {
    struct znz_cached *entry, *oldest = NULL;
    size_t total = 0;
    for (entry = znz_cache; entry != NULL; entry = entry->next) {
      if (entry->capacity > znz_cache_max) {
        if (entry->users == 0) break;
        continue;                                 /* its last reader releases it: no reason to drop the others */
      }
      total += entry->capacity;
      if (entry->users == 0 && (oldest == NULL || entry->last_use < oldest->last_use)) oldest = entry;
    }
    if (entry != NULL) oldest = entry;
    else if ((total <= znz_cache_max && znz_cache_max > 0) || oldest == NULL) return;
    znz_cache_drop(oldest);
  }
}

void znz_set_read_cache(size_t max_bytes)
{
  znz_cache_max = max_bytes;
  znz_cache_trim();
}

void znz_set_unpack_whole(size_t max_bytes) { znz_whole_max = max_bytes; }

/* Forgets the content of a file that is about to be written. An entry still open for reading is only renamed: its
   readers keep what they opened. */
static void znz_cache_forget(const char *path)
{
  struct znz_cached *entry = znz_cache, *next;
  for (; entry != NULL; entry = next) {
    next = entry->next;
    if (strcmp(entry->path, path) != 0) continue;
    if (entry->users == 0) znz_cache_drop(entry);
    else entry->path[0] = '\0';
  }
}

/* The entry of the file, new or existing; NULL if it cannot be opened. */
static struct znz_cached *znz_cache_open(const char *path)
{
  struct stat id;
  struct znz_cached *entry;
  if (stat(path, &id) != 0) return NULL;
  for (entry = znz_cache; entry != NULL; entry = entry->next)
    if (strcmp(entry->path, path) == 0 && znz_same_file(&entry->id, &id)) break;
  if (entry == NULL) {
    znz_cache_forget(path);                       /* the file changed since it was read */
    entry = (struct znz_cached *) calloc(1, sizeof(struct znz_cached));
    if (entry == NULL) return NULL;
    entry->path = (char *) malloc(strlen(path) + 1);
    entry->stream = gzopen(path, "rb");
    if (entry->path == NULL || entry->stream == NULL) {
      if (entry->stream != NULL) gzclose(entry->stream);
      free(entry->path);
      free(entry);
      return NULL;
    }
    strcpy(entry->path, path);
    entry->id = id;
    entry->next = znz_cache;
    znz_cache = entry;
  }
  entry->users++;
  entry->last_use = ++znz_cache_clock;
  return entry;
}

/* gzread for any size, from a given position; the number of bytes read. */
static size_t znz_stream_read(gzFile stream, size_t position, char *buf, size_t wanted)
{
  size_t done = 0;
  if ((size_t) gztell(stream) != position && gzseek(stream, (z_off_t) position, SEEK_SET) < 0) return 0;
  while (done < wanted) {
    const size_t piece = wanted - done > ((size_t)1 << 30) ? ((size_t)1 << 30) : wanted - done;
    const int got = gzread(stream, buf + done, (unsigned) piece);
    if (got <= 0) break;
    done += (size_t) got;
  }
  return done;
}

/* Reads the file with libdeflate, which is faster than zlib but only takes a whole file at once. Used for files made of
   one gzip member that fit in the cache or in znz_whole_max. In any other case, and if anything is wrong with the file, the entry is left
   as it was: the caller goes on with zlib, which reads the other files too and gives the usual errors. */
static void znz_cache_load_whole(struct znz_cached *entry)
{
  const size_t size = (size_t) entry->id.st_size;
  struct libdeflate_decompressor *decompressor = NULL;
  unsigned char *packed = NULL;
  char *data = NULL;
  size_t length, taken = 0;
  struct stat id;
  FILE *stream = fopen(entry->path, "rb");
  entry->whole_tried = 1;
  if (stream == NULL) return;
  if (fstat(fileno(stream), &id) != 0 || !znz_same_file(&entry->id, &id)) goto done;   /* replaced since it was opened */
  if (size < 18 || (packed = (unsigned char *) malloc(size)) == NULL) goto done;   /* 18: header and trailer of gzip */
  if (fread(packed, 1, size, stream) != size || packed[0] != 0x1f || packed[1] != 0x8b) goto done;
  /* The last 4 bytes are the length of the content (modulo 2^32: if it is larger, there is no room and this fails) */
  length = (size_t) packed[size - 4] | (size_t) packed[size - 3] << 8 | (size_t) packed[size - 2] << 16
           | (size_t) packed[size - 1] << 24;
  if (length < entry->length || length == 0
      || length > (znz_cache_max > znz_whole_max ? znz_cache_max : znz_whole_max)) goto done;
  if ((data = (char *) malloc(length)) == NULL || (decompressor = libdeflate_alloc_decompressor()) == NULL) goto done;
  /* Without a variable for the length, the content must fill `data` exactly; the checksum is tested too */
  if (libdeflate_gzip_decompress_ex(decompressor, packed, size, data, length, &taken, NULL) != LIBDEFLATE_SUCCESS
      || taken != size) goto done;
  free(entry->data);
  entry->data = data;
  data = NULL;
  entry->length = entry->capacity = length;
  entry->complete = 1;
  gzclose(entry->stream);
  entry->stream = NULL;
done:
  libdeflate_free_decompressor(decompressor);
  free(data);
  free(packed);
  fclose(stream);
}

/* Copies `wanted` bytes from the position of the file, reading what the cache does not hold yet. */
static size_t znz_cached_read(znzFile file, char *buf, size_t wanted)
{
  struct znz_cached *entry = file->cached;
  const size_t end = file->position + wanted;
  size_t got = 0;
  /* Not for a header alone: that needs the first bytes only */
  if (end > entry->length + ((size_t)1 << 16) && !entry->complete && !entry->whole_tried && entry->path[0] != '\0')
    znz_cache_load_whole(entry);
  if (end > entry->length && !entry->complete && end <= znz_cache_max) {
    if (end > entry->capacity) {
      char *larger = (char *) realloc(entry->data, end);
      if (larger != NULL) { entry->data = larger; entry->capacity = end; }
    }
    if (end <= entry->capacity) {
      const size_t missing = end - entry->length;
      const size_t added = znz_stream_read(entry->stream, entry->length, entry->data + entry->length, missing);
      entry->length += added;
      if (added < missing) {                      /* end of the file, or an error that a second read would meet too */
        entry->complete = 1;
        gzclose(entry->stream);
        entry->stream = NULL;
      }
    }
  }
  if (file->position < entry->length) {
    got = entry->length - file->position < wanted ? entry->length - file->position : wanted;
    memcpy(buf, entry->data + file->position, got);
  }
  if (got < wanted && !entry->complete)           /* too large to keep: straight to the caller */
    got += znz_stream_read(entry->stream, file->position + got, buf + got, wanted - got);
  file->position += got;
  if (got < wanted) file->past_end = 1;
  return got;
}

/* ---- [leukoquant] write-back (see znzlib.h) ---- */

struct znz_pending {
  char *path;
  char mode[16];              /* for gzopen, with the level */
  char *data;
  size_t length, capacity;
  struct znz_pending *next;   /* from the oldest to the latest */
};

/* Temporary files written for lack of room, to be removed at exit */
struct znz_name {
  struct znz_name *next;
  char path[1];               /* as long as needed */
};

static struct znz_name *znz_spilled = NULL;
static size_t znz_write_back_max = 0;
static struct znz_pending *znz_pending_files = NULL;

/* prefixes separated by commas */
static char *znz_temporary = NULL;
static char *znz_kept = NULL;

static void znz_set_prefixes(char **list, const char *prefixes)
{
  free(*list);
  *list = NULL;
  if (prefixes != NULL && (*list = (char *) malloc(strlen(prefixes) + 1)) != NULL) strcpy(*list, prefixes);
}

void znz_set_temporary(const char *prefixes) { znz_set_prefixes(&znz_temporary, prefixes); }
void znz_set_kept(const char *prefixes) { znz_set_prefixes(&znz_kept, prefixes); }

/* Whether the name of the file, without its folder, starts with one of the prefixes. */
static int znz_has_prefix(const char *path, const char *prefix)
{
  const char *slash = strrchr(path, '/'), *name = slash != NULL ? slash + 1 : path;
  while (prefix != NULL && *prefix != '\0') {
    const size_t length = strcspn(prefix, ",");
    if (length > 0 && strncmp(name, prefix, length) == 0) return 1;
    prefix += length;
    if (*prefix == ',') prefix++;
  }
  return 0;
}

int znz_is_temporary(const char *path) { return znz_has_prefix(path, znz_temporary); }

static void znz_pending_free(struct znz_pending *file)
{
  if (file == NULL) return;
  free(file->path);
  free(file->data);
  free(file);
}

/* Compresses the data with libdeflate and writes the file. 0 if everything was written, 1 if there is no memory for it
   (nothing is written then), -1 if the file could not be written. */
static int znz_pending_write_whole(const struct znz_pending *file)
{
  const char *digit = strpbrk(file->mode, "123456789");
  struct libdeflate_compressor *compressor = libdeflate_alloc_compressor(digit != NULL ? *digit - '0' : 6);
  const size_t bound = libdeflate_gzip_compress_bound(compressor, file->length);
  void *packed = compressor != NULL ? malloc(bound) : NULL;
  const size_t size = packed != NULL ? libdeflate_gzip_compress(compressor, file->data, file->length, packed, bound) : 0;
  int result = 1;
  if (size > 0) {
    FILE *stream = fopen(file->path, "wb");
    result = -1;
    if (stream != NULL) {
      const int written = fwrite(packed, 1, size, stream) == size;
      if (fclose(stream) == 0 && written) result = 0;
    }
  }
  free(packed);
  libdeflate_free_compressor(compressor);
  return result;
}

/* The same with the writer of znz_runs.h. 0 if everything was written, -1 if not. */
static int znz_pending_write_runs(const struct znz_pending *file)
{
  struct znz_runs *out = znz_runs_open(file->path);
  int written;
  if (out == NULL) return -1;
  written = znz_runs_write(out, file->data, file->length) == file->length;
  return znz_runs_close(out) == 0 && written ? 0 : -1;
}

/* Puts the content of a kept file in the read cache, so that the program can read back what it wrote without the file
   being compressed and read. 0 if that is not possible: it does not fit, or there is no memory for the copy. */
static int znz_pending_to_cache(const struct znz_pending *file)
{
  struct znz_cached *entry;
  struct stat id;
  if (file->length == 0 || file->length > znz_cache_max || stat(file->path, &id) != 0) return 0;
  for (entry = znz_cache; entry != NULL; entry = entry->next)
    if (strcmp(entry->path, file->path) == 0) return 1;      /* there already: opening it for writing would have dropped it */
  if ((entry = (struct znz_cached *) calloc(1, sizeof(struct znz_cached))) == NULL) return 0;
  entry->path = (char *) malloc(strlen(file->path) + 1);
  entry->data = (char *) malloc(file->length);
  if (entry->path == NULL || entry->data == NULL) {
    free(entry->path);
    free(entry->data);
    free(entry);
    return 0;
  }
  strcpy(entry->path, file->path);
  memcpy(entry->data, file->data, file->length);
  entry->length = entry->capacity = file->length;
  entry->complete = entry->whole_tried = 1;
  entry->id = id;                                 /* the empty file on disk: the entry is stale once that is written */
  entry->next = znz_cache;
  znz_cache = entry;
  return 1;
}

/* Compresses the data into the file. 0 if everything was written. */
static int znz_pending_write(const struct znz_pending *file)
{
  const double start = znz_seconds();
  const char *wanted = getenv("BAMOS_PROFILE");
  const int whole = strchr(file->mode, 'S') != NULL ? znz_pending_write_runs(file)
                    : file->length > 0 ? znz_pending_write_whole(file) : 1;
  size_t done = 0;
  gzFile stream;
  if (whole < 0) return -1;
  if (whole == 0) {
    if (wanted != NULL && wanted[0] != '\0')
      fprintf(stderr, "[bamos-gzip] %.3f s %.1f MB %s\n", znz_seconds() - start, (double) file->length * 1e-6, file->path);
    return 0;
  }
  stream = gzopen(file->path, file->mode);        /* no memory for the whole: piece by piece */
  if (stream == NULL) return -1;
  while (done < file->length) {
    const size_t piece = file->length - done > ((size_t)1 << 30) ? ((size_t)1 << 30) : file->length - done;
    const int put = gzwrite(stream, file->data + done, (unsigned) piece);
    if (put <= 0) break;
    done += (size_t) put;
  }
  if (gzclose(stream) != Z_OK || done < file->length) return -1;
  if (wanted != NULL && wanted[0] != '\0')
    fprintf(stderr, "[bamos-gzip] %.3f s %.1f MB %s\n", znz_seconds() - start, (double) file->length * 1e-6, file->path);
  return 0;
}

/* Unlinks the kept file of this path; NULL if there is none. */
static struct znz_pending *znz_pending_take(const char *path)
{
  struct znz_pending **link = &znz_pending_files, *found;
  while (*link != NULL && strcmp((*link)->path, path) != 0) link = &(*link)->next;
  found = *link;
  if (found != NULL) *link = found->next;
  return found;
}

/* Notes a temporary file that was written (more than once if it was written again: it is gone at the second). Without memory for the note the
   file stays on disk, which does no harm. */
static void znz_note_spilled(const char *path)
{
  struct znz_name *name = (struct znz_name *) malloc(sizeof(struct znz_name) + strlen(path));
  if (name == NULL) return;
  strcpy(name->path, path);
  name->next = znz_spilled;
  znz_spilled = name;
}

/* Writes the oldest files until at most max_bytes are kept, the temporary ones last: the others have to be written in
   any case. 0 if all of them could be written. */
static int znz_pending_flush(size_t max_bytes)
{
  int failed = 0;
  for (;;) {
    size_t total = 0;
    struct znz_pending *file = znz_pending_files;
    for (; file != NULL; file = file->next) total += file->capacity;
    if (znz_pending_files == NULL || total <= max_bytes) return failed;
    for (file = znz_pending_files; file != NULL && znz_is_temporary(file->path); file = file->next) ;
    file = znz_pending_take(file != NULL ? file->path : znz_pending_files->path);
    if (znz_pending_write(file) != 0) {
      fprintf(stderr, "** ERROR: failed to write %s\n", file->path);
      failed = 1;
    } else if (znz_is_temporary(file->path)) znz_note_spilled(file->path);
    znz_pending_free(file);
  }
}

static void znz_pending_at_exit(void)
{
  struct znz_pending *file = znz_pending_files, *next;
  for (; file != NULL; file = next) {             /* nobody will read these: no need to compress them */
    next = file->next;
    if (!znz_is_temporary(file->path)) continue;
    remove(file->path);                           /* the empty file made at opening */
    znz_pending_free(znz_pending_take(file->path));
  }
  while (znz_spilled != NULL) {
    struct znz_name *name = znz_spilled;
    znz_spilled = name->next;
    if (znz_is_temporary(name->path)) remove(name->path);   /* the setting may have changed since */
    free(name);
  }
  if (znz_pending_flush(0) != 0) {
    fflush(NULL);
    _exit(1);
  }
}

void znz_set_write_back(size_t max_bytes)
{
  static int registered = 0;
  if (max_bytes > 0 && !registered) registered = atexit(znz_pending_at_exit) == 0;
  znz_write_back_max = registered ? max_bytes : 0;
  if (znz_pending_flush(znz_write_back_max) != 0) exit(1);
}

/* Starts the content of a file; NULL if the file cannot be created. */
static struct znz_pending *znz_pending_open(const char *path, const char *mode)
{
  struct znz_pending *file;
  FILE *created = fopen(path, "wb");
  if (created == NULL) return NULL;
  fclose(created);
  file = (struct znz_pending *) calloc(1, sizeof(struct znz_pending));
  if (file == NULL || (file->path = (char *) malloc(strlen(path) + 1)) == NULL) { free(file); return NULL; }
  strcpy(file->path, path);
  strcpy(file->mode, mode);
  return file;
}

/* Appends; the number of bytes taken (0 without memory for them). */
static size_t znz_pending_append(struct znz_pending *file, const void *buf, size_t size)
{
  if (file->length + size > file->capacity) {
    size_t capacity = file->length == 0 ? size : file->length + size + file->length / 2;
    char *larger = (char *) realloc(file->data, capacity);
    if (larger == NULL) return 0;
    file->data = larger;
    file->capacity = capacity;
  }
  if (buf != NULL) memcpy(file->data + file->length, buf, size);
  else memset(file->data + file->length, 0, size);
  file->length += size;
  return size;
}

/* The content is complete: keep it. 0 unless making room failed. */
static int znz_pending_close(struct znz_pending *file)
{
  struct znz_pending **link = &znz_pending_files;
  while (*link != NULL) link = &(*link)->next;
  *link = file;
  return znz_pending_flush(znz_write_back_max);
}
#endif

/* Note extra argument (use_compression) where 
   use_compression==0 is no compression
   use_compression!=0 uses zlib (gzip) compression
*/

znzFile znzopen(const char *path, const char *mode, int use_compression)
{
  znzFile file;
  file = (znzFile) calloc(1,sizeof(struct znzptr));
  if( file == NULL ){
     fprintf(stderr,"** ERROR: znzopen failed to alloc znzptr\n");
     return NULL;
  }

  file->nzfptr = NULL;

#ifdef HAVE_ZLIB
  file->zfptr = NULL;

  if (use_compression) {
    char level_mode[16];
    file->withz = 1;
    if (strchr(mode, 'w') != NULL) {
      znz_cache_forget(path);
      if (strpbrk(mode, "0123456789S") == NULL && strlen(mode) + 2 <= sizeof(level_mode)) {
        if (znz_kept != NULL && !znz_has_prefix(path, znz_kept)) {
          sprintf(level_mode, "%sS", mode);       /* see znz_runs.h */
          mode = level_mode;
        } else if (znz_write_level > 0) {
          sprintf(level_mode, "%s%d", mode, znz_write_level);
          mode = level_mode;
        }
      }
      znz_pending_free(znz_pending_take(path));   /* replaced by what is written now */
      if (znz_write_back_max > 0 && strlen(mode) < sizeof(level_mode)) {
        if ((file->pending = znz_pending_open(path, mode)) == NULL) {
          free(file);
          file = NULL;
        }
        return file;
      }
      if (strchr(mode, 'S') != NULL) {
        if ((file->runs = znz_runs_open(path)) == NULL) {
          free(file);
          file = NULL;
        }
        znz_profile_open(file, path);
        return file;
      }
    } else if (znz_pending_files != NULL) {       /* about to be read: from the cache, or it has to be on disk */
      struct znz_pending *kept = znz_pending_files;
      while (kept != NULL && strcmp(kept->path, path) != 0) kept = kept->next;
      if (kept != NULL && mode[0] == 'r' && strchr(mode, '+') == NULL && znz_pending_to_cache(kept)) kept = NULL;
      if (kept != NULL) znz_pending_take(path);
      if (kept != NULL && znz_pending_write(kept) != 0) fprintf(stderr, "** ERROR: failed to write %s\n", path);
      znz_pending_free(kept);
    }
    if (strchr(mode, 'w') == NULL && znz_cache_max > 0 && mode[0] == 'r' && strchr(mode, '+') == NULL) {
      if ((file->cached = znz_cache_open(path)) == NULL) {
        free(file);
        file = NULL;
      }
      znz_profile_open(file, path);
      return file;
    }
    if((file->zfptr = gzopen(path,mode)) == NULL) {
        free(file);
        file = NULL;
    }
    znz_profile_open(file, path);
  } else {
#endif

    file->withz = 0;
    if((file->nzfptr = fopen(path,mode)) == NULL) {
      free(file);
      file = NULL;
    }

#ifdef HAVE_ZLIB
  }
#endif

  return file;
}


znzFile znzdopen(int fd, const char *mode, int use_compression)
{
  znzFile file;
  file = (znzFile) calloc(1,sizeof(struct znzptr));
  if( file == NULL ){
     fprintf(stderr,"** ERROR: znzdopen failed to alloc znzptr\n");
     return NULL;
  }
#ifdef HAVE_ZLIB
  if (use_compression) {
    file->withz = 1;
    file->zfptr = gzdopen(fd,mode);
    file->nzfptr = NULL;
  } else {
#endif
    file->withz = 0;
#ifdef HAVE_FDOPEN
    file->nzfptr = fdopen(fd,mode);
#endif
#ifdef HAVE_ZLIB
    file->zfptr = NULL;
  };
#endif
  return file;
}


int Xznzclose(znzFile * file)
{
  int retval = 0;
  if (*file!=NULL) {
#ifdef HAVE_ZLIB
    const double start = znz_seconds();
    if ((*file)->zfptr!=NULL)  { retval = gzclose((*file)->zfptr); }
    if ((*file)->pending!=NULL) { retval = znz_pending_close((*file)->pending); }
    if ((*file)->runs!=NULL) { retval = znz_runs_close((*file)->runs); }
    if ((*file)->cached!=NULL) { (*file)->cached->users--; znz_cache_trim(); }
    znz_profile_close(*file, znz_seconds() - start);
#endif
    if ((*file)->nzfptr!=NULL) { retval = fclose((*file)->nzfptr); }
                                                                                
    free(*file);
    *file = NULL;
  }
  return retval;
}


static size_t znzread_data(void* buf, size_t size, size_t nmemb, znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->cached!=NULL) return size == 0 ? 0 : znz_cached_read(file, (char *) buf, size*nmemb) / size;
  if (file->zfptr!=NULL) 
    return (size_t) (gzread(file->zfptr,buf,((int) size)*((int) nmemb)) / size);
#endif
  return fread(buf,size,nmemb,file->nzfptr);
}

size_t znzread(void* buf, size_t size, size_t nmemb, znzFile file)
{
#ifdef HAVE_ZLIB
  if (file!=NULL && file->profile_name!=NULL) {
    const double start = znz_seconds();
    const size_t got = znzread_data(buf, size, nmemb, file);
    file->profile_seconds += znz_seconds() - start;
    file->profile_bytes += (double) got * (double) size;
    return got;
  }
#endif
  return znzread_data(buf, size, nmemb, file);
}

static size_t znzwrite_data(const void* buf, size_t size, size_t nmemb, znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->pending!=NULL) return size == 0 ? 0 : znz_pending_append(file->pending, buf, size*nmemb) / size;
  if (file->runs!=NULL) return size == 0 ? 0 : znz_runs_write(file->runs, buf, size*nmemb) / size;
  if (file->zfptr!=NULL)
      {
      /*  NOTE:  We must typecast const away from the buffer because
          gzwrite does not have complete const specification */
    return (size_t) ( gzwrite(file->zfptr,(void *)buf,size*nmemb) / size );
      }
#endif
  return fwrite(buf,size,nmemb,file->nzfptr);
}

size_t znzwrite(const void* buf, size_t size, size_t nmemb, znzFile file)
{
#ifdef HAVE_ZLIB
  if (file!=NULL && file->profile_name!=NULL) {
    const double start = znz_seconds();
    const size_t put = znzwrite_data(buf, size, nmemb, file);
    file->profile_seconds += znz_seconds() - start;
    file->profile_bytes += (double) put * (double) size;
    return put;
  }
#endif
  return znzwrite_data(buf, size, nmemb, file);
}

long znzseek(znzFile file, long offset, int whence)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->pending!=NULL) {                      /* as gzseek: forward only, over zeros */
    if (whence == SEEK_CUR) offset += (long) file->pending->length;
    else if (whence != SEEK_SET) return -1;
    if (offset < (long) file->pending->length) return -1;
    if ((size_t) offset > file->pending->length
        && znz_pending_append(file->pending, NULL, (size_t) offset - file->pending->length) == 0) return -1;
    return offset;
  }
  if (file->runs!=NULL) {                         /* the same */
    const long length = (long) znz_runs_length(file->runs);
    if (whence == SEEK_CUR) offset += length;
    else if (whence != SEEK_SET) return -1;
    if (offset < length || !znz_runs_write_zeros(file->runs, (size_t) (offset - length))) return -1;
    return offset;
  }
  if (file->cached!=NULL) {
    if (whence == SEEK_CUR) offset += (long) file->position;
    else if (whence != SEEK_SET) return -1;       /* as gzseek: the size is not known */
    if (offset < 0) return -1;
    file->position = (size_t) offset;
    file->past_end = 0;
    return offset;
  }
  if (file->zfptr!=NULL) return (long) gzseek(file->zfptr,offset,whence);
#endif
  return fseek(file->nzfptr,offset,whence);
}

int znzrewind(znzFile stream)
{
  if (stream==NULL) { return 0; }
#ifdef HAVE_ZLIB
  /* On some systems, gzrewind() fails for uncompressed files.
     Use gzseek(), instead.               10, May 2005 [rickr]

     if (stream->zfptr!=NULL) return gzrewind(stream->zfptr);
  */

  if (stream->cached!=NULL) return (int)znzseek(stream, 0L, SEEK_SET);
  if (stream->zfptr!=NULL) return (int)gzseek(stream->zfptr, 0L, SEEK_SET);
#endif
  rewind(stream->nzfptr);
  return 0;
}

long znztell(znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->pending!=NULL) return (long) file->pending->length;
  if (file->runs!=NULL) return (long) znz_runs_length(file->runs);
  if (file->cached!=NULL) return (long) file->position;
  if (file->zfptr!=NULL) return (long) gztell(file->zfptr);
#endif
  return ftell(file->nzfptr);
}

int znzputs(const char * str, znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->pending!=NULL) return (int) znz_pending_append(file->pending, str, strlen(str));
  if (file->runs!=NULL) return (int) znz_runs_write(file->runs, str, strlen(str));
  if (file->zfptr!=NULL) return gzputs(file->zfptr,str);
#endif
  return fputs(str,file->nzfptr);
}


char * znzgets(char* str, int size, znzFile file)
{
  if (file==NULL) { return NULL; }
#ifdef HAVE_ZLIB
  if (file->cached!=NULL) {                       /* up to size-1 characters or the end of the line, as fgets */
    int n = 0;
    while (n < size - 1 && znz_cached_read(file, str + n, 1) == 1)
      if (str[n++] == '\n') break;
    if (n == 0) return NULL;
    str[n] = '\0';
    return str;
  }
  if (file->zfptr!=NULL) return gzgets(file->zfptr,str,size);
#endif
  return fgets(str,size,file->nzfptr);
}


int znzflush(znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->pending!=NULL || file->runs!=NULL) return 0;
  if (file->zfptr!=NULL) return gzflush(file->zfptr,Z_SYNC_FLUSH);
#endif
  return fflush(file->nzfptr);
}


int znzeof(znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->cached!=NULL) return file->past_end;
  if (file->zfptr!=NULL) return gzeof(file->zfptr);
#endif
  return feof(file->nzfptr);
}


int znzputc(int c, znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->pending!=NULL) {
    const char byte = (char) c;
    return znz_pending_append(file->pending, &byte, 1) == 1 ? (int) (unsigned char) byte : -1;
  }
  if (file->runs!=NULL) {
    const char byte = (char) c;
    return znz_runs_write(file->runs, &byte, 1) == 1 ? (int) (unsigned char) byte : -1;
  }
  if (file->zfptr!=NULL) return gzputc(file->zfptr,c);
#endif
  return fputc(c,file->nzfptr);
}


int znzgetc(znzFile file)
{
  if (file==NULL) { return 0; }
#ifdef HAVE_ZLIB
  if (file->cached!=NULL) {
    unsigned char c;
    return znz_cached_read(file, (char *) &c, 1) == 1 ? (int) c : -1;
  }
  if (file->zfptr!=NULL) return gzgetc(file->zfptr);
#endif
  return fgetc(file->nzfptr);
}

#if !defined (WIN32)
int znzprintf(znzFile stream, const char *format, ...)
{
  int retval=0;
  char *tmpstr;
  va_list va;
  if (stream==NULL) { return 0; }
  va_start(va, format);
#ifdef HAVE_ZLIB
  if (stream->zfptr!=NULL || stream->pending!=NULL || stream->runs!=NULL) {
    int size;  /* local to HAVE_ZLIB block */
    size = strlen(format) + 1000000;  /* overkill I hope */
    tmpstr = (char *)calloc(1, size);
    if( tmpstr == NULL ){
       fprintf(stderr,"** ERROR: znzprintf failed to alloc %d bytes\n", size);
       return retval;
    }
    vsprintf(tmpstr,format,va);
    retval = stream->pending != NULL ? (int) znz_pending_append(stream->pending, tmpstr, strlen(tmpstr))
             : stream->runs != NULL ? (int) znz_runs_write(stream->runs, tmpstr, strlen(tmpstr))
                                     : gzprintf(stream->zfptr,"%s",tmpstr);
    free(tmpstr);
  } else 
#endif
  {
   retval=vfprintf(stream->nzfptr,format,va);
  }
  va_end(va);
  return retval;
}

#endif

