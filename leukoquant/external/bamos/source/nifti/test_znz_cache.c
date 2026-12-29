/* [leukoquant] Test: a file read through the znzlib cache gives the bytes of a plain read, whatever the order of the
   reads, seeks and re-openings, after the file is overwritten, and when it does not fit. Usage: test_znz_cache <dir> */
#include "znzlib.h"
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

static int failures = 0, checks = 0;
static void check(int pass, const char *what) { checks++; if (!pass) { failures++; printf("FAIL: %s\n", what); } }

static void write_file(const char *path, const char *data, size_t size)
{
  znzFile f = znzopen(path, "wb", 1);
  check(znzwrite(data, 1, size, f) == size, "write");
  check(znzclose(f) == 0, "close after writing");
}

/* Header then data, as nifti_image_read does it (two openings), then pieces at random places */
static void compare(const char *path, const char *data, size_t size, const char *what)
{
  char *buf = (char *) malloc(size + 10), header[348];
  int k;
  znzFile f = znzopen(path, "rb", 1);
  check(znzread(header, 1, 348, f) == 348 && memcmp(header, data, 348) == 0, what);
  znzclose(f);
  f = znzopen(path, "rb", 1);
  check(znzseek(f, 352, SEEK_SET) == 352, what);
  check(znzread(buf, 4, (size - 352) / 4, f) == (size - 352) / 4 && memcmp(buf, data + 352, (size - 352) / 4 * 4) == 0, what);
  for (k = 0; k < 20; k++) {
    const size_t at = (size_t) rand() % size, n = (size_t) rand() % 5000, left = size - at < n ? size - at : n;
    znzseek(f, (long) at, SEEK_SET);
    check(znzread(buf, 1, n, f) == left && memcmp(buf, data + at, left) == 0, what);
    check(znztell(f) == (long) (at + left), what);
  }
  znzseek(f, (long) size - 3, SEEK_SET);
  check(znzgetc(f) == (unsigned char) data[size - 3] && !znzeof(f), what);
  check(znzread(buf, 1, 10, f) == 2 && znzeof(f) && znzgetc(f) == -1, what);
  znzclose(f);
  free(buf);
}

/* Writes raw bytes, then reads the file through the cache and with zlib alone: the same bytes, as many of them */
static void compare_raw(const char *path, const char *raw, size_t raw_size, size_t room, const char *what)
{
  char *expected = (char *) calloc(1, room), *got = (char *) calloc(1, room);
  FILE *h = fopen(path, "wb");
  gzFile plain;
  znzFile f;
  size_t n_got, n_expected = 0;
  int n;
  check(h != NULL && fwrite(raw, 1, raw_size, h) == raw_size && fclose(h) == 0, what);
  plain = gzopen(path, "rb");
  /* in pieces: after an error zlib gives what came before it in earlier calls */
  while (n_expected < room && (n = gzread(plain, expected + n_expected, 1000)) > 0) n_expected += (size_t) n;
  gzclose(plain);
  znz_set_read_cache(0);                          /* forgets the file before */
  znz_set_read_cache(100000000);
  f = znzopen(path, "rb", 1);
  n_got = znzread(got, 1, room, f);
  /* A damaged file: the last piece may differ in length, but not in content */
  check(n_got <= n_expected && n_expected - n_got <= 1000 && memcmp(got, expected, n_got) == 0, what);
  check(znzeof(f), what);
  znzclose(f);
  znz_set_read_cache(0);
  free(expected);
  free(got);
}

static size_t read_raw(const char *path, char *raw, size_t room)
{
  FILE *h = fopen(path, "rb");
  const size_t size = h != NULL ? fread(raw, 1, room, h) : 0;
  if (h != NULL) fclose(h);
  return size;
}

/* Writes the data in pieces with the writer of znz_runs.h, then reads it with zlib alone and through the cache */
static void check_runs(const char *path, const char *data, size_t size, size_t piece, const char *what)
{
  char *got = (char *) malloc(size + 10);
  size_t done;
  gzFile plain;
  znzFile f = znzopen(path, "wbS", 1);
  for (done = 0; done < size; done += piece) {
    const size_t n = size - done < piece ? size - done : piece;
    check(znzwrite(data + done, 1, n, f) == n, what);
  }
  check(znztell(f) == (long) size, what);
  check(znzclose(f) == 0, what);
  plain = gzopen(path, "rb");
  check(gzread(plain, got, (unsigned) (size + 10)) == (int) size && memcmp(got, data, size) == 0, what);
  check(!gzdirect(plain), what);                  /* zlib took it for a gzip file */
  check(gzclose(plain) == Z_OK, what);            /* complete, with the right checksum and length */
  znz_set_read_cache(100000000);
  f = znzopen(path, "rb", 1);
  check(znzread(got, 1, size + 10, f) == size && memcmp(got, data, size) == 0, what);
  znzclose(f);
  znz_set_read_cache(0);
  free(got);
}

/* The writer of znz_runs.h: runs of every period, length and alignment, next to each other and to noise */
static void test_runs(const char *folder)
{
  const size_t room = 3000000;
  char *data = (char *) malloc(room), path[4096], command[5000];
  float one_value = 0.1f;
  size_t k, n;
  int round;
  struct stat id;
  znzFile f;
  sprintf(path, "%s/znz_runs.nii.gz", folder);
  check_runs(path, data, 0, 1, "runs: empty file");
  for (n = 1; n < 40; n++) { memset(data, 7, n); check_runs(path, data, n, n, "runs: short file"); }
  /* around the lengths where the blocks and the matches change */
  for (n = 250; n < 1300; n += 3) {
    for (k = 0; k < 3000; k++) data[k] = (char) rand();
    for (k = 0; k < n; k++) data[1001 + k] = (n & 1) ? 0 : ((const char *) &one_value)[k % 4];
    check_runs(path, data, 3000, 3000, "runs: one run in noise");
  }
  for (round = 0; round < 60; round++) {
    size_t length = 0;
    const size_t size = 1 + (size_t) rand() % room;
    while (length < size) {
      const int kind = rand() % 5;
      const size_t most = rand() % 8 ? 2000 : 300000;
      n = 1 + (size_t) rand() % most;
      if (n > size - length) n = size - length;
      if (kind == 0) memset(data + length, 0, n);
      else if (kind == 1) memset(data + length, rand(), n);          /* literals of 8 and of 9 bits */
      else if (kind == 2) { char v[4]; for (k = 0; k < 4; k++) v[k] = (char) rand(); for (k = 0; k < n; k++) data[length + k] = v[k % 4]; }
      else if (kind == 3) for (k = 0; k < n; k++) data[length + k] = (char) rand();
      else for (k = 0; k < n; k++) data[length + k] = (char) (k % 3);                         /* a period it does not use */
      length += n;
    }
    check_runs(path, data, size, round % 3 == 0 ? size : 1 + (size_t) rand() % 100000, "runs: random mixture");
  }
  sprintf(command, "gzip -t '%s'", path);
  check(system(command) == 0, "runs: gzip -t");
  memset(data, 0, room);
  check_runs(path, data, room, room, "runs: zeros");
  check(stat(path, &id) == 0 && (size_t) id.st_size < room / 100, "runs: zeros take little space");
  /* the other calls, and the level of the program does not replace the 'S' of the mode */
  znz_set_write_level(1);
  f = znzopen(path, "wbS", 1);
  check(znzputs("ab", f) == 2 && znzputc('c', f) == 'c' && znzseek(f, 10000, SEEK_SET) == 10000 && znzseek(f, 5, SEEK_SET) == -1
        && znzseek(f, 1, SEEK_CUR) == 10001 && znzprintf(f, "%d", 42) == 2, "runs: other calls");
  check(znzclose(f) == 0, "runs: other calls");
  znz_set_write_level(0);
  f = znzopen(path, "rb", 1);
  memset(data, 1, 10010);
  check(znzread(data, 1, 10010, f) == 10003 && memcmp(data, "abc", 3) == 0 && memcmp(data + 10001, "42", 2) == 0, "runs: other calls");
  for (k = 3; k < 10001 && data[k] == 0; k++) ;
  check(k == 10001, "runs: zeros of a seek");
  znzclose(f);
  /* znz_set_kept: only the other files are written this way, with a level in the mode neither */
  for (k = 0; k < 3; k++) {
    struct stat with_level;
    znz_set_kept(k == 0 ? "" : k == 1 ? "Other,znz_ru" : NULL);
    write_file(path, data, 10000);                /* a run and a few bytes: zlib writes a smaller file */
    check(stat(path, &id) == 0, "kept files");
    f = znzopen(path, "wb6", 1);
    check(znzwrite(data, 1, 10000, f) == 10000 && znzclose(f) == 0 && stat(path, &with_level) == 0, "kept files");
    check((id.st_size != with_level.st_size) == (k == 0), "kept files");
    compare(path, data, 10000, "kept files");
  }
  znz_set_temporary("znz_ru,b");
  check(znz_is_temporary(path) && znz_is_temporary("/a/bc") && !znz_is_temporary("/b/ac"), "names of temporary files");
  znz_set_temporary(NULL);
  check(!znz_is_temporary(path), "names of temporary files");
  /* with write-back */
  znz_set_write_back(100000000);
  f = znzopen(path, "wbS", 1);
  for (k = 0; k < 500000; k++) data[k] = (char) (k < 1000 ? rand() : 0);
  check(znzwrite(data, 1, 500000, f) == 500000 && znzclose(f) == 0, "runs: write-back");
  znz_set_write_back(0);
  compare(path, data, 500000, "runs: write-back");
  check(znz_isnull(znzopen("/nonexistent/file.gz", "wbS", 1)), "runs: path that cannot be written");
  remove(path);
  free(data);
}

int main(int argc, char **argv)
{
  const size_t size = 700001;
  char *a = (char *) malloc(size), *b = (char *) malloc(size), *c = (char *) malloc(size), path_a[4096], path_b[4096], line[64];
  size_t i, limit;
  znzFile f, g;
  gzFile plain;
  FILE *h;
  if (argc < 2) return 2;
  sprintf(path_a, "%s/znz_cache_a.gz", argv[1]);
  sprintf(path_b, "%s/znz_cache_b.gz", argv[1]);
  for (i = 0; i < size; i++) { a[i] = (char) (rand() % 7 ? 0 : rand()); b[i] = (char) (i % 251); }
  /* no cache; a cache for both files; for one; too small for any; each without and with write-back */
  for (limit = 0; limit < 8; limit++) {
    static const size_t limits[4] = {0, 10000000, 800000, 1000};
    znz_set_read_cache(limits[limit % 4]);
    znz_set_write_back(limit < 4 ? 0 : limits[(limit + 1) % 4]);
    znz_set_write_level(limit % 2 ? 1 : 0);
    write_file(path_a, a, size);
    write_file(path_b, b, size);
    compare(path_a, a, size, "first read");
    compare(path_b, b, size, "second file");
    compare(path_a, a, size, "read again");
    write_file(path_a, b, size);                  /* same size, same second: only the forgetting tells them apart */
    compare(path_a, b, size, "read after overwriting");
  }
  /* write-back: the file on disk is empty until it is flushed, then holds the last content, with the skipped zeros */
  znz_set_write_back(10000000);
  write_file(path_b, b, size);
  f = znzopen(path_b, "wb", 1);
  znzwrite(a, 1, 348, f);
  check(znzseek(f, 352, SEEK_SET) == 352 && znztell(f) == 352, "seek forward while writing");
  znzwrite(a + 352, 1, size - 352, f);
  znzclose(f);
  h = fopen(path_b, "rb");
  check(h != NULL && fgetc(h) == EOF, "not written yet");
  fclose(h);
  znz_set_write_back(0);
  plain = gzopen(path_b, "rb");
  check((size_t) gzread(plain, c, (unsigned) size) == size && memcmp(c, a, 348) == 0
        && c[348] == 0 && c[349] == 0 && c[350] == 0 && c[351] == 0 && memcmp(c + 352, a + 352, size - 352) == 0,
        "flushed content");
  gzclose(plain);
  znz_set_write_back(10000000);
  check(znz_isnull(znzopen("/nonexistent/file.gz", "wb", 1)), "path that cannot be written");
  znz_set_write_back(0);
  /* files that libdeflate does not take whole, against zlib */
  {
    char *raw = (char *) malloc(4 * size);
    size_t first, both;
    write_file(path_a, a, size);
    write_file(path_b, b, size);
    first = read_raw(path_a, raw, 2 * size);
    both = first + read_raw(path_b, raw + first, 2 * size);
    compare_raw(path_a, raw, first, 3 * size, "one member");
    compare_raw(path_a, raw, both, 3 * size, "two members");
    compare_raw(path_a, raw, first - 1000, 3 * size, "truncated");
    compare_raw(path_a, a, size, 3 * size, "not compressed");
    memset(raw + first, 0, 512);
    compare_raw(path_a, raw, first + 512, 3 * size, "zeros after the member");
    raw[first / 2] ^= 0x55;
    compare_raw(path_a, raw, first, 3 * size, "damaged");
    raw[first / 2] ^= 0x55;
    raw[first - 6] ^= 0x55;
    compare_raw(path_a, raw, first, 3 * size, "wrong checksum");
    free(raw);
    write_file(path_a, b, size);                  /* a good file again for the checks below */
  }
  /* temporary files: kept out of the way of the others, written when read or when there is no room, removed at exit */
  {
    char names[3][1024];
    const char *base[3] = {"Tmp_one.nii.gz", "KeepTmp_.nii.gz", "Other_x.nii.gz"};
    int k, status = -1;
    pid_t child;
    struct stat id;
    for (k = 0; k < 3; k++) sprintf(names[k], "%s/%s", argv[1], base[k]);
    fflush(NULL);
    child = fork();
    if (child == 0) {
      failures = 0;
      znz_set_write_back(3 * size);
      znz_set_temporary("Nothing,Tmp_,,Other");
      write_file(names[0], a, size);
      write_file(names[1], b, size);
      write_file(names[2], b, size);
      check(stat(names[0], &id) == 0 && id.st_size == 0, "temporary file not written yet");
      compare(names[2], b, size, "temporary file read by the program");
      write_file(names[2], a, size);
      znz_set_write_back(size + size / 2);        /* room for one: the temporary ones are written last */
      check(stat(names[1], &id) == 0 && id.st_size > 0, "the others are written first");
      check(stat(names[0], &id) == 0 && id.st_size > 0, "no room: the oldest temporary file is written");
      compare(names[0], a, size, "temporary file written for lack of room, read back");
      check(stat(names[2], &id) == 0 && id.st_size == 0, "the last one is kept");
      exit(failures != 0);
    }
    check(child > 0 && waitpid(child, &status, 0) == child && WIFEXITED(status) && WEXITSTATUS(status) == 0, "temporary files");
    check(stat(names[0], &id) != 0, "temporary file written for lack of room, removed at exit");
    compare(names[1], b, size, "file whose name has the prefix elsewhere");
    check(stat(names[2], &id) != 0, "temporary file removed at exit");
    remove(names[1]);
  }
  /* write-back and read cache together: a file is read back from memory, with its last content, and reaches the disk */
  {
    struct stat id;
    int k;
    znz_set_read_cache(10000000);
    znz_set_write_back(10000000);
    for (k = 0; k < 3; k++) {
      const char *data = k % 2 ? b : a;
      write_file(path_a, data, size);
      compare(path_a, data, size, "read back from memory");
      compare(path_a, data, size, "read back from memory again");
      check(stat(path_a, &id) == 0 && id.st_size == 0, "read back without writing the file");
    }
    f = znzopen(path_a, "rb", 1);
    write_file(path_a, b, size);                  /* a reader keeps what it opened */
    check(znzread(c, 1, size, f) == size && memcmp(c, a, size) == 0, "reader during overwriting");
    znzclose(f);
    compare(path_a, b, size, "read back after overwriting under a reader");
    znz_set_write_back(0);
    check(stat(path_a, &id) == 0 && id.st_size > 0, "written in the end");
    compare(path_a, b, size, "read back after writing");
    znz_set_read_cache(0);
    compare(path_a, b, size, "read back from the disk");
    write_file(path_a, b, size);
  }
  /* a file larger than the cache, unpacked at once: the same bytes, released at closing, and the small one stays */
  {
    char small[1000];
    struct stat id;
    FILE *stream;
    memcpy(small, a, sizeof(small));
    znz_set_read_cache(2000);
    znz_set_unpack_whole(size);
    write_file(path_b, small, sizeof(small));
    f = znzopen(path_b, "rb", 1);
    check(znzread(c, 1, sizeof(small), f) == sizeof(small), "small file");
    znzclose(f);
    compare(path_a, b, size, "file larger than the cache");
    f = znzopen(path_a, "rb", 1);
    g = znzopen(path_a, "rb", 1);
    check(znzread(c, 1, size, f) == size && memcmp(c, b, size) == 0, "larger file, first of two readers");
    znzclose(f);
    check(znzread(c, 1, size, g) == size && memcmp(c, b, size) == 0, "larger file, second reader after the first closed");
    znzclose(g);
    /* Whether a file is still in memory: damage its bytes on disk without changing its size or time */
    for (i = 0; i < 2; i++) {
      const char *path = i == 0 ? path_a : path_b;
      const size_t whole = i == 0 ? size : sizeof(small);
      struct timespec times[2];
      check(stat(path, &id) == 0, "damage");
#ifdef __APPLE__
      times[0] = times[1] = id.st_mtimespec;
#else
      times[0] = times[1] = id.st_mtim;
#endif
      stream = fopen(path, "r+b");
      fputc(0, stream);                           /* no gzip file any more: zlib gives the raw bytes */
      fclose(stream);
      check(utimensat(AT_FDCWD, path, times, 0) == 0, "damage");
      f = znzopen(path, "rb", 1);
      memset(c, 1, whole);
      znzread(c, 1, whole, f);
      znzclose(f);
      check((memcmp(c, i == 0 ? b : small, whole) == 0) == (i == 1), i == 0 ? "larger file released" : "small file kept");
    }
    znz_set_unpack_whole(0);
    znz_set_read_cache(0);
    write_file(path_a, b, size);
  }
  /* two readers of one file at different places */
  znz_set_read_cache(10000000);
  f = znzopen(path_a, "rb", 1);
  g = znzopen(path_a, "rb", 1);
  znzseek(f, 1000, SEEK_SET);
  check(znzgetc(f) == (unsigned char) b[1000] && znzgetc(g) == (unsigned char) b[0], "two readers");
  znzclose(f);
  znzclose(g);
  f = znzopen(path_b, "wb", 1);
  znzputs("first line\nsecond\n", f);
  znzclose(f);
  f = znzopen(path_b, "rb", 1);
  check(znzgets(line, 64, f) != NULL && strcmp(line, "first line\n") == 0, "gets");
  check(znzgets(line, 4, f) != NULL && strcmp(line, "sec") == 0, "gets, short buffer");
  znzclose(f);
  remove(path_b);
  check(znz_isnull(znzopen(path_b, "rb", 1)), "missing file");
  remove(path_a);
  znz_set_read_cache(0);
  test_runs(argv[1]);
  free(a);
  free(b);
  free(c);
  printf("%d checks, %d failures\n", checks, failures);
  return failures != 0;
}
