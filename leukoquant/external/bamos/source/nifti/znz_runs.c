/* [leukoquant] See znz_runs.h. */
#include "znz_runs.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "libdeflate.h"

enum {
  BUFFER_SIZE = 1 << 18,
  MAX_STORED = 65535,     /* the most that one stored block holds */
  MAX_MATCH = 258,        /* the most that one deflate match copies */
  PROBE_STEP = 128,       /* distance of the places where a run is looked for */
  MIN_RUN = 300           /* shorter runs are stored: a block for them saves nothing. Must be > PROBE_STEP + 12, so
                             that a probe always falls into a run that is long enough */
};

struct znz_runs {
  FILE *stream;
  uint32_t crc;
  size_t length;          /* bytes of content */
  uint64_t bits;          /* bits not yet in the buffer, the first one lowest, as deflate wants them */
  int bit_count;          /* less than 8 between the calls of put_bits */
  int failed;
  size_t used;
  unsigned char buffer[BUFFER_SIZE];
};

static void flush_buffer(struct znz_runs *out)
{
  if (out->used > 0 && fwrite(out->buffer, 1, out->used, out->stream) != out->used) out->failed = 1;
  out->used = 0;
}

/* count <= 32 */
static void put_bits(struct znz_runs *out, uint32_t value, int count)
{
  out->bits |= (uint64_t) value << out->bit_count;
  out->bit_count += count;
  while (out->bit_count >= 8) {
    if (out->used == BUFFER_SIZE) flush_buffer(out);
    out->buffer[out->used++] = (unsigned char) out->bits;
    out->bits >>= 8;
    out->bit_count -= 8;
  }
}

static void put_bytes(struct znz_runs *out, const unsigned char *data, size_t size)
{
  if (size > BUFFER_SIZE - out->used) flush_buffer(out);
  if (size > BUFFER_SIZE) {
    if (fwrite(data, 1, size, out->stream) != size) out->failed = 1;
    return;
  }
  memcpy(out->buffer + out->used, data, size);
  out->used += size;
}

/* Block of type 0: 3 bits (last block or not, type), padding to a full byte, length, its complement, the bytes */
static void put_stored_block(struct znz_runs *out, const unsigned char *data, size_t size, int last)
{
  put_bits(out, last ? 1 : 0, 3);
  if (out->bit_count > 0) put_bits(out, 0, 8 - out->bit_count);
  put_bits(out, (uint32_t) size | (uint32_t) (size ^ 0xffff) << 16, 32);
  put_bytes(out, data, size);
}

static void put_stored(struct znz_runs *out, const unsigned char *data, size_t size)
{
  while (size > 0) {
    const size_t piece = size < MAX_STORED ? size : MAX_STORED;
    put_stored_block(out, data, piece, 0);
    data += piece;
    size -= piece;
  }
}

/* Huffman codes are sent from their highest bit on, unlike all other numbers of deflate */
static uint32_t reversed(uint32_t code, int count)
{
  uint32_t result = 0;
  for (; count > 0; count--, code >>= 1) result = result << 1 | (code & 1);
  return result;
}

static void put_literal(struct znz_runs *out, unsigned char byte)
{
  if (byte < 144) put_bits(out, reversed(0x30u + byte, 8), 8);
  else put_bits(out, reversed(0x190u + byte - 144u, 9), 9);
}

/* Block of type 1 (fixed Huffman code) for the start of a run; the number of bytes it covers. The few bytes left at the
   end of the run are not in it. */
static size_t put_run(struct znz_runs *out, const unsigned char *data, size_t size)
{
  const int one_byte = data[0] == data[1] && data[0] == data[2] && data[0] == data[3];
  const size_t period = one_byte ? 1 : 4, matches = (size - period) / MAX_MATCH;
  /* length 258: symbol 285, code 11000101; distance 1: code 00000, distance 4: code 00011 */
  const uint32_t match = reversed(0xc5, 8) | reversed(one_byte ? 0 : 3, 5) << 8;
  size_t k;
  put_bits(out, 1 << 1, 3);
  for (k = 0; k < period; k++) put_literal(out, data[k]);
  for (k = 0; k + 2 <= matches; k += 2) put_bits(out, match | match << 13, 26);
  if (k < matches) put_bits(out, match, 13);
  put_bits(out, 0, 7);                            /* end of the block: symbol 256, code 0000000 */
  return period + matches * MAX_MATCH;
}

static uint64_t load64(const unsigned char *p) { uint64_t v; memcpy(&v, p, 8); return v; }

struct znz_runs *znz_runs_open(const char *path)
{
  /* magic number, deflate, no flags, no time, no hints, system unknown */
  static const unsigned char header[10] = {0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255};
  struct znz_runs *out = (struct znz_runs *) malloc(sizeof(struct znz_runs));
  if (out == NULL) return NULL;
  if ((out->stream = fopen(path, "wb")) == NULL) { free(out); return NULL; }
  out->crc = 0;
  out->length = out->used = 0;
  out->bits = 0;
  out->bit_count = out->failed = 0;
  put_bytes(out, header, sizeof(header));
  return out;
}

size_t znz_runs_write(struct znz_runs *out, const void *buf, size_t size)
{
  const unsigned char *data = (const unsigned char *) buf;
  size_t written = 0, probe = 0;                  /* everything before `written` is in the file */
  out->crc = libdeflate_crc32(out->crc, data, size);
  out->length += size;
  while (probe + 12 <= size) {
    size_t start = probe, end = probe + 4;        /* data[i] == data[i + 4] for start <= i < end - 4 */
    if (load64(data + probe) != load64(data + probe + 4)) { probe += PROBE_STEP; continue; }
    while (end + 8 <= size && load64(data + end - 4) == load64(data + end)) end += 8;
    while (end < size && data[end - 4] == data[end]) end++;
    while (start > written && data[start - 1] == data[start + 3]) start--;
    if (end - start >= MIN_RUN) {
      put_stored(out, data + written, start - written);
      written = start + put_run(out, data + start, end - start);
    }
    probe = end > probe + PROBE_STEP ? end : probe + PROBE_STEP;
  }
  put_stored(out, data + written, size - written);
  return out->failed ? 0 : size;
}

int znz_runs_write_zeros(struct znz_runs *out, size_t size)
{
  static const unsigned char zeros[4096];
  while (size > 0) {
    const size_t piece = size < sizeof(zeros) ? size : sizeof(zeros);
    if (znz_runs_write(out, zeros, piece) != piece) return 0;
    size -= piece;
  }
  return 1;
}

size_t znz_runs_length(const struct znz_runs *out) { return out->length; }

int znz_runs_close(struct znz_runs *out)
{
  int failed;
  put_stored_block(out, NULL, 0, 1);              /* deflate needs a block that is marked as the last one */
  put_bits(out, out->crc, 32);
  put_bits(out, (uint32_t) out->length, 32);      /* modulo 2^32, as gzip defines it */
  flush_buffer(out);
  failed = out->failed;
  if (fclose(out->stream) != 0) failed = 1;
  free(out);
  return failed ? -1 : 0;
}
