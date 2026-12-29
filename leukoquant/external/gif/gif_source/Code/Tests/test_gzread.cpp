// Files read through znzlib, which takes a .gz file whole with libdeflate when more than a header is asked for, against plain
// zlib: the same bytes and as many of them, whatever the order of reads and seeks, also for files that libdeflate does not take
// (several members, damaged, cut short, not compressed). Usage: test_gzread [folder for the temporary file]
#include "znzlib/znzlib.h"

#include <zlib.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <vector>

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d (%s): %s\n", __LINE__, what, #cond); ++failures; } } while (0)

using Bytes = std::vector<char>;
static std::mt19937 rng(20261222);

static Bytes Compress(const std::string& path, const Bytes& content, const char *mode) {
    gzFile file = gzopen(path.c_str(), mode);
    gzwrite(file, content.data(), (unsigned)content.size());
    gzclose(file);
    Bytes packed;
    FILE *raw = fopen(path.c_str(), "rb");
    for (int c; (c = fgetc(raw)) != EOF;) packed.push_back((char)c);
    fclose(raw);
    return packed;
}

// All of the file in pieces: after an error zlib gives what came before it in earlier calls
static Bytes ReadWithZlib(const std::string& path) {
    Bytes content, piece(1000);
    gzFile file = gzopen(path.c_str(), "rb");
    for (int n; (n = gzread(file, piece.data(), 1000)) > 0;) content.insert(content.end(), piece.begin(), piece.begin() + n);
    gzclose(file);
    return content;
}

static void Compare(const std::string& path, const Bytes& raw, const char *what, const bool damaged = false) {
    FILE *out = fopen(path.c_str(), "wb");
    fwrite(raw.data(), 1, raw.size(), out);
    fclose(out);
    const Bytes expected = ReadWithZlib(path);
    const size_t size = expected.size();
    Bytes got(3000000);

    // More than there is, at once
    znzFile file = znzopen(path.c_str(), "rb", 1);
    CHECK(!znz_isnull(file));
    if (znz_isnull(file)) return;
    const size_t n = znzread(got.data(), 1, got.size(), file);
    if (damaged) {      // zlib: how much comes before the error depends on the size of the pieces
        const size_t valid = n > got.size() ? 0 : n;
        CHECK(valid <= size && memcmp(got.data(), expected.data(), valid) == 0);
        znzclose(file);
        return;
    }
    CHECK(n == size && memcmp(got.data(), expected.data(), size) == 0);
    CHECK(znztell(file) == (znz_off_t)size);
    CHECK(znzread(got.data(), 1, 10, file) == 0);
    CHECK(znzclose(file) == 0);

    // As nifti_image_read does: the header, then in another opening the data; then pieces from anywhere
    file = znzopen(path.c_str(), "rb", 1);
    CHECK(znzread(got.data(), 1, 348, file) == 348 && memcmp(got.data(), expected.data(), 348) == 0);
    znzclose(file);
    file = znzopen(path.c_str(), "rb", 1);
    CHECK(znzseek(file, 352, SEEK_SET) == 352);
    const size_t values = (size - 352) / 4;
    CHECK(znzread(got.data(), 4, values, file) == values && memcmp(got.data(), &expected[352], values * 4) == 0);
    gzFile zlib = gzopen(path.c_str(), "rb");
    for (int i = 0; i < 40; ++i) {
        const size_t at = rng() % size, length = rng() % 5000, left = std::min(length, size - at);
        CHECK(znzseek(file, at, SEEK_SET) == (znz_off_t)at);
        CHECK(znzread(got.data(), 1, length, file) == left && memcmp(got.data(), &expected[at], left) == 0);
        CHECK(znztell(file) == (znz_off_t)(at + left));
    }
    CHECK(znzrewind(file) == 0 && znztell(file) == 0);
    // The part of an item at the end, a move from here, and one to before the start
    for (const znz_off_t from : { (znz_off_t)size - 6, (znz_off_t)size }) {
        CHECK(znzseek(file, from, SEEK_SET) == gzseek(zlib, from, SEEK_SET));
        CHECK(znzread(got.data(), 4, 3, file) == (from == (znz_off_t)size ? 0 : 2));
    }
    CHECK(znzseek(file, 100, SEEK_SET) == 100 && znzseek(file, 28, SEEK_CUR) == 128 && znzseek(file, -29, SEEK_CUR) == 99);
    CHECK(znzseek(file, -1, SEEK_SET) == -1);
    znzclose(file);
    gzclose(zlib);
}

int main(int argc, char **argv) {
    const char *folder = argc > 1 ? argv[1] : getenv("TMPDIR"), *what = "main";
    std::string path = std::string(folder ? folder : ".") + "/test_gzread.XXXXXX.gz";    // one of its own for each running test
    const int created = mkstemps(&path[0], 3);
    if (created < 0) { std::perror(path.c_str()); return 1; }
    close(created);
    Bytes a(700001), b(400003), plain;
    for (char& v : a) v = rng() % 7 ? 0 : (char)rng();
    for (size_t i = 0; i < b.size(); ++i) b[i] = (char)(i % 251);
    const Bytes first = Compress(path, a, "wb"), second = Compress(path, b, "wb1");

    Compare(path, first, "one member");
    Compare(path, second, "one member, fastest level");
    Compare(path, a, "not compressed");
    Bytes both = first;
    both.insert(both.end(), second.begin(), second.end());
    Compare(path, both, "two members");
    Bytes padded = first;
    padded.resize(first.size() + 512, 0);
    Compare(path, padded, "zeros after the member");
    Compare(path, Bytes(first.begin(), first.end() - 1000), "cut short", true);
    Bytes wrong = first;
    wrong[wrong.size() / 2] ^= 0x55;
    Compare(path, wrong, "damaged", true);
    wrong = first;
    wrong[wrong.size() - 6] ^= 0x55;
    Compare(path, wrong, "wrong checksum", true);

    // Several threads at once
    Compress(path, a, "wb");
    std::vector<std::thread> threads;
    std::vector<int> good(4);
    for (int t = 0; t < 4; ++t) threads.emplace_back([&, t] {
        for (int i = 0; i < 20; ++i) {
            Bytes got(a.size());
            znzFile file = znzopen(path.c_str(), "rb", 1);
            good[t] += znzread(got.data(), 1, got.size(), file) == a.size() && got == a;
            znzclose(file);
        }
    });
    for (auto& thread : threads) thread.join();
    CHECK(good == std::vector<int>(4, 20));

    remove(path.c_str());
    CHECK(znz_isnull(znzopen(path.c_str(), "rb", 1)));
    std::printf(failures ? "test_gzread: %d FAILED\n" : "test_gzread: all passed\n", failures);
    return failures != 0;
}
