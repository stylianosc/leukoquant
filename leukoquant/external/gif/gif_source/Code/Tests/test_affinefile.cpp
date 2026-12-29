// An affine saved by GIF and read back with the function GIF reads it with must be the same matrix, bit for bit: a run that
// starts from saved transformations depends on it. Usage: test_affinefile [folder for the temporary file]
// The file is in a folder of its own, so that several tests can run at the same time in the same folder.
#include "AffineFile.h"
#include "_reg_ReadWriteMatrix.h"

#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <unistd.h>

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d: %s\n", __LINE__, #cond); ++failures; } } while (0)

int main(int argc, char **argv) {
    std::string folder = std::string(argc > 1 ? argv[1] : ".") + "/test_affinefile.XXXXXX";
    if (!mkdtemp(&folder[0])) { std::perror(folder.c_str()); return 1; }
    const std::string path = folder + "/affine.txt";
    std::mt19937 rng(20261222);
    std::uniform_real_distribution<float> linear(-1.2f, 1.2f), shift(-150.f, 150.f);
    int changed = 0;
    for (int n = 0; n < 2000; ++n) {
        mat44 saved, read;
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) saved.m[i][j] = j < 3 ? linear(rng) : shift(rng);
        // The last row of an averaged affine is not exactly 0 0 0 1
        saved.m[3][0] = 3.806935e-19f; saved.m[3][1] = -6.837577e-20f; saved.m[3][2] = 0; saved.m[3][3] = 1;
        CHECK(WriteAffineText(saved, path.c_str()));
        reg_tool_ReadAffineFile(&read, const_cast<char*>(path.c_str()));
        changed += std::memcmp(&saved, &read, sizeof(mat44)) != 0;
    }
    std::remove(path.c_str());
    rmdir(folder.c_str());
    if (changed) std::printf("%d of 2000 matrices changed\n", changed);
    CHECK(changed == 0);
    mat44 any = {};
    CHECK(!WriteAffineText(any, (path + ".missing/affine.txt").c_str()));
    std::printf(failures ? "test_affinefile: %d FAILED\n" : "test_affinefile: all passed\n", failures);
    return failures != 0;
}
