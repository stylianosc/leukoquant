// [leukoquant] Test of _bamos_em_loops.h: every SIMD loop against the loop it replaces, bit for bit, on random data with the
// special cases of real runs (zeros, denormals, results above 1, negative roots, NaN), odd lengths and any number of leaves.
// Built with the flags of the program, so that a product and sum fused by the compiler would be found.
// Exit code 0 when everything is identical, 77 when the CPU has no AVX (nothing to compare). Ends with the time per voxel of both versions.
#include "_bamos_em_loops.h"

#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

using namespace bamos_em;
static long long Checks = 0, Bad = 0;

template <class T>
static void Same(const T * a, const T * b, size_t n, const char * What) {
    Checks++;
    if (memcmp(a, b, n * sizeof(T)) == 0) return;
    for (size_t i = 0; i < n; i++) {
        if (memcmp(a + i, b + i, sizeof(T)) != 0 && !(a[i] != a[i] && b[i] != b[i])) {
            printf("MISMATCH %s at %zu: %a, expected %a\n", What, i, (double)a[i], (double)b[i]); Bad++; return;
        }
    }
}

static std::mt19937 Rng(2026);
static float U() { return std::uniform_real_distribution<float>(0.f, 1.f)(Rng); }
// a responsibility: often 0 or 1, sometimes tiny or denormal
static float RandomResp() {
    const float u = U();
    if (u < 0.1f) return 0.f;
    if (u < 0.2f) return 1.f;
    if (u < 0.25f) return 1e-41f * U();
    if (u < 0.4f) return 1e-20f * U();
    return U();
}
static std::vector<float> Resps(size_t n) { std::vector<float> v(n); for (float & x : v) x = RandomResp(); return v; }

template <class F>
static double NsPerVoxel(F Run, int n) {
    double Best = 1e30;
    for (int k = 0; k < 5; k++) {
        const auto t = std::chrono::steady_clock::now(); Run();
        Best = std::min(Best, std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t).count() / n);
    }
    return Best;
}

int main() {
    const int Lengths[] = {1, 7, 8, 9, 31, 128, 1000, 4099};
    const float Sizes[][3] = {{1.f, 1.f, 1.f}, {1.2f, 1.0f, 1.0f}, {1.2f, 1.055f, 1.055f}, {3.f, 0.9375f, 0.86f}};  // z, y, x
    // neighbour sums, with every code
    for (int n : Lengths) for (auto & z : Sizes) for (int Kind = 0; Kind < 3; Kind++) {
        const float Div[6] = {z[0], z[1], z[2], z[2], z[1], z[0]};
        const std::vector<float> X = Resps(n);
        std::vector<unsigned char> C(n);
        for (int i = 0; i < n; i++) C[i] = Kind == 0 ? 63 : Kind == 1 ? (unsigned char)(Rng() % 64) : (U() < 0.9f ? 63 : Rng() % 64);
        std::vector<float> A(n), B(n);
        NeighbourSum(X.data(), C.data(), Div, A.data(), n);
        NeighbourSumScalar(X.data(), C.data(), Div, B.data(), n);
        Same(A.data(), B.data(), n, "neighbour sum");
    }
    // divisors that are not symmetric must take the scalar way
    { const float Div[6] = {1.f, 2.f, 3.f, 4.f, 5.f, 6.f}; const std::vector<float> X = Resps(64); std::vector<unsigned char> C(64, 63);
      std::vector<float> A(64), B(64); NeighbourSum(X.data(), C.data(), Div, A.data(), 64); NeighbourSumScalar(X.data(), C.data(), Div, B.data(), 64);
      Same(A.data(), B.data(), 64, "neighbour sum, any divisors"); }
    // the whole MRF update against the steps it replaces: all sums, then row by row, then the exponential
    for (int n : Lengths) for (int L : {1, 5, 17, 40}) {
        const float Div[6] = {1.2f, 1.f, 1.f, 1.f, 1.f, 1.2f};
        std::vector<float> X = Resps((size_t)n * L), G(L * L), S((size_t)n * L), A((size_t)n * L), B((size_t)n * L);
        for (float & g : G) g = U() < 0.5f ? 0.f : 2.f * U() - 0.3f;
        std::vector<unsigned char> C(n);
        for (auto & c : C) c = U() < 0.9f ? 63 : Rng() % 64;
        std::vector<const float *> R(L); std::vector<float *> O(L);
        for (int l = 0; l < L; l++) { R[l] = &X[(size_t)l * n]; O[l] = &A[(size_t)l * n]; NeighbourSumScalar(R[l], C.data(), Div, &S[(size_t)l * n], n); }
        MrfUpdate(R.data(), C.data(), Div, G.data(), L, O.data(), n);
        for (int l = 0; l < L; l++) for (int i = 0; i < n; i++) {
            float Acc = 0;
            for (int m = 0; m < L; m++) { const float p = G[l * L + m] * S[(size_t)m * n + i]; Acc = Acc + p; }
            const float Arg = -Acc; bamos_simd::ExpSplit(&Arg, &B[(size_t)l * n + i], 1);
        }
        Same(A.data(), B.data(), A.size(), "mrf update");
    }
    // normalisation
    for (int n : Lengths) for (int Kind = 0; Kind < 3; Kind++) for (bool Weight : {false, true}) {
        std::vector<float> Root(n), A(n);
        for (int i = 0; i < n; i++) {
            A[i] = RandomResp(); Root[i] = A[i] + U();
            if (Kind > 0 && U() < 0.05f) Root[i] = 0.f;
            if (Kind > 0 && U() < 0.05f) Root[i] = A[i] * (1.f - 2e-6f * U());     // just above 1
            if (Kind == 2 && U() < 0.05f) Root[i] = U() < 0.5f ? -1e-7f : -U();
            if (Kind == 2 && U() < 0.02f) Root[i] = NAN;
            if (Kind == 2 && U() < 0.02f) A[i] = NAN;
        }
        std::vector<float> B = A;
        NormCounts CA, CB;
        Normalise(Root.data(), A.data(), n, Weight, 0.25f, CA);
        NormaliseScalar(Root.data(), B.data(), n, Weight, 0.25f, CB);
        Same(A.data(), B.data(), n, "normalise"); Same(&CA.MaxAboveOne, &CB.MaxAboveOne, 1, "normalise, largest");
        const int a[3] = {CA.ZeroRoot, CA.NegativeRoot, CA.AboveOne}, b[3] = {CB.ZeroRoot, CB.NegativeRoot, CB.AboveOne};
        Same(a, b, 3, "normalise, counts");
    }
    // sums over the voxels: every number of arrays from 1 to 20
    for (int n : Lengths) for (int L = 1; L <= 20; L++) {
        const std::vector<float> X = Resps((size_t)n * L), D = Resps(2 * (size_t)n);
        std::vector<const float *> R(L);
        for (int l = 0; l < L; l++) R[l] = &X[(size_t)l * n];
        const float * X0 = D.data(), * X1 = D.data() + n;
        std::vector<float> A(L), B(L);
        FloatSums(R.data(), L, n, A.data());
        for (int l = 0; l < L; l++) B[l] = FloatSumScalar(R[l], n);
        Same(A.data(), B.data(), L, "float sums");
        std::vector<First2> FA(L), FB(L); std::vector<Second2> SA(L), SB(L);
        std::vector<float> M(2 * L); for (float & m : M) m = U();
        const float (*Mean)[2] = reinterpret_cast<const float (*)[2]>(M.data());
        FirstMoments(R.data(), L, X0, X1, n, FA.data());
        SecondMoments(R.data(), L, X0, X1, Mean, n, SA.data());
        for (int l = 0; l < L; l++) { FB[l] = FirstMomentsScalar(R[l], X0, X1, n); SB[l] = SecondMomentsScalar(R[l], X0, X1, Mean[l], n); }
        Same(&FA[0].Resp, &FB[0].Resp, 3 * (size_t)L, "first moments");
        Same(&SA[0].V00, &SB[0].V00, 3 * (size_t)L, "second moments");
    }
    // the E-step and the mixture density on random trees, against the original passes over the whole image
    for (int n : {1, 9, 1023, 1024, 5000}) for (int Case = 0; Case < 40; Case++) {
        std::vector<EStepNode> T(1); std::vector<MixtureNode> D(1);
        std::vector<int> Depth(1, 0);
        for (size_t k = 0; k < T.size(); k++) {   // breadth first, so children always come after their parent
            const int NumChildren = k == 0 ? 2 + Rng() % 3 : (Depth[k] < 3 && T.size() < 40 && U() < 0.5f) ? 1 + Rng() % 4 : 0;
            for (int c = 0; c < NumChildren; c++) {
                T[k].Children.push_back((int)T.size()); D[k].Children.push_back((int)T.size()); D[k].Weights.push_back(U());
                T.push_back(EStepNode()); D.push_back(MixtureNode()); Depth.push_back(Depth[k] + 1);
            }
        }
        const int K = (int)T.size();
        std::vector<std::vector<float> > Den(K), Pri(K), Mrf(K), A(K, std::vector<float>(n)), B(K, std::vector<float>(n));
        const bool Zeros = Case % 4 == 0;  // voxels where every leaf is 0
        for (int k = 0; k < K; k++) {
            T[k].Resp = A[k].data();
            if (!T[k].Children.empty()) continue;
            D[k].Leaf = true;
            if (U() < 0.8f) { Den[k] = Resps(n); for (float & v : Den[k]) v *= 20.f; if (Zeros) for (int i = 0; i < n; i += 7) Den[k][i] = 0; T[k].Density = D[k].Density = Den[k].data(); }
            else if (Zeros) { Den[k].assign(n, 0.f); T[k].Density = D[k].Density = Den[k].data(); }
            if (U() < 0.7f) { T[k].UseWeight = true; T[k].Weight = U(); }
            if (U() < 0.7f) { Pri[k] = Resps(n); T[k].Prior = Pri[k].data(); }
            if (U() < 0.8f) { Mrf[k] = Resps(n); T[k].Mrf = Mrf[k].data(); }
        }
        EStep(T, n);
        for (int k = K - 1; k >= 0; k--) {
            std::vector<float> & R = B[k];
            if (T[k].Children.empty()) {
                for (int i = 0; i < n; i++) R[i] = Den[k].empty() ? 1.f : Den[k][i];
                if (T[k].UseWeight) for (int i = 0; i < n; i++) R[i] *= T[k].Weight;
                if (T[k].Prior) for (int i = 0; i < n; i++) R[i] *= Pri[k][i];
                if (T[k].Mrf) for (int i = 0; i < n; i++) R[i] *= Mrf[k][i];
            }
            else for (int c : T[k].Children) { const float w = 1; for (int i = 0; i < n; i++) R[i] += B[c][i] * w; }
        }
        for (int k = 1; k < K; k++) {
            NormCounts C; NormaliseScalar(B[0].data(), B[k].data(), n, false, 0, C);
            const int a[3] = {T[k].Counts.ZeroRoot, T[k].Counts.NegativeRoot, T[k].Counts.AboveOne}, b[3] = {C.ZeroRoot, C.NegativeRoot, C.AboveOne};
            Same(a, b, 3, "e-step, counts"); Same(&T[k].Counts.MaxAboveOne, &C.MaxAboveOne, 1, "e-step, largest");
        }
        for (float & r : B[0]) { if (r > 0) r /= r; else r = 1; }
        for (int k = 0; k < K; k++) Same(A[k].data(), B[k].data(), n, "e-step");
        std::vector<float> M(n); std::vector<std::vector<float> > V(K, std::vector<float>(n, 0.f));
        const bool Ok = Mixture(D, M.data(), n);
        for (int k = K - 1; k >= 0; k--) {
            if (D[k].Leaf) { for (int i = 0; i < n; i++) V[k][i] = Den[k].empty() ? 1.f : Den[k][i]; continue; }
            for (size_t c = 0; c < D[k].Children.size(); c++) for (int i = 0; i < n; i++) { const float p = D[k].Weights[c] * V[D[k].Children[c]][i]; V[k][i] = V[k][i] + p; }
        }
        const int o = Ok, one = 1; Same(&o, &one, 1, "mixture, large values"); Same(M.data(), V[0].data(), n, "mixture");
        for (int k = 0; k < K; k++) if (D[k].Leaf && !Den[k].empty()) { Den[k][n / 2] = 2E32f; const int r = Mixture(D, M.data(), n), no = 0; Same(&r, &no, 1, "mixture, a value above 1E32"); break; }
    }
    printf("%lld checks, %lld different, CPU level %d\n", Checks, Bad, (int)bamos_simd::CpuLevel());
    {   // time, one leaf of 8 in the sums
        const int n = 1 << 20; std::vector<float> X((size_t)n * 8), D(2 * (size_t)n);
        for (float & x : X) x = 0.01f + 0.99f * U();   // no denormals: those are 50 times as slow and would hide the rest
        for (float & x : D) x = U();
        std::vector<unsigned char> C(n, 63); for (int i = 0; i < n; i += 50) C[i] = 31;
        const float Div[6] = {1.2f, 1.f, 1.f, 1.f, 1.f, 1.2f}; std::vector<float> O(n), Root(n); const float * R[8]; float S[8]; First2 F[8]; Second2 V[8]; float M[8][2] = {{0}};
        for (int l = 0; l < 8; l++) R[l] = &X[(size_t)l * n];
        for (int i = 0; i < n; i++) Root[i] = X[i] + 0.5f;
        std::vector<float> Y(n); NormCounts K; volatile double Sink = 0;
        printf("ns per voxel and leaf   new    old\n");
        printf("neighbour sum       %7.2f %7.2f\n", NsPerVoxel([&] { NeighbourSum(R[0], C.data(), Div, O.data(), n); }, n), NsPerVoxel([&] { NeighbourSumScalar(R[0], C.data(), Div, O.data(), n); }, n));
        printf("copy and normalise  %7.2f %7.2f\n", NsPerVoxel([&] { memcpy(Y.data(), R[0], sizeof(float) * n); Normalise(Root.data(), Y.data(), n, false, 0, K); }, n), NsPerVoxel([&] { memcpy(Y.data(), R[0], sizeof(float) * n); NormaliseScalar(Root.data(), Y.data(), n, false, 0, K); }, n));
        printf("float sum           %7.2f %7.2f\n", NsPerVoxel([&] { FloatSums(R, 8, n, S); Sink = S[0]; }, 8 * n), NsPerVoxel([&] { for (int l = 0; l < 8; l++) Sink = FloatSumScalar(R[l], n); }, 8 * n));
        printf("first moments       %7.2f %7.2f\n", NsPerVoxel([&] { FirstMoments(R, 8, &D[0], &D[n], n, F); Sink = F[0].X0; }, 8 * n), NsPerVoxel([&] { for (int l = 0; l < 8; l++) Sink = FirstMomentsScalar(R[l], &D[0], &D[n], n).X0; }, 8 * n));
        printf("second moments      %7.2f %7.2f\n", NsPerVoxel([&] { SecondMoments(R, 8, &D[0], &D[n], M, n, V); Sink = V[0].V00; }, 8 * n), NsPerVoxel([&] { for (int l = 0; l < 8; l++) Sink = SecondMomentsScalar(R[l], &D[0], &D[n], M[l], n).V00; }, 8 * n));
    }
    // On a CPU without AVX both sides are the scalar loops: say so instead of reporting a success that shows nothing
    const bool Simd = bamos_simd::CpuLevel() > bamos_simd::kScalar;
    printf("%s\n", Bad != 0 ? "DIFFERENCES FOUND" : Simd ? "ALL IDENTICAL" : "NOT TESTED: this run uses the scalar loops only");
    return Bad != 0 ? 1 : Simd ? 0 : 77;
}
