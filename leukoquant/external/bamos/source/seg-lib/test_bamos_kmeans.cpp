// Host test of _bamos_kmeans.h: where the original float loop converges, the result must be the original's, bit for bit;
// where it runs to its 10000-round cap, that must be recognised and the double-precision loop must give the result.
#include "_bamos_kmeans.h"

#include <cmath>
#include <cstdio>
#include <random>

namespace {

// Loop of the original TreeEM::KMeansInitialisationForUniform (commit 786cece), with plain arrays and pow_int(d,2) = d*d.
// Keep it the original's code. Sum = double gives the reference for the stuck cases.
template <class Sum>
int original(const float* DataCorrected, const float* UnifSeg, int numelmasked, int numbmodal, int numbLabels,
             std::vector<float>& MeanK, std::vector<int>& LabelResult) {
    LabelResult.assign(numelmasked, 0);
    std::vector<Sum> MeanKtmp(numbLabels * numbmodal), SumNormResp(numbLabels);
    std::vector<float> Distance(numbLabels);
    bool flag_change = 1;
    int it = 0;
    while (flag_change == 1) {
        flag_change = 0;
        it++;
        for (int i = 0; i < numelmasked; i++) {
            for (int l = 0; l < numbLabels; l++) Distance[l] = 0;
            for (int m = 0; m < numbmodal; m++) {
                for (int l = 0; l < numbLabels; l++) {
                    const float d = MeanK[l * numbmodal + m] - DataCorrected[i + m * numelmasked];
                    Distance[l] += d * d;
                }
            }
            int LabelMin = -1;
            float MinDistLabel = 1E32;
            for (int l = 0; l < numbLabels; l++) {
                if (Distance[l] < MinDistLabel) {
                    MinDistLabel = Distance[l];
                    LabelMin = l;
                }
            }
            for (int l = 0; l < numbLabels; l++) {
                if (LabelResult[i] != LabelMin) {
                    LabelResult[i] = l;
                    flag_change = 1;
                }
            }
        }
        for (int l = 0; l < numbLabels; l++) {
            SumNormResp[l] = 0;
            for (int m = 0; m < numbmodal; m++) MeanKtmp[l * numbmodal + m] = 0;
        }
        for (int i = 0; i < numelmasked; i++) {
            SumNormResp[LabelResult[i]] += UnifSeg[i];
            for (int m = 0; m < numbmodal; m++) {
                const float Term = UnifSeg[i] * DataCorrected[i + m * numelmasked];
                MeanKtmp[LabelResult[i] * numbmodal + m] += Term;
            }
        }
        for (int l = 0; l < numbLabels; l++) {
            for (int m = 0; m < numbmodal; m++) {
                if (SumNormResp[l] > 0) MeanK[l * numbmodal + m] = MeanKtmp[l * numbmodal + m] / SumNormResp[l];
            }
        }
        if (it >= 10000) flag_change = 0;
    }
    return it;
}

}  // namespace

int main() {
    std::mt19937 rng(11);
    std::uniform_real_distribution<float> U(0.f, 1.f);
    int converged = 0, stuck = 0, wrong = 0;
    for (int c = 0; c < 900; c++) {
        // Even cases: random values. Odd cases: built to get the original stuck. Label 1 has weight W just above a power
        // of two and centre just below 0.5, so that its sum of r*x has a 4 times finer float spacing than its sum of r.
        // A voxel x half-way between the centres has a weight that is rounded away in the sum of r but not in that of
        // r*x: joining label 1 raises that centre, which moves the boundary above x and sends x back to label 0, where
        // it is lost in the much larger sums; the centre of label 1 drops again and x returns to it, and so on.
        const bool hard = c % 2 == 1;
        const int M = 1 + (hard ? 0 : (c / 2) % 2), L = hard ? 2 : 2 + (c / 4) % 2;
        const int N = hard ? 3 : 200 + (int)(U(rng) * 3000);
        std::vector<float> data(N * M), resp(N), init(L * M);
        if (hard) {
            const float W = 1024.f * (1.f + 0.03f * U(rng)), ulp_W = std::ldexp(1.f, -13);
            data[0] = 0.20f + 0.04f * U(rng);
            resp[0] = 1048576.f;
            data[1] = 0.47f + 0.015f * U(rng);
            resp[1] = W;
            data[2] = std::nextafter(0.5f * (data[0] + data[1]), 1.f);
            resp[2] = ulp_W * (0.40f + 0.09f * U(rng));
            init[0] = data[0];
            init[1] = data[1];
        } else {
            for (float& v : data) v = U(rng);
            for (float& v : resp) v = std::pow(10.f, -5.f * U(rng));
            for (float& v : init) v = U(rng);
            if (c % 60 == 0) init[0] = 40.f;  // a label that stays empty
        }

        std::vector<float> ref_c = init, new_c = init;
        std::vector<int> ref_l, new_l(N, -7);
        const int it = original<float>(data.data(), resp.data(), N, M, L, ref_c, ref_l);
        const bool capped = it >= 10000;
        const bamos_kmeans::KMeansOutcome out =
            bamos_kmeans::kmeans(data.data(), resp.data(), N, M, L, new_c.data(), new_l.data());
        int rounds = it;
        if (capped) {
            ref_c = init;
            rounds = original<double>(data.data(), resp.data(), N, M, L, ref_c, ref_l);
        }
        const bool ok = out.stuck == capped && out.rounds == rounds && new_l == ref_l &&
                        std::memcmp(new_c.data(), ref_c.data(), ref_c.size() * sizeof(float)) == 0;
        if (!ok) {
            wrong++;
            std::printf("case %d (N %d, M %d, L %d): original %d rounds, new %d rounds, stuck %d: different\n", c, N, M, L,
                        it, out.rounds, (int)out.stuck);
        }
        (capped ? stuck : converged)++;
    }
    std::printf("%d cases where the original converges, %d where it is stuck, %d wrong\n", converged, stuck, wrong);
    const bool pass = wrong == 0 && converged > 0 && stuck > 0;  // both kinds must have been tested
    std::printf("%s\n", pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}
