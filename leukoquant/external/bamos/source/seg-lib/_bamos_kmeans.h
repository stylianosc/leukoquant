// [leukoquant] The k-means that initialises the split of a uniform class (TreeEM::KMeansInitialisationForUniform), shared
// by TreeEM and the tests.
//
// THE PROBLEM  The original adds the per-label sums of r and r*x in float, one voxel after the other over ~2e6 voxels.
//      Once a sum is large, small contributions are rounded away, so the centres carry an error that depends on the
//      labels. A few voxels near the boundary can then flip back and forth: each flip moves the centres just enough to
//      flip them back. No round is ever without changes, and the loop ends at the 10000-round cap (minutes per call)
//      in whichever state it happens to be.
//
// THE FIX  1. Run the original arithmetic. If it converges, its result is the result: nothing changes.
//          2. If it is stuck, which is proven (see KMeansCycle), start again with the sums in double.
#ifndef BAMOS_KMEANS_H
#define BAMOS_KMEANS_H

#include <cstddef>
#include <cstring>
#include <vector>

namespace bamos_kmeans {

constexpr int kMaxRounds = 10000;  // the original's cap

// Tells when the rounds can never converge. A round computes the labels from the centres and then new centres from the
// labels (an empty label keeps its centre), so it is a function of the centres alone: once the centres have a value they
// had before, everything repeats. If the round after such a repeat still changes labels, every later round does too,
// because each one repeats a round that did. (If it changes none, the loop has converged as usual.)
class KMeansCycle {
public:
    KMeansCycle(const float * centres, int n) : Values(n), Repeated(false) { this->Add(centres); }

    // Call after every round with its new centres. True: stuck.
    bool Stuck(const float * centres, bool changed) {
        if (this->Repeated && changed) return true;
        this->Repeated = this->Seen(centres);
        this->Add(centres);
        return false;
    }

private:
    bool Seen(const float * centres) const {
        for (size_t k = 0; k < this->History.size(); k += this->Values) {
            if (std::memcmp(&this->History[k], centres, this->Values * sizeof(float)) == 0) return true;
        }
        return false;
    }
    void Add(const float * centres) { this->History.insert(this->History.end(), centres, centres + this->Values); }

    size_t Values;
    bool Repeated;
    std::vector<float> History;
};

struct KMeansOutcome {
    int rounds;        // of the run that gave the result
    bool stuck;        // the float run could not converge, the result is from the double run
    int empty_labels;  // updates in which a label had no weight ("Label void in K means init" in the original's log)
};

// The rounds with the sums in type Sum. data: M rows of N floats; centres: [l*M + m], in and out; labels: N ints, out.
// Sum = float is the original loop. Returns false if it is stuck.
template <class Sum>
bool kmeans_rounds(const float * data, const float * resp, int N, int M, int L, float * centres, int * labels,
                   KMeansOutcome & outcome) {
    std::memset(labels, 0, sizeof(int) * (size_t)N);
    std::vector<Sum> SumRespX((size_t)L * M), SumResp(L);
    std::vector<float> Distance(L);
    KMeansCycle Cycle(centres, L * M);
    outcome.rounds = 0;
    outcome.empty_labels = 0;
    bool changed = true;
    while (changed) {
        changed = false;
        outcome.rounds++;
        // Labels: the closest centre; the first one if several are equally close.
        for (int i = 0; i < N; i++) {
            for (int l = 0; l < L; l++) Distance[l] = 0;
            for (int m = 0; m < M; m++) {
                for (int l = 0; l < L; l++) {
                    const float d = centres[l * M + m] - data[(size_t)m * N + i];
                    Distance[l] += d * d;
                }
            }
            int LabelMin = -1;
            float MinDistLabel = 1E32;
            for (int l = 0; l < L; l++) {
                if (Distance[l] < MinDistLabel) {
                    MinDistLabel = Distance[l];
                    LabelMin = l;
                }
            }
            // As the original: without any distance below 1E32 the label is the last one and always counts as changed.
            if (labels[i] != LabelMin) {
                labels[i] = LabelMin >= 0 ? LabelMin : L - 1;
                changed = true;
            }
        }
        // Centres: the weighted mean of each label's voxels.
        for (int k = 0; k < L * M; k++) SumRespX[k] = 0;
        for (int l = 0; l < L; l++) SumResp[l] = 0;
        for (int i = 0; i < N; i++) {
            const int l = labels[i];
            SumResp[l] += resp[i];
            for (int m = 0; m < M; m++) {
                const float Term = resp[i] * data[(size_t)m * N + i];  // a float product for both types of sum
                SumRespX[l * M + m] += Term;
            }
        }
        for (int l = 0; l < L; l++) {
            for (int m = 0; m < M; m++) {
                if (SumResp[l] > 0) {
                    centres[l * M + m] = (float)(SumRespX[l * M + m] / SumResp[l]);
                } else {
                    outcome.empty_labels++;
                }
            }
        }
        // The double run has the cap only, like the original.
        if (sizeof(Sum) == sizeof(float) && Cycle.Stuck(centres, changed)) return false;
        if (outcome.rounds >= kMaxRounds) return sizeof(Sum) != sizeof(float) || !changed;
    }
    return true;
}

inline KMeansOutcome kmeans(const float * data, const float * resp, int N, int M, int L, float * centres, int * labels) {
    KMeansOutcome Outcome = {0, false, 0};
    const std::vector<float> Initial(centres, centres + L * M);
    if (!kmeans_rounds<float>(data, resp, N, M, L, centres, labels, Outcome)) {
        Outcome.stuck = true;
        std::memcpy(centres, Initial.data(), Initial.size() * sizeof(float));
        kmeans_rounds<double>(data, resp, N, M, L, centres, labels, Outcome);
    }
    return Outcome;
}

}  // namespace bamos_kmeans

#endif  // BAMOS_KMEANS_H
