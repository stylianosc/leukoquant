// [leukoquant] Distance maps and object borders of Seg_Analysis: same bits as the original functions, less work.
//
// FastMarching replaces IterFastMarchingMap. The original keeps the front in a std::multimap (one allocation per
// insertion) that also holds every voxel not reached yet, and solves each voxel with eight std::vectors, an array of
// combinations and a TreeEM object built for every call. Here:
//   - the front is a binary heap ordered by (distance, order of insertion), which is the order in which a multimap
//     returns its elements (equal keys stay in insertion order), so the voxels are settled in the same order;
//   - the entries of the start are sorted once and read in order; the many voxels at the "not reached" distance are
//     last and need no sort. They precede later insertions of equal distance, as in the multimap;
//   - SolveDistance evaluates the same float expressions in the same order, once per neighbour instead of once per
//     combination;
//   - a voxel that was solved before is only solved again if the neighbour just settled can lower its distance
//     (see CanLower);
//   - the voxels are marched in a copy of the box around the mask, with all that is known of a voxel in 8 bytes.
// Border replaces CreateBorderFromBool: it looks at the neighbours of the smaller of the two classes.
// AxisErosion replaces the loops of ErosionTemplate and Erosion_bis.
// test_bamos_distance.cpp compares them with verbatim copies of the originals.
#ifndef BAMOS_DISTANCE_H
#define BAMOS_DISTANCE_H

#include <math.h>
#include <stdint.h>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <queue>
#include <vector>

namespace bamos_distance {

// The 6 neighbours of Index in the order of GetListNeighbours_bis (x-1, x+1, y-1, y+1, z-1, z+1); a neighbour
// outside the image is replaced by Index itself, as there.
inline void SixNeighbours(int * Neighbours, int Index, const int * Dim, const int * Shift) {
    const int z = Index / Shift[2], InSlice = Index - z * Shift[2];
    const int y = InSlice / Shift[1], x = InSlice - y * Shift[1];
    Neighbours[0] = x > 0 ? Index - 1 : Index;
    Neighbours[1] = x < Dim[0] - 1 ? Index + 1 : Index;
    Neighbours[2] = y > 0 ? Index - Shift[1] : Index;
    Neighbours[3] = y < Dim[1] - 1 ? Index + Shift[1] : Index;
    Neighbours[4] = z > 0 ? Index - Shift[2] : Index;
    Neighbours[5] = z < Dim[2] - 1 ? Index + Shift[2] : Index;
}

inline float Square(float x) { return x * x; }

// SolveQuadraticForDistance: the smallest positive solution over the 8 choices of one neighbour per axis, using
// only the settled ones (Status < 1). MaxDistance is the value for a choice without any settled neighbour.
// Known: which of the 6 neighbours (in the order of SixNeighbours) are settled; Value: the distances of those.
inline float SolveDistance(const bool * Known, const float * Value, const float * PixDim, float MaxDistance) {
    float A[6], B[6], C[6], Step[6];   // contributions of the neighbour to a, b and c, and the one-axis solution
    for (int n = 0; n < 6; n++) {
        if (!Known[n]) continue;
        const float Pix = PixDim[n / 2];
        A[n] = Square(1 / Pix);
        B[n] = 2 * Value[n] / Square(Pix);
        C[n] = Square(Value[n] / Pix);
        Step[n] = Pix + Value[n];
    }
    // The distinct choices per axis: the settled neighbours, and one that is not settled if there is one (all such
    // choices give the same solution). Most voxels of the front have one or two settled neighbours, so this leaves
    // two to four of the eight combinations, and the minimum is the same.
    int Sides[3][2], NumbSides[3];
    for (int l = 0; l < 3; l++) {
        Sides[l][0] = 2 * l;
        Sides[l][1] = 2 * l + 1;
        NumbSides[l] = (Known[2 * l] || Known[2 * l + 1]) ? 2 : 1;
    }
    float Smallest = 1E18;
    for (int Choice = 0; Choice < NumbSides[0] * NumbSides[1] * NumbSides[2]; Choice++) {
        const int InPlane = Choice % (NumbSides[0] * NumbSides[1]);
        const int Side[3] = {Sides[0][InPlane % NumbSides[0]], Sides[1][InPlane / NumbSides[0]],
                             Sides[2][Choice / (NumbSides[0] * NumbSides[1])]};
        int CountKnown = 0;
        float a = 0, b = 0, c = 0, SmallestStep = 1E18, Solution;
        for (int l = 0; l < 3; l++) {
            const int n = Side[l];
            if (!Known[n]) continue;
            CountKnown++;
            a += A[n];
            b -= B[n];
            c += C[n];
            if (Step[n] < SmallestStep) SmallestStep = Step[n];
        }
        if (CountKnown == 0) {
            Solution = MaxDistance;
        } else if (CountKnown == 1) {
            // Not SmallestStep: that one stays at 1E18 for a step above it
            Solution = Known[Side[0]] ? Step[Side[0]] : Known[Side[1]] ? Step[Side[1]] : Step[Side[2]];
        } else {
            const float d = Square(b) - 4 * a * (c - 1);
            Solution = d > 0 ? (-b + sqrtf(d) / (2 * a)) : SmallestStep;   // parentheses as in the original
        }
        if (Solution < Smallest && Solution > 0) Smallest = Solution;
    }
    return Smallest;
}

// Whether solving voxel v again can give less than its current distance, when only its neighbour New has been settled
// since it was solved. False is certain, true may be wrong. The combinations without New were all tried before: their
// solutions are not below the current distance. A solution with New is one of
//   - the step from New alone, or the smallest step of the combination (when d <= 0): at least the smallest step of all
//     the settled neighbours;
//   - -b + sqrt(d)/(2a), at least -b, which is a sum of non-negative terms that includes 2*Distance[New]/Pix^2. The
//     rounding of sums keeps this order, so it holds for the floats as computed.
// Current: the distance of v. New: position of that neighbour in Known and Value (as for SolveDistance).
inline bool CanLower(float Current, const bool * Known, const float * Value, int New, const float * PixDim) {
    if (2 * Value[New] / Square(PixDim[New / 2]) < Current) return true;
    if (!(Current <= 1E18f)) return true;   // SmallestStep of SolveDistance starts at 1E18
    for (int n = 0; n < 6; n++)
        if (Known[n] && PixDim[n / 2] + Value[n] < Current) return true;
    return false;
}

inline float SolveDistance(int Index, const int * Status, const float * Distance, const int * Dim, const int * Shift,
                           const float * PixDim, float MaxDistance) {
    int Neighbours[6];
    SixNeighbours(Neighbours, Index, Dim, Shift);
    bool Known[6];
    float Value[6];
    for (int n = 0; n < 6; n++) {
        Known[n] = Neighbours[n] != Index && Status[Neighbours[n]] < 1;
        Value[n] = Distance[Neighbours[n]];
    }
    return SolveDistance(Known, Value, PixDim, MaxDistance);
}

struct FrontEntry {
    float Distance;
    unsigned Order;   // rank of the insertion
    int Voxel;
};
// std::priority_queue returns the largest element: "less" means "comes later".
struct ComesLater {
    bool operator()(const FrontEntry & a, const FrontEntry & b) const {
        return a.Distance > b.Distance || (a.Distance == b.Distance && a.Order > b.Order);
    }
};

// The entries of the front, first the smallest in (distance, insertion) order: that of one heap with all of them. The
// entries are put in buckets of increasing distance, and only those of the buckets reached so far are in a heap. New
// entries are mostly a voxel further than the current one, so the heap stays small and most insertions are an append.
class BucketFront {
public:
    explicit BucketFront(float Width) : Scale(1 / Width), Current(0), Later(0), Heads(NumbBuckets, -1) {}
    bool empty() const { return Reached.empty() && Later == 0; }
    void push(const FrontEntry & Entry) {
        const int Bucket = BucketOf(Entry.Distance);
        if (Bucket <= Current) {
            Reached.push_back(Entry);
            std::push_heap(Reached.begin(), Reached.end(), ComesLater());
        } else {
            const Waiting New = {Entry, Heads[Bucket]};
            Heads[Bucket] = (int)Pool.size();
            Pool.push_back(New);
            Later++;
        }
    }
    const FrontEntry & top() {   // not when empty
        while (Reached.empty()) {
            for (int k = Heads[++Current]; k >= 0; k = Pool[k].Next) Reached.push_back(Pool[k].Entry);
            Later -= Reached.size();
            std::make_heap(Reached.begin(), Reached.end(), ComesLater());
            if (Later == 0) Pool.clear();   // no list is left
        }
        return Reached.front();
    }
    void pop() {
        top();
        std::pop_heap(Reached.begin(), Reached.end(), ComesLater());
        Reached.pop_back();
    }
private:
    struct Waiting { FrontEntry Entry; int Next; };   // Next: position in Pool of another entry of the bucket, or -1
    enum { NumbBuckets = 1 << 14 };
    // Never decreases with the distance; the last bucket takes all the large ones
    int BucketOf(float Distance) const {
        const float Position = Distance * Scale;
        return Position < NumbBuckets - 1 ? (Position > 0 ? (int)Position : 0) : NumbBuckets - 1;
    }
    float Scale;
    int Current;                      // the last bucket reached
    size_t Later;                     // entries in the buckets after it
    std::vector<int> Heads;
    std::vector<Waiting> Pool;
    std::vector<FrontEntry> Reached;
};

// What the marching knows of one voxel, together in memory because it is read together
struct MarchingVoxel {
    float Distance;
    signed char Status;   // as below; 3 for the layer around the volume, which is never settled and never read as such
    bool Allowed;         // can be settled: inside the image and the mask
    bool Solved;          // solved with all the neighbours settled at that time
    bool Awaited;         // needed and not settled yet
};

// The part of the image that the marching can read or change, with a layer around it: every voxel then has six
// neighbours at fixed offsets. With a Mask it is the box around the mask and one voxel more on every side (the
// distances of the settled voxels next to the mask are read too).
class MarchingVolume {
public:
    MarchingVolume(int * Status, float * Distance, const int * Dim, const bool * Mask)
        : ImageStatus(Status), ImageDistance(Distance), DimX(Dim[0]), DimY(Dim[1]) {
        int First[3] = {0, 0, 0}, Last[3] = {Dim[0] - 1, Dim[1] - 1, Dim[2] - 1};
        if (Mask != NULL) FindBox(Mask, Dim, First, Last);
        for (int d = 0; d < 3; d++) {
            Origin[d] = First[d];
            Size[d] = std::max(Last[d] - First[d] + 1, 0);
        }
        Row = Size[0] + 2;
        Plane = Row * (Size[1] + 2);
        const MarchingVoxel Around = {0, 3, false, false, false};
        Voxels.assign((size_t)Plane * (Size[2] + 2), Around);
        for (int z = 0; z < Size[2]; z++) for (int y = 0; y < Size[1]; y++) {
            const int i = ImageRow(y, z);
            MarchingVoxel * V = &Voxels[VolumeRow(y, z)];
            for (int x = 0; x < Size[0]; x++) {
                V[x].Distance = Distance[i + x];
                V[x].Status = (signed char)Status[i + x];
                V[x].Allowed = Mask == NULL || Mask[i + x];
            }
        }
    }
    // Position in the volume of a voxel of the image, or -1
    int Position(int Index) const {
        const int z = Index / (DimX * DimY), InSlice = Index - z * DimX * DimY, y = InSlice / DimX;
        const int c[3] = {InSlice - y * DimX - Origin[0], y - Origin[1], z - Origin[2]};
        for (int d = 0; d < 3; d++) if (c[d] < 0 || c[d] >= Size[d]) return -1;
        return VolumeRow(c[1], c[2]) + c[0];
    }
    void CopyBack() const {
        for (int z = 0; z < Size[2]; z++) for (int y = 0; y < Size[1]; y++) {
            const int i = ImageRow(y, z);
            const MarchingVoxel * V = &Voxels[VolumeRow(y, z)];
            for (int x = 0; x < Size[0]; x++) {
                ImageDistance[i + x] = V[x].Distance;
                ImageStatus[i + x] = V[x].Status;
            }
        }
    }
    std::vector<MarchingVoxel> Voxels;   // in the order of the image
    int Row, Plane;                      // offsets of the next voxel along y and z
private:
    static void FindBox(const bool * Mask, const int * Dim, int * First, int * Last) {
        for (int d = 0; d < 3; d++) { First[d] = Dim[d]; Last[d] = -1; }
        for (int z = 0, Start = 0; z < Dim[2]; z++) for (int y = 0; y < Dim[1]; y++, Start += Dim[0]) {
            const bool * Begin = Mask + Start, * End = Begin + Dim[0], * In = std::find(Begin, End, true);
            if (In == End) continue;
            int x = Dim[0] - 1;
            while (!Begin[x]) x--;
            First[0] = std::min(First[0], (int)(In - Begin)); Last[0] = std::max(Last[0], x);
            First[1] = std::min(First[1], y); Last[1] = std::max(Last[1], y);
            First[2] = std::min(First[2], z); Last[2] = z;
        }
        if (Last[0] < 0) { std::fill(First, First + 3, 0); return; }   // empty mask: nothing to settle
        for (int d = 0; d < 3; d++) { First[d] = std::max(First[d] - 1, 0); Last[d] = std::min(Last[d] + 1, Dim[d] - 1); }
    }
    int ImageRow(int y, int z) const { return Origin[0] + DimX * (Origin[1] + y + DimY * (Origin[2] + z)); }
    int VolumeRow(int y, int z) const { return 1 + Row * (y + 1) + Plane * (z + 1); }
    int * ImageStatus;
    float * ImageDistance;
    int DimX, DimY, Origin[3], Size[3];
};

// IterFastMarchingMap: settles the voxels in increasing distance. Status: 0 settled, 1 next to a settled voxel,
// 2 not reached. With a Mask, only its voxels are settled; without one, the front starts from the voxels of status 1.
//
// Needed (optional): the only voxels whose distance the caller reads. The marching stops when they are all settled.
// Their distances are those of the full marching: a voxel is settled with its smallest entry (or keeps a distance
// below that), later entries are only made for voxels not settled, so its distance never changes afterwards. The
// other voxels may be left with a provisional distance.
inline void FastMarching(int * Status, float * Distance, const int * Dim, const int * Shift, const float * PixDim,
                         int & Iteration, const bool * Mask, float MaxDistance, const std::vector<int> * Needed = NULL) {
    const int numel = Dim[0] * Dim[1] * Dim[2];
    (void)Shift;
    MarchingVolume Volume(Status, Distance, Dim, Mask);
    MarchingVoxel * const Voxels = Volume.Voxels.data();
    const int Offsets[6] = {-1, 1, -Volume.Row, Volume.Row, -Volume.Plane, Volume.Plane};   // order of SixNeighbours
    size_t NumbAwaited = 0;
    if (Needed != NULL) {
        for (size_t k = 0; k < Needed->size(); k++) {
            if (Status[(*Needed)[k]] == 0) continue;
            const int v = Volume.Position((*Needed)[k]);
            if (v >= 0) {
                if (Voxels[v].Awaited) continue;
                Voxels[v].Awaited = true;
            }   // outside the volume it is never settled: everything is
            NumbAwaited++;
        }
        if (NumbAwaited == 0) return;
    }
    // Entries of the start: those at the largest distance (the voxels not reached) apart, in voxel order. The latter
    // are not listed: they are those that Starts() finds at that distance, and read again only if the front runs empty.
    const int NumbVoxels = (int)Volume.Voxels.size();
    auto Starts = [&](const MarchingVoxel & V) { return V.Allowed && (Mask != NULL ? V.Status > 0 : V.Status == 1); };
    size_t NumbStarting = 0, FarLeft = 0;
    float Largest = 0;
    for (int v = 0; v < NumbVoxels; v++) {
        if (!Starts(Voxels[v])) continue;
        Largest = NumbStarting++ == 0 ? Voxels[v].Distance : std::max(Largest, Voxels[v].Distance);
    }
    if (NumbStarting == 0) return;
    std::vector<std::pair<float, int> > Near;
    std::vector<uint64_t> IsFar((size_t)NumbVoxels / 64 + 1, 0);
    for (int v = 0; v < NumbVoxels; v++) {
        if (!Starts(Voxels[v])) continue;
        if (Voxels[v].Distance < Largest) Near.push_back(std::make_pair(Voxels[v].Distance, v));
        else { IsFar[v / 64] |= (uint64_t)1 << (v % 64); FarLeft++; }
    }
    std::sort(Near.begin(), Near.end());   // equal distances: by voxel, their insertion order

    BucketFront Front(std::min(PixDim[0], std::min(PixDim[1], PixDim[2])) / 32);
    bool Regular = true;                  // no voxel was settled, or changed after that, without solving its neighbours
    unsigned Order = 0;
    size_t NextNear = 0;
    int NextFar = 0;                      // where to look for the next one of IsFar
    int Iter = 1;
    bool ToDo = true;
    while (ToDo) {
        // First entry in (distance, insertion) order; the entries of the start were inserted before all others
        const bool HasNear = NextNear < Near.size(), HasStart = HasNear || FarLeft > 0;
        const float StartDistance = HasNear ? Near[NextNear].first : Largest;
        float First;
        int Voxel;
        if (HasStart && (Front.empty() || StartDistance <= Front.top().Distance)) {
            First = StartDistance;
            if (HasNear) {
                Voxel = Near[NextNear++].second;
            } else {
                while (!(IsFar[NextFar / 64] >> (NextFar % 64) & 1)) NextFar++;
                Voxel = NextFar++;
                FarLeft--;
            }
        } else {
            First = Front.top().Distance;
            Voxel = Front.top().Voxel;
            Front.pop();
        }
        const bool BelowLimit = Iter < numel;   // the original tests the limit before it counts the voxel just settled
        MarchingVoxel & Settled = Voxels[Voxel];
        if (Settled.Status == 0) {
            if (First < Settled.Distance) {
                std::cout << "Oups pb in 0 status update...";
                Settled.Distance = First;
                Regular = false;
            }
        } else if (First <= Settled.Distance) {
            Settled.Status = 0;
            Settled.Distance = First;
            for (int n = 0; n < 6; n++)
                if (Voxels[Voxel + Offsets[n]].Status == 2) Voxels[Voxel + Offsets[n]].Status = 1;
            for (int n = 0; n < 6; n++) {
                const int v = Voxel + Offsets[n];
                MarchingVoxel & V = Voxels[v];
                if (V.Status == 0 || !V.Allowed) continue;
                bool Known[6];
                float Value[6];
                for (int m = 0; m < 6; m++) {
                    const MarchingVoxel & Neighbour = Voxels[v + Offsets[m]];
                    Known[m] = Neighbour.Status < 1;
                    Value[m] = Neighbour.Distance;
                }
                // Voxel is the neighbour of v on the other side of the same axis
                if (Regular && V.Solved && !CanLower(V.Distance, Known, Value, n ^ 1, PixDim)) continue;
                V.Solved = true;
                const float Solution = SolveDistance(Known, Value, PixDim, MaxDistance);
                if (Solution < V.Distance) {
                    V.Distance = Solution;
                    if (V.Status == 1) {
                        const FrontEntry Entry = {Solution, Order++, v};
                        Front.push(Entry);
                    }
                }
            }
            Iter++;
        } else {
            Settled.Status = 0;   // an entry above the current distance
            Regular = false;
        }
        if (Settled.Awaited) {   // settled just now
            Settled.Awaited = false;
            if (--NumbAwaited == 0) break;
        }
        ToDo = (NextNear < Near.size() || FarLeft > 0 || !Front.empty()) && BelowLimit;
    }
    Volume.CopyBack();
    Iteration = Iter;
}

// CreateBorderFromBool: the voxels of Object at the edge of the image or with one of their 26 neighbours outside
// Object. The caller owns the array (delete []).
inline bool * Border(const bool * Object, const int * Dim, const int * Shift) {
    const int numel = Dim[0] * Dim[1] * Dim[2];
    bool * Result = new bool[numel];
    int Inside = 0;
    for (int i = 0; i < numel; i++) {
        Result[i] = false;
        Inside += Object[i];
    }
    int Offsets[26], NumbOffsets = 0;
    for (int z = -1; z <= 1; z++)
        for (int y = -1; y <= 1; y++)
            for (int x = -1; x <= 1; x++)
                if (x || y || z) Offsets[NumbOffsets++] = x * Shift[0] + y * Shift[1] + z * Shift[2];
    const bool FromOutside = Inside > numel / 2;   // mark from the rarer class
    int i = 0;
    for (int z = 0; z < Dim[2]; z++) {
        for (int y = 0; y < Dim[1]; y++) {
            const bool EdgeRow = z == 0 || z == Dim[2] - 1 || y == 0 || y == Dim[1] - 1;
            for (int x = 0; x < Dim[0]; x++, i++) {
                const bool Edge = EdgeRow || x == 0 || x == Dim[0] - 1;
                if (Object[i]) {
                    if (Edge) {
                        Result[i] = true;
                    } else if (!FromOutside) {
                        for (int n = 0; n < 26 && !Result[i]; n++) Result[i] = !Object[i + Offsets[n]];
                    }
                } else if (FromOutside) {
                    if (!Edge) {
                        for (int n = 0; n < 26; n++)
                            if (Object[i + Offsets[n]]) Result[i + Offsets[n]] = true;
                    } else {
                        for (int c = std::max(z - 1, 0); c <= std::min(z + 1, Dim[2] - 1); c++)
                            for (int b = std::max(y - 1, 0); b <= std::min(y + 1, Dim[1] - 1); b++)
                                for (int a = std::max(x - 1, 0); a <= std::min(x + 1, Dim[0] - 1); a++) {
                                    const int v = a * Shift[0] + b * Shift[1] + c * Shift[2];
                                    if (Object[v]) Result[v] = true;
                                }
                    }
                }
            }
        }
    }
    return Result;
}

// Erosion (Value true) or dilation (Value false) of In along each axis separately: a voxel equal to Value changes if one
// of the KernelSize voxels around it on a line along an axis, inside the image, is not Value. Every axis looks at In,
// not at the result of the axis before. In has one byte 0 or 1 per voxel, as bool; the caller owns the result (delete []).
inline bool * AxisErosion(const bool * In, int KernelSize, const std::vector<int> & Dim, bool Value) {
    long numel = 1;
    for (size_t c = 0; c < Dim.size(); c++) numel *= Dim[c];
    bool * Result = new bool[numel];
    std::copy(In, In + numel, Result);
    long Stride = 1;
    for (size_t c = 0; c < Dim.size(); c++) {
        const long Line = Stride * Dim[c];
        for (int k = 0; k < KernelSize; k++) {
            const int Offset = k - KernelSize / 2;
            if (Offset == 0) continue;                                // the voxel itself
            const long First = std::max(0, -Offset) * Stride, Last = std::min(Dim[c], Dim[c] - Offset) * Stride;
            for (long Start = 0; Start < numel; Start += Line) {
                bool * R = Result + Start;
                const bool * I = In + Start + Offset * Stride;
                if (Value) for (long i = First; i < Last; i++) R[i] = R[i] & I[i];
                else for (long i = First; i < Last; i++) R[i] = R[i] | I[i];
            }
        }
        Stride = Line;
    }
    return Result;
}

}  // namespace bamos_distance
#endif
