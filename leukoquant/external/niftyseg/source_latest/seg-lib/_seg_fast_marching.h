// [leukoquant patch] The marching loop of DoubleEuclideanDistance_3D: same bits as the original, less work.
//
// The original keeps its front in a std::multimap, with one allocation and one walk through a tree of millions of
// entries per insertion. Here the front is a set of buckets of increasing time, and a bucket is sorted when it is reached.
// Entries come out ordered by (time, order of insertion), which is the order of a multimap (equal keys stay in insertion
// order), so the voxels are settled in the same order and every solution sees the same neighbours. As the next voxels are
// known, the memory around them is fetched ahead: the front is spread over the image, and waiting for memory was most
// of the time.
//
// A voxel is only solved again if the time of one of its neighbours changed since the last time: the solution depends on
// nothing else, so it would be the same one, which is not below the current time and would be thrown away.
//
// tests/test_seg_fast_marching.cpp compares it with a verbatim copy of the original.
#pragma once

#include <math.h>
#include <stdint.h>
#include <string.h>

#include <algorithm>
#include <cstddef>
#include <vector>

namespace seg_fast_marching
{

// An entry of the front. Key: the time in the high half, the rank of the insertion in the low half, so that comparing
// keys is comparing (time, insertion).
struct FrontEntry
{
    uint64_t Key;
    int Voxel;
    int Next;     // position in the pool of another entry of the same bucket, or -1
    float Time;
};
inline bool ComesBefore(const FrontEntry & a, const FrontEntry & b)
{
    return a.Key < b.Key;
}
inline bool ComesAfter(const FrontEntry & a, const FrontEntry & b)
{
    return a.Key > b.Key;
}

// Unsigned integers in the order of the floats: the bits of the positive ones are, those of the negative ones run
// backwards. Zero has two representations that are equal as floats; adding +0 leaves only one.
inline uint32_t Sortable(float Time)
{
    const float Same = Time + 0.0f;
    uint32_t Bits;
    memcpy(&Bits, &Same, sizeof(Bits));
    return Bits >> 31 ? ~Bits : Bits | 0x80000000u;
}

// The entries of the front, first the smallest in (time, insertion) order.
class BucketFront
{
public:
    // Width: range of times of one bucket. It only matters for the speed.
    explicit BucketFront(float Width)
        : Scale(1 / Width), Current(0), Later(0), NextSorted(0), Inserted(0), Heads(NumbBuckets, -1) {}

    void push(float Time, int Voxel)
    {
        const int Bucket = BucketOf(Time);
        FrontEntry Entry = {(uint64_t)Sortable(Time) << 32 | Inserted++, Voxel, -1, Time};
        if (Bucket <= Current)   // rare: a new entry is mostly later than the voxel being settled by more than a bucket
        {
            Added.push_back(Entry);
            std::push_heap(Added.begin(), Added.end(), ComesAfter);   // the heap functions put the "largest" first
        }
        else
        {
            Entry.Next = Heads[Bucket];
            Heads[Bucket] = (int)Pool.size();
            Pool.push_back(Entry);
            Later++;
        }
    }

    // Takes the first entry out; false if there is none
    bool pop(FrontEntry & First)
    {
        if (NextSorted == Sorted.size() && Added.empty() && !NextBucket())
            return false;
        if (!Added.empty() && (NextSorted == Sorted.size() || Added.front().Key < Sorted[NextSorted].Key))
        {
            First = Added.front();
            std::pop_heap(Added.begin(), Added.end(), ComesAfter);
            Added.pop_back();
        }
        else
            First = Sorted[NextSorted++];
        return true;
    }

    // The voxel that comes out after Distance others if nothing is added; -1 if it is not in this bucket
    int Ahead(size_t Distance) const
    {
        return NextSorted + Distance < Sorted.size() ? Sorted[NextSorted + Distance].Voxel : -1;
    }

private:
    enum { NumbBuckets = 1 << 14 };

    // Sorts the entries of the next bucket that has some; false if there is none
    bool NextBucket()
    {
        Sorted.clear();
        NextSorted = 0;
        if (Later == 0)
            return false;
        while (Heads[++Current] < 0)
            ;
        for (int k = Heads[Current]; k >= 0; k = Pool[k].Next)
            Sorted.push_back(Pool[k]);
        std::sort(Sorted.begin(), Sorted.end(), ComesBefore);
        Later -= Sorted.size();
        if (Later == 0)
            Pool.clear();   // no list is left
        return true;
    }

    // Never decreases with the time; the last bucket takes all the large ones
    int BucketOf(float Time) const
    {
        const float Position = Time * Scale;
        return Position < NumbBuckets - 1 ? (Position > 0 ? (int)Position : 0) : NumbBuckets - 1;
    }

    float Scale;
    int Current;         // the last bucket reached
    size_t Later;        // entries in the buckets after it
    size_t NextSorted;   // the first one of Sorted that is still in the front
    uint32_t Inserted;   // number of insertions: a voxel gets a few at most, far from the limit
    std::vector<int> Heads;
    std::vector<FrontEntry> Pool, Sorted, Added;   // of the later buckets; of the current one; added to the current one
};

// CalcGeoTime_long, in the same order of operations (the result must have the same bits).
// Offsets: the 6 neighbours, two per axis.
inline float Solve(const float * Time, float Speed, const int * Offsets, float Max)
{
    float Chosen[3], average = 0.0f, counter = 0.0f, a = 0.0f, c = 0.0f;
    int NumbChosen = 0;
    for (int i = 0; i < 6; i += 2)
    {
        const float First = Time[Offsets[i]], Second = Time[Offsets[i + 1]];
        if ((First < Max && First > 0) || (Second < Max && Second > 0))
        {
            Chosen[NumbChosen] = First < Second ? First : Second;
            average += Chosen[NumbChosen++];
            counter += 1.0f;
        }
    }
    average = average / counter;
    for (int k = 0; k < NumbChosen; k++)
    {
        const float Difference = Chosen[k] - average;
        a += 1.0f;
        c += Difference * Difference;
    }
    c -= Speed;
    if ((-4.0f * a * c) > 0)
        return sqrtf(-4.0f * a * c) / (2.0f * a) + average;
    return average;
}

inline void FetchAhead(const void * Address)
{
#if defined(__GNUC__)
    __builtin_prefetch(Address);
#else
    (void)Address;
#endif
}

// Settles the voxels in increasing time from the seeds (Seed true, Time 0); Time is Max for the others. Voxels of
// Border (the faces of the image) are never settled. Speeds: one per voxel, or NULL for 1 everywhere.
//
// Limit (optional, a small whole number, only with a speed of 1): for a caller that only needs the times below Limit. The
// result is min(Limit, time of the full marching) for every voxel. The marching stops when all of these are certain:
//   - the voxels settled so far have their final time: it never changes, and they were settled as in the full marching;
//   - the others end at Limit or later. At the stop, every time that a later solution can use is at least Limit: those of
//     the voxels not settled are, as the first entry of the front is; and no voxel below Limit has a neighbour that is not
//     settled, which is tested. A solution is the average of up to three such times, plus something that is not negative.
//     Sums and quotients of floats keep the order, and 2*Limit and 3*Limit are exact, so the computed average is not
//     below Limit either. So nothing below Limit can appear later.
inline void March(const bool * Seed, float * Time, const bool * Border, const float * Speeds, const int * Offsets,
                  long NumElements, float Max, float Limit = 0)
{
    const bool Limited = Limit > 0 && Limit < Max && Speeds == NULL;
    float NextTest = Limit;         // time of the front at which to test whether the marching can stop
    std::vector<int> BelowLimit;    // the voxels settled so far with a time below Limit
    enum { Open = 1, Changed = 2 };   // not settled and not of the border; the time of a neighbour changed since solved
    std::vector<unsigned char> State(NumElements);
    for (long v = 0; v < NumElements; v++)
        State[v] = (Seed[v] || Border[v]) ? 0 : Open | Changed;

    BucketFront Front(1.0f / 64);
    for (long v = 0; v < NumElements; v++)
    {
        if (!(State[v] & Open))
            continue;
        bool NextToSeed = false;
        for (int i = 0; i < 6 && !NextToSeed; i++)
            NextToSeed = Seed[v + Offsets[i]];
        if (NextToSeed)
        {
            Time[v] = (Speeds != NULL ? Speeds[v] : 1.0f) * 0.5F;
            Front.push(Time[v], (int)v);
        }
    }

    FrontEntry First;
    while (Front.pop(First))
    {
        // The lines of a voxel settled soon and of its neighbours along y and z
        const long Far = Front.Ahead(24);
        if (Far >= 0)
            for (int i = 1; i < 6; i++)
            {
                FetchAhead(Time + Far + Offsets[i]);
                FetchAhead(&State[Far + Offsets[i]]);
            }

        const long Settled = First.Voxel;
        if (First.Time != Time[Settled])
            continue;   // the voxel got a lower time after this entry
        if (Limited && First.Time >= NextTest)
        {
            // The voxels next to a seed need no test: they started in the front, with a time of 0.5
            bool Certain = Limit > 0.5f;
            for (size_t k = 0; k < BelowLimit.size() && Certain; k++)
                for (int i = 0; i < 6 && Certain; i++)
                    Certain = !(State[BelowLimit[k] + Offsets[i]] & Open);
            if (Certain)
                break;
            NextTest = First.Time + 0.25f;
        }
        State[Settled] = 0;
        if (Limited && First.Time < Limit)
            BelowLimit.push_back((int)Settled);
        for (int i = 0; i < 6; i++)
        {
            const long v = Settled + Offsets[i];
            if (State[v] != (Open | Changed))
                continue;
            State[v] = Open;
            const float New = Solve(Time + v, Speeds != NULL ? Speeds[v] : 1.0f, Offsets, Max);
            if (New < Time[v] && New < Max)
            {
                Time[v] = New;
                Front.push(New, (int)v);
                for (int k = 0; k < 6; k++)
                    State[v + Offsets[k]] |= Changed;
            }
        }
    }
    if (Limited)
        for (long v = 0; v < NumElements; v++)
            Time[v] = Time[v] < Limit ? Time[v] : Limit;
}

}  // namespace seg_fast_marching
