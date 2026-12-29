// [leukoquant] Test: _bamos_components.h leaves exactly the labels of the original functions of Seg_Analysis, copied
// verbatim in namespace original. Random blob and noise volumes, the 6, 18 and 26 neighbourhoods, both ways the
// callers number the seeds, and mazes that need more than 1000 sweeps (the original then stops half-way through a
// component, and the voxels left pending go to the next one). Exit code 0 on pass.
#include "_Seg_Analysis.h"
#include "_bamos_components.h"

#include <cstdio>
#include <cstring>
#include <memory>
#include <random>
#include <sstream>
#include <vector>
using namespace std;

namespace original {
void RecurseCompLabel(float * Data, int * PositionTmp, int Label, int * ComponentsLabel,int Neigh,int * Dim,int * Shift, float thresh,int& Times){
    int numel=Dim[0]*Dim[1]*Dim[2];
    if(Times==1000){
        cout<<"Have to go out"<<endl;
        return;
    }
    else{
        for(int i=0;i<numel;i++){
            if(PositionTmp[i]==1 && Times<1000){
                //            int * NeighboursToLook=GetListNeighboursToLook(i, Dim,Shift);
                int * NeighboursToLook=GetListNeighbours(i, Dim, Shift, Neigh);
                int CountNeighboursBelongingToSame=0;
                for(int n=0;n<Neigh;n++){
                    if(Data[NeighboursToLook[n]]>=thresh && ComponentsLabel[NeighboursToLook[n]]==0){
                        PositionTmp[NeighboursToLook[n]]=1;
                        ComponentsLabel[NeighboursToLook[n]]=Label;
                        CountNeighboursBelongingToSame++;
                    }
                }
                // cout<<CountNeighboursBelongingToSame<<" neighbours in same lesion"<<endl;
                delete [] NeighboursToLook;
                NeighboursToLook=NULL;
                PositionTmp[i]=2;
                //Times++;
                //            RecurseCompLabel(Data, PositionTmp, Label, ComponentsLabel, Dim, Shift, thresh,Times);
            }
        }
        Times++;
    }
    //    cout<<"Times is "<<Times<<endl;
    bool flag_pos1=0;
    for (int i=0; i<numel; i++) {
        if (PositionTmp[i]==1) {
            flag_pos1=1;
            //            cout<<"Still something in Position...";
            break;
        }
    }
    
    //    Times=0;
    if (flag_pos1) { // Recursive call on RecurseCompLabel, given the updated positionTmp and ComponentsLabel. Performed if there is still one voxel that has to be considered but has not been treated.
        RecurseCompLabel(Data, PositionTmp, Label, ComponentsLabel,Neigh, Dim, Shift,thresh,Times);
    }
    return;
    //
}

void RelabelComponents(int * ComponentsLabel, int * Dim){
    int numel=Dim[0]*Dim[1]*Dim[2];
    int maxLabel=GetMaxLabel(ComponentsLabel, numel);
    bool flag_change=0;
    for (int l=0 ; l<maxLabel; l++) {
        int Size=GetLabelSize(l+1, ComponentsLabel, numel);
        if (Size==0) {
            flag_change=1;
            for (int i=0; i<numel; i++) {
                if (ComponentsLabel[i]>l+1) {
                    ComponentsLabel[i]--;
                }
            }
        }
    }
    if (flag_change) { // Recursive call to RelabelComponents.
        cout<<"Again change... "<<endl;
        RelabelComponents(ComponentsLabel, Dim);
    }
    
}

int * GetVolumeLabels(int * ComponentLabel, int numel){
    int maxLabel=-1;
    for(int i=0;i<numel;i++){
        if(ComponentLabel[i]>maxLabel){
            maxLabel=ComponentLabel[i];
        }
    }
    if(maxLabel==0){
        return NULL;
    }
    int * VolumeLabels=new int [maxLabel];
    for(int l=0;l<maxLabel;l++){
        VolumeLabels[l]=0;
    }
    for(int l=1;l<=maxLabel;l++){
        int TmpVolume=0;
        for(int i=0;i<numel;i++){
            if(ComponentLabel[i]==l){
                TmpVolume++;
            }
        }
        VolumeLabels[l-1]=TmpVolume;
    }
    return VolumeLabels;
}

void RefineNeighbourhood(int * ComponentLabel, int * Dim, int * Shift){
    int numel = Dim[0]*Dim[1]*Dim[2];
    int maxLabel=GetMaxLabel(ComponentLabel, numel);
    int CountRefinedExcluded=0;
    for (int l=0; l<maxLabel; l++) {
        vector<int> IndicesLabel=GetListIndicesLabel(ComponentLabel,Dim,l+1);
        int sizeLabel=IndicesLabel.size();
        if (sizeLabel>0) {
            bool flag_accept=IsCoherentEnough(IndicesLabel,Dim,Shift);
            if (!flag_accept) {
                CountRefinedExcluded++;
                for (int i=0; i<sizeLabel; i++) {
                    ComponentLabel[IndicesLabel[i]]=0;
                }
            }
        }
    }
    //    cout<<"RefinedNeighborhood excluded is "<<CountRefinedExcluded<<endl;
}
}  // namespace original

static int Checks = 0, Failures = 0;
static void Check(bool ok, const char * What) { Checks++; if (!ok) { Failures++; fprintf(stderr, "FAIL %s\n", What); } }
static bool Same(const vector<int> & a, const vector<int> & b) { return a == b; }

// The labelling loop of ComponentLabeling, with the original recursion or the new growth. SeedBefore: the seed gets
// the label before the counter is increased (the float * overload) or after (the nifti_image overload).
static vector<int> Label(vector<float> & Image, int Neigh, int * Dim, int * Shift, bool SeedBefore, bool New) {
    const int numel = Dim[0] * Dim[1] * Dim[2];
    vector<int> Position(numel, 0), Labels(numel, 0), Pending;
    int Count = 0;
    for (int x = 0; x < Dim[0]; x++) for (int y = 0; y < Dim[1]; y++) for (int z = 0; z < Dim[2]; z++) {
        const int i = x * Shift[0] + y * Shift[1] + z * Shift[2];
        if (Image[i] > 0.5f && Position[i] == 0 && Labels[i] == 0) {
            Position[i] = 1;
            Labels[i] = SeedBefore ? Count : Count + 1;
            Count++;
            int Times = 0;
            if (New) { Pending.push_back(i); bamos_components::GrowComponent(&Image[0], &Position[0], Count, &Labels[0], Neigh, Dim, Shift, 0.5f, Pending); }
            else original::RecurseCompLabel(&Image[0], &Position[0], Count, &Labels[0], Neigh, Dim, Shift, 0.5f, Times);
        }
    }
    return Labels;
}

static void TestImage(vector<float> Image, int nx, int ny, int nz, const char * Name) {
    int Dim[3] = {nx, ny, nz}, Shift[3] = {1, nx, nx * ny};
    vector<int> Candidates;
    for (int x = 0; x < nx; x++) for (int y = 0; y < ny; y++) for (int z = 0; z < nz; z++)
        if (Image[x + nx * (y + ny * z)] > 0.5f) Candidates.push_back(x + nx * (y + ny * z));
    Check(Same(Candidates, bamos_components::SeedCandidates(&Image[0], Dim, 0.5f)), "order of the seeds");
    const int numel = nx * ny * nz, Neighs[3] = {6, 18, 26};
    for (int k = 0; k < 3; k++) for (int SeedBefore = 0; SeedBefore < 2; SeedBefore++) {
        vector<int> A = Label(Image, Neighs[k], Dim, Shift, SeedBefore, false), B = Label(Image, Neighs[k], Dim, Shift, SeedBefore, true);
        Check(Same(A, B), "component growth");
        original::RefineNeighbourhood(&A[0], Dim, Shift); bamos_components::RemoveIncoherent(&B[0], Dim, Shift);
        Check(Same(A, B), "incoherent components");
        int maxLabel = GetMaxLabel(&A[0], numel);
        unique_ptr<int[]> VA(original::GetVolumeLabels(&A[0], numel)), VB(bamos_components::VolumeLabels(&B[0], numel));
        Check((!VA && !VB) || (VA && VB && memcmp(VA.get(), VB.get(), maxLabel * sizeof(int)) == 0), "volumes");
        original::RelabelComponents(&A[0], Dim); bamos_components::CloseLabelGaps(&B[0], numel);
        Check(Same(A, B), "label gaps");
        if (k == 0 && SeedBefore == 1) fprintf(stderr, "%s: %d labels\n", Name, GetMaxLabel(&A[0], numel));
    }
}

int main() {
    // The original functions print a line per recursion: keep the log readable.
    ostringstream Sink; streambuf * Old = cout.rdbuf(Sink.rdbuf());
    mt19937 Rng(7);
    uniform_real_distribution<float> U(0.f, 1.f);
    const float Density[4] = {0.05f, 0.2f, 0.32f, 0.6f};
    for (int d = 0; d < 4; d++) {
        vector<float> Noise(23 * 19 * 17);
        for (size_t i = 0; i < Noise.size(); i++) Noise[i] = U(Rng) < Density[d] ? (U(Rng) < 0.1f ? 0.5f : 0.9f) : 0.1f;   // some exactly at the threshold
        TestImage(Noise, 23, 19, 17, "noise");
    }
    TestImage(vector<float>(8 * 8 * 8, 0.f), 8, 8, 8, "empty");
    // Comb-like snake in the y-x plane, walked against the memory order half of the time: thousands of sweeps.
    const int N = 81;
    vector<float> Maze(N * N * 3, 0.f);
    for (int x = 0; x < N; x++) for (int y = 0; y < N; y++) {
        const bool Wall = x % 2 == 1 && y != ((x / 2) % 2 == 0 ? N - 1 : 0);
        if (!Wall) Maze[x + N * y + N * N] = 1.f;
    }
    Maze[N * N * 2 + 40] = 1.f; Maze[5] = 1.f; Maze[N * 70 + 60] = 1.f;   // later components, to receive pending voxels
    TestImage(Maze, N, N, 3, "maze");
    cout.rdbuf(Old);
    Check(Sink.str().find("Have to go out") != string::npos, "the sweep limit is exercised");
    printf("%d checks, %d failures\n", Checks, Failures);
    return Failures == 0 ? 0 : 1;
}
