// [leukoquant] Test: _bamos_distance.h gives exactly the bits of the original fast marching and border functions of
// Seg_Analysis, copied verbatim in namespace original. Random objects and masks, anisotropic voxels, flat volumes,
// with and without a mask, many equal distances. Exit code 0 on pass.
#include "_Seg_Analysis.h"
#include "_bamos_distance.h"

#include <cstdio>
#include <cstring>
#include <map>
#include <memory>
#include <random>
#include <vector>
using namespace std;

static float MaxDistanceValue=1E18;
namespace original {
static float pow_int(const float base, int exp){   // as in _seg_BiasCorrection.cpp
    if(exp==0){return 1;}
    float result = base;
    while (--exp){result *= base;}
    return result;
}

float SolveQuadraticForDistance(int Index, int * Status, float * DistanceFinal, int * Dim, int * Shift, float * PixDim){
    // First determine list of 6 neighbours for considered index
    int ListNeighbours[6];
    GetListNeighbours_bis(ListNeighbours, Index, Dim, Shift, 6);
    //    int * ListNeighbours=GetListNeighbours(Index, Dim, Shift, 6);
    // Initialise list of Possible solution (8 since 8 possibilities for the quadrants)
    //    float * PossibleDist=new float[8];
    float PossibleDist[8];
    for (int p=0; p<8; p++) { // Distance cannot be negative so easy way to check afterwards
        PossibleDist[p]=-1;
    }
    // Solving for each quadrant, remembering that in Neighbours for 6 it is first on x, then on y then on z
    // Use CombinationBis defined in TreeEM to get the possible combinations of 3 among 6
    //    int * Possibilities=new int[3];
    int Possibilities[3];
    for (int d=0; d<3; d++) {
        Possibilities[d]=2;
    }
    TreeEM Tmp;
    int * Combinations=Tmp.CombinationBis(Possibilities,3);
    // Loop over the eight possibilities to solve for Possible Dist
    for (int p=0; p<8; p++) {
        // Check how many of the considered neighbours can be used/ are known
        vector<int> Known;
        int NeighboursConsidered [3];
        for (int l=0; l<3; l++) {
            NeighboursConsidered[l]=ListNeighbours[Combinations[l+3*p]+(int)pow_int(2,l)*(l>0)];
            if (NeighboursConsidered[l]!=Index) {
                if (Status[NeighboursConsidered[l]]<1 ) {
                    Known.push_back(l);
                }
            }
        }
        int CountKnown=Known.size();
        if (CountKnown==0) {
            PossibleDist[p]=MaxDistanceValue;
        }
        else if(CountKnown==1){
            PossibleDist[p]=PixDim[Known[0]]+DistanceFinal[NeighboursConsidered[Known[0]]];
        }
        else{ // Here we have to solve the quadratic equation if possible
            float a=0;
            float b=0;
            float c=0;
            float d=0;
            for (int k=0; k<CountKnown; k++) {
                a+=pow_int(1/PixDim[Known[k]], 2);
                b-=2*DistanceFinal[NeighboursConsidered[Known[k]]]/pow_int(PixDim[Known[k]],2);
                c+=pow_int(DistanceFinal[NeighboursConsidered[Known[k]]]/PixDim[Known[k]], 2);
            }
            d=pow_int(b, 2)-4*a*(c-1);
            if (d>0) {
                PossibleDist[p]=(-b+sqrtf(d)/(2*a));
            }
            else{
                float minTest=1E18;
                for (int k=0; k<CountKnown; k++) {
                    if (PixDim[Known[k]]+DistanceFinal[NeighboursConsidered[Known[k]]]<minTest) {
                        minTest=PixDim[Known[k]]+DistanceFinal[NeighboursConsidered[Known[k]]];
                    }
                }
                PossibleDist[p]=minTest;
            }
        }
    }
    // Now take the minimum from all the Possible dist
    float minDistResult=1E18;
    for (int p=0; p<8; p++) {
        if (PossibleDist[p]<minDistResult && PossibleDist[p]>0) {
            minDistResult=PossibleDist[p];
        }
    }
    // Clearing memory
    delete [] Combinations;
    //    delete [] PossibleDist;
    //    delete [] ListNeighbours;
    //    delete [] Possibilities;
    Combinations=NULL;
    //    PossibleDist=NULL;
    //    ListNeighbours=NULL;
    //    Possibilities=NULL;
    
    return minDistResult;
}

void IterFastMarchingMap(int * Status, float * DistanceFinal, int * Dim, int * Shift, float * PixDim, int & Iteration, bool * Mask){
    
    typedef std::multimap <float, int> MapLengthType;
    typedef std::pair <float, int> PairType;
    MapLengthType MapLength;
    MapLengthType::iterator first_element=MapLength.begin();
    
    // First Initialisation of the MapFromBorder
    int numel=Dim[0]*Dim[1]*Dim[2];
    if (Mask!=NULL) {
        for (int n=0; n<numel; n++) {
            if(Mask[n]==1){
            if (Status[n]>0 && Mask[n]==1) {
                MapLength.insert(PairType(DistanceFinal[n],n));
            }
            }
        }
    }
    else{
        for (int n=0; n<numel; n++) {
            if (Status[n]==1) {
                MapLength.insert(PairType(DistanceFinal[n],n));
            }
        }
    }
    if (MapLength.size()==0){
        return ;
    }
    first_element=MapLength.begin();
    bool flag_todo=1;
    int Iter=1;
    while (flag_todo>0) {
        if(Status[first_element->second]==0){
            if(first_element->first<DistanceFinal[first_element->second]){
                cout<< "Oups pb in 0 status update...";
                DistanceFinal[first_element->second]=first_element->first;
            }
            if (first_element->first>=250) {
//                cout<<"Problem to check"<<endl;
            }
            MapLength.erase(first_element);
            first_element=MapLength.begin();
            if (MapLength.size()<=0) {
                flag_todo=0;
            }
            flag_todo*=(Iter<numel);
        }
        else if (first_element->first<=DistanceFinal[first_element->second]) {
            if (first_element->first>=250) {
//                cout<<"To check !"<<endl;
            }
            Status[first_element->second]=0;
            DistanceFinal[first_element->second]=first_element->first;
            int ListNeighbours[6];
            GetListNeighbours_bis(ListNeighbours, first_element->second, Dim, Shift, 6);
            //            int * ListNeighbours=GetListNeighbours(first_element->second, Dim, Shift, 6);
            if (Mask!=NULL) {
                for (int n=0; n<6; n++) {
                    if (Status[ListNeighbours[n]]==2) {
                        Status[ListNeighbours[n]]=1;
                    }
                }
                for (int n=0; n<6; n++) {
                    float DistanceSolved=DistanceFinal[ListNeighbours[n]];
                    if (ListNeighbours[n]!=first_element->second && Status[ListNeighbours[n]]!=0 && (Mask[ListNeighbours[n]]==1)) {// Check that the considered neighbour is not out of border...
                        DistanceSolved=SolveQuadraticForDistance(ListNeighbours[n],Status,DistanceFinal,Dim,Shift,PixDim);
                        if(DistanceSolved<DistanceFinal[ListNeighbours[n]]){
                            DistanceFinal[ListNeighbours[n]]=DistanceSolved;
                            if (Status[ListNeighbours[n]]==1) {
                                MapLength.insert(PairType(DistanceSolved,ListNeighbours[n]));
                            }
                        }
                        
                    }
                }
            }
            else{
                for (int n=0; n<6; n++) {
                    if (Status[ListNeighbours[n]]==2) {
                        Status[ListNeighbours[n]]=1;
                    }
                }
                for (int n=0; n<6; n++) {
                    float DistanceSolved=DistanceFinal[ListNeighbours[n]];
                    if (ListNeighbours[n]!=first_element->second && Status[ListNeighbours[n]]!=0) {// Check that the considered neighbour is not out of border...
                        DistanceSolved=SolveQuadraticForDistance(ListNeighbours[n],Status,DistanceFinal,Dim,Shift,PixDim);
                        if(DistanceSolved<DistanceFinal[ListNeighbours[n]]){
                            DistanceFinal[ListNeighbours[n]]=DistanceSolved;
                            if (Status[ListNeighbours[n]]==1) {
                                MapLength.insert(PairType(DistanceSolved,ListNeighbours[n]));
                            }
                        }
                    }
                }
            }
            //            delete [] ListNeighbours;
            //            ListNeighbours=NULL;
            MapLength.erase(first_element);
            first_element=MapLength.begin();
            if (MapLength.size()<=0) {
                flag_todo=0;
            }
            flag_todo*=(Iter<numel);
            Iter++;
        }
        else if(first_element->first>DistanceFinal[first_element->second]){
            Status[first_element->second]=0;
            MapLength.erase(first_element);
            first_element=MapLength.begin();
            if (MapLength.size()<=0) {
                flag_todo=0;
            }
            flag_todo*=(Iter<numel);
        }
        
        
        // Checking if Status still contains 1 or 2 values
        //        if(Mask!=NULL){
        //            for (int n=0; n<numel; n++) {
        //                if (Status[n]>0 && Mask[n]) {
        //                    flag_todo=1;
        //                    break;
        //                }
        //            }
        //        }
        //        else{
        //        for (int n=0; n<numel; n++) {
        //            if (Status[n]>0) {
        //                flag_todo=1;
        //                break;
        //            }
        //        }
        //        }
        
    }
    Iteration=Iter;
//    float TestMax=GetMax(DistanceFinal, Mask, numel);
    return;
}

bool * CreateBorderFromBool(bool * SegToConsider, int * Dim, int * Shift){
    // Initialisation of returned bool array
    int numel=Dim[0]*Dim[1]*Dim[2];
    bool * BorderBool=new bool[numel];
    for (int i=0; i<numel; i++) {
        BorderBool[i]=0;
    }
    // Check for each element belonging to SegToConsider
    for (int i=0; i<numel; i++) {
        if (SegToConsider[i]==1) {
            int TrueIndex=i;
            int ListNeighbours[26];
            GetListNeighbours_bis(ListNeighbours, TrueIndex, Dim, Shift, 26);
            //            int * ListNeighbours=GetListNeighbours(TrueIndex, Dim, Shift, 6);
            for (int n=0; n<26; n++) {
                if (ListNeighbours[n]==TrueIndex) { // Case we are at the border of the image (cf GetListNeighbours function for details)
                    BorderBool[i]=1;
                    break;
                }
                else if(SegToConsider[ListNeighbours[n]]==0){ // Case we are at border of the segmented object
                    BorderBool[i]=1;
                    break;
                }
            }
        }
    }
    return BorderBool;
}

bool * CreateBorderExtFromBool(bool * SegToConsider, int * Dim,int * Shift,int*L2S){
    // Initialisation of returned bool array
    int numel=Dim[0]*Dim[1]*Dim[2];
    bool * BorderBool=new bool[numel];
    for (int i=0; i<numel; i++) {
        BorderBool[i]=0;
    }
    int * L2SPre;
    if (L2S!=NULL) {
        L2SPre=CopyArray(L2S, numel);
    }
    else{
        L2SPre=new int[numel];
        for (int i=0; i<numel; i++) {
            L2SPre[i]=i;
        }
    }
    for (int i=0; i<numel; i++) {
        if (SegToConsider[i]) {
            int TrueIndex=i;
            int ListNeighbours[6];
            GetListNeighbours_bis(ListNeighbours, TrueIndex, Dim, Shift, 6);
            for (int n=0; n<6; n++) {
                if (L2SPre[TrueIndex]>=0&&ListNeighbours[n]!=TrueIndex) {
                    if (!SegToConsider[ListNeighbours[n]]) {
                        BorderBool[ListNeighbours[n]]=1;
                    }
                }
            }
      
        }
    }
    delete [] L2SPre;
    L2SPre=NULL;
    return BorderBool;
}
template<typename T> T * ErosionTemplate(T * CountHistogram1, int KernelSize, vector<int> dim, bool Value){
    
    int numel=1;
    int numbDim=dim.size();
    for (int d=0; d<numbDim; d++) {
        numel*=dim[d];
    }
    // To do filtering, kernel must be at least of size 2.
    KernelSize=KernelSize<3?3:KernelSize;
    
    // Construction of the kernel
    float * Kernel=new float[KernelSize];
//    int kernelradius=KernelSize/2;
    for(int i =0;i<KernelSize;i++){
        Kernel[i]=1;
    }
    
    
    // Construction of the Shift array
    int *  Shift=new int[numbDim];
    for(int c=0;c<numbDim;c++){
        if(c>0){
            Shift[c]=Shift[c-1]*dim[c-1];
        }
        else{
            Shift[c]=1;
        }
    }
    
    
    // Copying the initial array to erode
    int SizeHistogram=Shift[numbDim-1]*dim[numbDim-1];
    bool * ErodedResult=new bool[SizeHistogram];
    for (int i=0; i<SizeHistogram; i++) {
        ErodedResult[i]=(bool)CountHistogram1[i];
    }
    
    for(int c=0;c<numbDim;c++){ // To do the blurring in each direction
        for(int j=0;j<SizeHistogram/(dim[c]);j++){
            int i=0;
            int * RemainDim=new int[numbDim-1];
            int * IndRemainDim=new int[numbDim-1];
            int * RemainShift=new int[numbDim-1];
            int * FinalShift=new int[numbDim-1];
            for(int i=0;i<numbDim-1;i++){
                RemainShift[i]=1;
                FinalShift[i]=1;
            }
            for(int d=0;d<numbDim;d++){
                if(d!=c){
                    RemainDim[i]=dim[d];
                    IndRemainDim[i]=d;
                    i++;
                }
            }
            for(int i=0;i<numbDim-1;i++){
                if(i>0){
                    RemainShift[i]=RemainShift[i-1]*RemainDim[i-1];
                }
            }
            int t=j;
            int tmp=0;
            int * Index=new int[numbDim-1];
            for(int i=numbDim-2;i>=0;i--){
                tmp=t/RemainShift[i];
                t=t-tmp*RemainShift[i];
                Index[i]=tmp;
            }
            for(int i=0;i<numbDim-1;i++){
                if(c<IndRemainDim[i]){
                    FinalShift[i]=dim[c]*RemainShift[i];
                }
                else{
                    FinalShift[i]=RemainShift[i];
                }
            }
            int FinalIndex=0;
            for(int i=0;i<numbDim-1;i++){
                FinalIndex+=Index[i]*FinalShift[i];
            }
            for(int i=0;i<dim[c];i++){
                int FinalIndexB=FinalIndex+i*Shift[c];
                if (ErodedResult[FinalIndexB]==Value) {
                    for(int k=0;k<KernelSize;k++){
                        if(i-KernelSize/2+k>=0 && i-KernelSize/2+k<dim[c]){ // Only when remains in image considered for kernel. Main pb is that the kernel is then not normalised anymore
                            if ((bool)CountHistogram1[FinalIndexB+(-KernelSize/2+k)*Shift[c]]==!Value) {
                                ErodedResult[FinalIndexB]=!Value;
                            }
                        }
                    }
                }
            }
            delete [] Index;
            Index=NULL;
            if(RemainShift!=NULL){
                delete [] RemainShift;
                RemainShift=NULL;
            }
            if(RemainDim!=NULL){
                delete [] RemainDim;
                RemainDim=NULL;
            }
            if(IndRemainDim!=NULL){
                delete [] IndRemainDim;
                IndRemainDim=NULL;
            }
            if(FinalShift!=NULL){
                delete [] FinalShift;
                FinalShift=NULL;
            }
        }
        
    }
    delete [] Kernel;
    Kernel=NULL;
    delete [] Shift;
    Shift=NULL;
    T * FinalEroded=TranscribeArray<bool, T>(ErodedResult, numel);
    delete [] ErodedResult;
    ErodedResult=NULL;
    return FinalEroded;
}

float * Erosion_bis(float * CountHistogram1, int KernelSize, vector<int> dim, bool Value){
    
    int numel=1;
    int numbDim=dim.size();
    for (int d=0; d<numbDim; d++) {
        numel*=dim[d];
    }
    bool * CountHistogram=TranscribeArray<float, bool>(CountHistogram1, numel);
    // To do filtering, kernel must be at least of size 2.
    KernelSize=KernelSize<3?3:KernelSize;
    
    // Construction of the kernel
    float * Kernel=new float[KernelSize];
    //        int kernelradius=KernelSize/2;
    for(int i =0;i<KernelSize;i++){
        Kernel[i]=1;
    }
    
    
    // Construction of the Shift array
    int *  Shift=new int[numbDim];
    for(int c=0;c<numbDim;c++){
        if(c>0){
            Shift[c]=Shift[c-1]*dim[c-1];
        }
        else{
            Shift[c]=1;
        }
    }
    
    // Copying the initial array to erode
    int SizeHistogram=Shift[numbDim-1]*dim[numbDim-1];
    bool * ErodedResult=new bool[SizeHistogram];
    for (int i=0; i<SizeHistogram; i++) {
        ErodedResult[i]=CountHistogram[i];
    }
    
    for(int c=0;c<numbDim;c++){ // To do the blurring in each direction
        for(int j=0;j<SizeHistogram/(dim[c]);j++){
            int i=0;
            //            int RemainDim[numbDim-1];
            //            int IndRemainDim[numbDim-1];
            //            int RemainShift[numbDim-1];
            //            int FinalShift[numbDim-1];
            int * RemainDim=new int[numbDim-1];
            int * IndRemainDim=new int[numbDim-1];
            int * RemainShift=new int[numbDim-1];
            int * FinalShift=new int[numbDim-1];
            for(int i=0;i<numbDim-1;i++){
                RemainShift[i]=1;
                FinalShift[i]=1;
            }
            for(int d=0;d<numbDim;d++){
                if(d!=c){
                    RemainDim[i]=dim[d];
                    IndRemainDim[i]=d;
                    i++;
                }
            }
            for(int i=0;i<numbDim-1;i++){
                if(i>0){
                    RemainShift[i]=RemainShift[i-1]*RemainDim[i-1];
                }
            }
            int t=j;
            int tmp=0;
            int * Index=new int[numbDim-1];
            for(int i=numbDim-2;i>=0;i--){
                tmp=t/RemainShift[i];
                t=t-tmp*RemainShift[i];
                Index[i]=tmp;
            }
            for(int i=0;i<numbDim-1;i++){
                if(c<IndRemainDim[i]){
                    FinalShift[i]=dim[c]*RemainShift[i];
                }
                else{
                    FinalShift[i]=RemainShift[i];
                }
            }
            int FinalIndex=0;
            for(int i=0;i<numbDim-1;i++){
                FinalIndex+=Index[i]*FinalShift[i];
            }
            for(int i=0;i<dim[c];i++){
                
                //                    float tmpkernel=0;
                int FinalIndexB=FinalIndex+i*Shift[c];
                if (ErodedResult[FinalIndexB]==Value) {
                    
                    //                    float SumKernelTmp=0;
                    for(int k=0;k<KernelSize;k++){
                        if(i-KernelSize/2+k>=0 && i-KernelSize/2+k<dim[c]){ // Only when remains in image considered for kernel. Main pb is that the kernel is then not normalised anymore
                            if (CountHistogram[FinalIndexB+(-KernelSize/2+k)*Shift[c]]==!Value) {
                                ErodedResult[FinalIndexB]=!Value;
                            }
                        }
                    }
                }
            }
            delete [] Index;
            Index=NULL;
            if(RemainShift!=NULL){
                delete [] RemainShift;
                RemainShift=NULL;
            }
            if(RemainDim!=NULL){
                delete [] RemainDim;
                RemainDim=NULL;
            }
            if(IndRemainDim!=NULL){
                delete [] IndRemainDim;
                IndRemainDim=NULL;
            }
            if(FinalShift!=NULL){
                delete [] FinalShift;
                FinalShift=NULL;
            }
        }
        //            float sumNorm=0;
        
        //        for(int l=0;l<SizeHistogram;l++){
        //            Gaussian_tmp[l]/=sumNorm;
        //        }
        
    }
    //        delete [] Gaussian_tmp2;
    //        Gaussian_tmp2=NULL;
    delete [] Kernel;
    Kernel=NULL;
    delete [] Shift;
    Shift=NULL;
    float * FinalEroded=TranscribeArray<bool, float>(ErodedResult, numel);
    delete [] ErodedResult;
    ErodedResult=NULL;
    return FinalEroded;
    
}

float * ShiftedVersion(float * ToShift, int * Trans, int * Dim, int * Shift, int* L2S, int* S2L, int numelmasked){
    //    int numel=Dim[0]*Dim[1]*Dim[2];
    // We assume that normally all values are above 0 therefore a -1 value correspond to a non-initialised/considered voxel
    float * ShiftedVersion=new float[numelmasked];
    for (int i=0;i<numelmasked; i++) {
        ShiftedVersion[i]=-1E18;
    }
    
    // First make sure that the input values are ok or change them accordingly
//    float MinS=GetMin(ToShift, numelmasked);
//    float MaxS=GetMax(ToShift, numelmasked);
    // Initialisation of the needed values
    int newIndex=0;
    int oldIndex=0;
    vector<int> NotPossibleVector;
    for (int i=0; i<numelmasked; i++) {
        oldIndex=S2L[i];
        int OldCoord[3];
        CorrespondingCoordinates_bis(OldCoord, oldIndex, Dim, Shift);
        //        int * OldCoord=CorrespondingCoordinates(oldIndex, Dim, Shift);
        int * NewCoord=AddElementwiseInt(OldCoord,Trans,3);
        bool CheckNewCoordPossibility=ValidityCoordinates(NewCoord, Dim);
        if (CheckNewCoordPossibility) {
            newIndex=NewCoord[0]*Shift[0]+NewCoord[1]*Shift[1]+NewCoord[2]*Shift[2];
            if (L2S[newIndex]>=0) {
                ShiftedVersion[L2S[newIndex]]=ToShift[i];
            }
            else{
                NotPossibleVector.push_back(oldIndex);
            }
            
        }
        else{
            NotPossibleVector.push_back(oldIndex);
        }
        //        delete [] OldCoord;
        delete [] NewCoord;
        //        OldCoord=NULL;
        NewCoord=NULL;
    }
    
    // Note that all voxels with no correspondance to old index are kept to -1 for the moment
    // need to be redefined. Will be change recursively
    // First initialise matrix that will define which of the elements have not been considered yet
    //    bool * NotConsidered=new bool[numelmasked];
    int CountShiftM1=0;
    int CountNotCorrected=0;
    //    int sizeNotPossible=NotPossibleVector.size();
    for (int i=0; i<numelmasked; i++) {
        if (ShiftedVersion[i]<=-1E17) {
            CountShiftM1++;
            int ListNeighbours[6];
            GetListNeighbours_bis(ListNeighbours, S2L[i], Dim, Shift, 6);
            //            int * ListNeighbours=GetListNeighbours(S2L[i], Dim, Shift, 6);
            int CountToMean=0;
            float SumToMean=0;
            for (int n=0; n<6; n++) {
                if (L2S[ListNeighbours[n]]>=0) {
                    if (fabs(ToShift[L2S[ListNeighbours[n]]])<1E16) {
                        SumToMean+=ToShift[L2S[ListNeighbours[n]]];
                        CountToMean++;
                    }
                }
            }
            if (CountToMean!=0 && fabs(SumToMean)<1E16) {
                ShiftedVersion[i]=SumToMean/CountToMean;
            }
            else{
                ShiftedVersion[i]=ToShift[i];
                CountNotCorrected++;
            }
            //            delete [] ListNeighbours;
            //            ListNeighbours=NULL;
        }
    }
    
    if (CountNotCorrected>0) {
        cout << "Shifting problem count is "<<CountNotCorrected<<"..."<<endl;
    }
    
    //    RecursiveConsideration(ShiftedVersion,NotConsidered,Dim,Shift,L2S,S2L,numelmasked);
    
    //    // Memory cleaning and returning results
    //    delete [] NotConsidered;
    //    NotConsidered=NULL;
    bool CheckInf=CheckContainsInf(ShiftedVersion, numelmasked);
    if (CheckInf) {
        cout<<"Pb Shifted inf"<<endl;
    }
    return ShiftedVersion;
}

}  // namespace original

static int Failures = 0, Checks = 0;
static void Check(bool Pass, const char * What, int Case) {
    Checks++;
    if (!Pass) { Failures++; printf("FAIL case %d: %s\n", Case, What); }
}

int main() {
    mt19937 Random(20261221);
    const int Dims[][3] = {{23, 19, 17}, {40, 31, 1}, {1, 25, 30}, {12, 12, 12}, {2, 2, 2}, {48, 40, 30}};
    const float Pix[][3] = {{1.f, 1.f, 1.f}, {0.9375f, 0.9375f, 1.2f}, {1.05f, 1.f, 0.7f}};
    int Case = 0;
    long Settled = 0;
    for (int d = 0; d < 6; d++) for (int p = 0; p < 3; p++) for (int Kind = 0; Kind < 8; Kind++, Case++) {
        int Dim[3] = {Dims[d][0], Dims[d][1], Dims[d][2]}, Shift[3] = {1, Dim[0], Dim[0] * Dim[1]};
        float PixDim[3] = {Pix[p][0], Pix[p][1], Pix[p][2]};
        const int numel = Shift[2] * Dim[2];
        // Kind 0: a few seeds; 1: many seeds; 2 and 3: with a mask that leaves holes; 4: one seed; 5: blocks
        unique_ptr<bool[]> Object(new bool[numel]), Mask(new bool[numel]);
        uniform_real_distribution<float> U(0.f, 1.f);
        for (int i = 0; i < numel; i++) {
            const int x = i % Dim[0], y = (i / Dim[0]) % Dim[1], z = i / Shift[2];
            Object[i] = Kind == 5 ? ((x / 5 + y / 4 + z / 6) % 3 == 0) : U(Random) < (Kind == 1 ? 0.4f : 0.01f);
            Mask[i] = (Kind == 2 || Kind == 3) ? U(Random) < (Kind == 2 ? 0.8f : 0.5f) : true;
            // 6: a mask in two parts away from the edges, as a brain (only one may have seeds); 7: an empty mask
            if (Kind == 6) Mask[i] = (y > 2 && z > 1 && z < Dim[2] - 2 && ((x > 2 && x < 9) || (x > 10 && x < Dim[0] - 3))) && U(Random) < 0.95f;
            if (Kind == 6 && x > 9) Object[i] = false;
            if (Kind == 7) Mask[i] = false;
        }
        if (Kind == 4) { fill(Object.get(), Object.get() + numel, false); Object[numel / 2] = true; }

        // The starting state of EuclideanDistanceImage
        vector<int> Status(numel, 0);
        vector<float> Distance(numel, numel * (PixDim[0] * PixDim[1] * PixDim[2]));
        for (int i = 0; i < numel; i++) if (Mask[i]) { Status[i] = Object[i] ? 0 : 2; if (Object[i]) Distance[i] = 0; }
        for (int i = 0; i < numel; i++) if (Mask[i] && Object[i]) {
            int A[6], B[6];
            GetListNeighbours_bis(A, i, Dim, Shift, 6);
            bamos_distance::SixNeighbours(B, i, Dim, Shift);
            Check(!memcmp(A, B, sizeof(A)), "neighbours", Case);
            for (int n = 0; n < 6; n++) if (Status[A[n]] > 0) {
                Status[A[n]] = 1;
                Distance[A[n]] = min(Distance[A[n]], GetDistanceBetweenPoints(i, A[n], Dim, PixDim));
            }
        }
        for (int WithMask = 0; WithMask < 2; WithMask++) {
            vector<int> StatusA(Status), StatusB(Status);
            vector<float> DistanceA(Distance), DistanceB(Distance);
            int IterA = -1, IterB = -1;
            bool * M = WithMask ? Mask.get() : NULL;
            original::IterFastMarchingMap(&StatusA[0], &DistanceA[0], Dim, Shift, PixDim, IterA, M);
            bamos_distance::FastMarching(&StatusB[0], &DistanceB[0], Dim, Shift, PixDim, IterB, M, MaxDistanceValue);
            Check(!memcmp(&DistanceA[0], &DistanceB[0], numel * sizeof(float)), "distances", Case);
            Check(StatusA == StatusB, "status", Case);
            Check(IterA == IterB, "iterations", Case);
            Settled += max(IterA, 0);
            // Stopping early: the same distances at the voxels asked for
            vector<int> Needed;
            for (int i = 0; i < numel; i++) if (U(Random) < 0.02f) Needed.push_back(i);
            vector<int> StatusC(Status);
            vector<float> DistanceC(Distance);
            bamos_distance::FastMarching(&StatusC[0], &DistanceC[0], Dim, Shift, PixDim, IterB, M, MaxDistanceValue, &Needed);
            bool Equal = true;
            for (size_t k = 0; k < Needed.size(); k++) Equal = Equal && !memcmp(&DistanceA[Needed[k]], &DistanceC[Needed[k]], sizeof(float));
            Check(Equal, "distances at the needed voxels", Case);
        }
        // Borders of the object, of its complement and of the mask (both ways of marking them)
        for (int k = 0; k < 3; k++) {
            unique_ptr<bool[]> O(new bool[numel]);
            for (int i = 0; i < numel; i++) O[i] = k == 0 ? Object[i] : k == 1 ? !Object[i] : Mask[i];
            unique_ptr<bool[]> A(original::CreateBorderFromBool(O.get(), Dim, Shift)), B(bamos_distance::Border(O.get(), Dim, Shift));
            Check(!memcmp(A.get(), B.get(), numel), "border", Case);
            unique_ptr<bool[]> C(original::CreateBorderExtFromBool(O.get(), Dim, Shift, NULL)), D(CreateBorderExtFromBool(O.get(), Dim, Shift, NULL));
            Check(!memcmp(C.get(), D.get(), numel), "outer border", Case);
        }
    }
    // Erosions, dilations and shifts, also with arrays that are not 0 or 1
    for (int Case = 0; Case < 60; Case++) {
        uniform_real_distribution<float> U(0.f, 1.f);
        int Dim[3] = {2 + (int)(Random() % 9), 1 + (int)(Random() % 11), 1 + (int)(Random() % 8)};
        int Shift[3] = {1, Dim[0], Dim[0] * Dim[1]};
        const int numel = Shift[2] * Dim[2];
        const vector<int> DimVec(Dim, Dim + 3);
        const float Fill = Case % 3 == 0 ? 0.9f : Case % 3 == 1 ? 0.5f : 0.1f;
        vector<float> Values(numel);
        unique_ptr<bool[]> Object(new bool[numel]);
        vector<int> L2S(numel, -1), S2L;
        vector<float> Short;
        for (int i = 0; i < numel; i++) {
            Values[i] = U(Random) < Fill ? U(Random) - 0.5f : 0;
            Object[i] = Values[i] != 0;
            if (U(Random) < 0.8f) { L2S[i] = S2L.size(); S2L.push_back(i); Short.push_back(U(Random)); }
        }
        for (int Kernel = 1; Kernel < 7; Kernel++) for (int Value = 0; Value < 2; Value++) {
            unique_ptr<float[]> A(original::Erosion_bis(&Values[0], Kernel, DimVec, Value)), B(Erosion_bis(&Values[0], Kernel, DimVec, Value));
            Check(!memcmp(A.get(), B.get(), numel * sizeof(float)), "Erosion_bis", Case);
            unique_ptr<bool[]> C(original::ErosionTemplate(Object.get(), Kernel, DimVec, Value)), D(ErosionTemplate(Object.get(), Kernel, DimVec, Value));
            Check(!memcmp(C.get(), D.get(), numel), "ErosionTemplate", Case);
        }
        for (int d = 0; d < 6 && !S2L.empty(); d++) {
            int Trans[3] = {0, 0, 0};
            Trans[d / 2] = d % 2 ? 1 : -1;
            unique_ptr<float[]> A(original::ShiftedVersion(&Short[0], Trans, Dim, Shift, &L2S[0], &S2L[0], S2L.size())),
                B(ShiftedVersion(&Short[0], Trans, Dim, Shift, &L2S[0], &S2L[0], S2L.size()));
            Check(!memcmp(A.get(), B.get(), S2L.size() * sizeof(float)), "ShiftedVersion", Case);
        }
    }
    printf("%d checks, %d failures (%ld voxels settled)\n", Checks, Failures, Settled);
    return Failures == 0 ? 0 : 1;
}
