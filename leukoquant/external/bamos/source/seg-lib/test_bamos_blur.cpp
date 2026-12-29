// [leukoquant] BlurAxis (_bamos_blur.h) against the line-by-line version it replaces, bit for bit.
// Built with the flags of the program (no -ffp-contract=off): a fused multiply-add in the new code would show here.
#include "_bamos_blur.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
using namespace std;

// The code that GaussianBlurring ran before (stride 1: one chain per output; other strides: run accumulation).
static void ReferenceAxis(const float * In, float * Out, int n, int stride, int outer, const float * Kernel, int kernelsize){
    const int radius=kernelsize/2;
    for (int o=0; o<outer; o++) {
        for (int i=0; i<n; i++) {
            const int klo=(radius-i>0)?(radius-i):0;
            const int khi=(n-i+radius<kernelsize)?(n-i+radius):kernelsize;
            if (stride==1) {
                const float * Line=&In[(size_t)o*n];
                float tmpkernel=0;
                for (int k=klo; k<khi; k++) tmpkernel+=Kernel[k]*Line[i-radius+k];
                Out[(size_t)o*n+i]=tmpkernel;
            }
            else {
                float * Dst=&Out[((size_t)o*n+i)*stride];
                for (int t=0; t<stride; t++) Dst[t]=0;
                for (int k=klo; k<khi; k++) {
                    const float * Src=&In[((size_t)o*n+(i-radius+k))*stride];
                    const float Kk=Kernel[k];
                    for (int t=0; t<stride; t++) Dst[t]+=Kk*Src[t];
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// TreeEM::GaussianBlurring as it was before (verbatim, KernelSize made a parameter): the reference of the whole blur.
// ---------------------------------------------------------------------------------------------------------------
static float * OldMemberBlur(float * CountHistogram, float gauss_std, vector<int> dim, int KernelSize){
    if (gauss_std>0) {
        int numbDim=dim.size();
        int kernelsizemin=(int)floorf(gauss_std*KernelSize);
        int kernelsizemax=(int)ceilf(gauss_std*KernelSize);
        int kernelsize=0;
        (kernelsizemin/2)*2==kernelsizemin?kernelsize=kernelsizemax:kernelsize=kernelsizemin;
        // To do filtering, kernel must be at least of size 2.
        kernelsize=kernelsize<3?3:kernelsize;
        
        // Construction of the kernel
        float * Kernel=new float[kernelsize];
        int kernelradius=kernelsize/2;
        for(int i =0;i<kernelsize;i++){
            Kernel[i]=1.0/(sqrt(2.0*M_PI)*gauss_std)*expf(-0.5*pow((i-kernelradius)/gauss_std,2));
        }
        //Normalisation of the kernel
        float SumKernel=0;
        for(int i=0;i<kernelsize;i++){
            SumKernel+=Kernel[i];
        }
        if(SumKernel>0){
            for(int i=0;i<kernelsize;i++){
                Kernel[i]/=SumKernel;
            }
        }
        
        // Construction of the Shift array
        int * Shift=new int[numbDim];
        for(int c=0;c<numbDim;c++){
            if(c>0){
                Shift[c]=Shift[c-1]*dim[c-1];
            }
            else{
                Shift[c]=1;
            }
        }
        
        // Copying the initial array to blur
        int SizeHistogram=Shift[numbDim-1]*dim[numbDim-1];
        float * Gaussian_tmp=new float[SizeHistogram];
        float * Gaussian_tmp2=new float[SizeHistogram];
        for (int i=0; i<SizeHistogram; i++) {
            Gaussian_tmp[i]=0;
            Gaussian_tmp2[i]=0;
        }
//        int CountNonZero=0;
//        int CountZeroB=0;
        for(int i=0;i<SizeHistogram;i++){
            Gaussian_tmp[i]=CountHistogram[i];
//            if(Gaussian_tmp[i]>0){
//                CountNonZero++;
//            }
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
                    float tmpkernel=0;
                    int FinalIndexB=FinalIndex+i*Shift[c];
                    float SumKernelTmp=0;
                    int StableIndex=FinalIndexB-kernelsize/2*Shift[c];
                    for(int k=0;k<kernelsize;k++){
                        if(i-kernelsize/2+k>=0 && i-kernelsize/2+k<dim[c]){ // Only when remains in image considered for kernel. Main pb is that the kernel is then not normalised anymore
                            int IndexToUse=StableIndex+k*Shift[c];
//                            tmpkernel+=Kernel[k]*Gaussian_tmp[FinalIndexB+(-kernelsize/2+k)*Shift[c]];
                            // Convolution operation
                            tmpkernel+=Kernel[k]*Gaussian_tmp[IndexToUse];
                            SumKernelTmp+=Kernel[k];
                        }
                    }
                    if (SumKernelTmp<1 && SumKernelTmp>0) {
                        tmpkernel/=SumKernelTmp;
                    }
                    Gaussian_tmp2[FinalIndexB]=tmpkernel;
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
            float sumNorm=0;
            
            for(int l=0;l<SizeHistogram;l++){
//                if(Gaussian_tmp2[l]>0){
//                    CountZeroB++;
//                }
                sumNorm+=Gaussian_tmp2[l];
                Gaussian_tmp[l]=Gaussian_tmp2[l];
            }
            //        for(int l=0;l<SizeHistogram;l++){
            //            Gaussian_tmp[l]/=sumNorm;
            //        }
            
        }
        delete [] Gaussian_tmp2;
        Gaussian_tmp2=NULL;
        delete [] Kernel;
        Kernel=NULL;
        delete [] Shift;
        Shift=NULL;
        return Gaussian_tmp;
    }
    else{ // if gauss_std is 0, means that there is actually no adaptation to be done and we only copy the result before returning it
        int numbDim=dim.size();
        // Construction of the Shift array
        int * Shift=new int[numbDim];
        for(int c=0;c<numbDim;c++){
            if(c>0){
                Shift[c]=Shift[c-1]*dim[c-1];
            }
            else{
                Shift[c]=1;
            }
        }
        
        // Copying the initial array to blur
        int SizeHistogram=Shift[numbDim-1]*dim[numbDim-1];
        float * Gaussian_tmp=new float[SizeHistogram];
        for (int i=0; i<SizeHistogram; i++) {
            Gaussian_tmp[i]=CountHistogram[i];
        }
        delete [] Shift;
        Shift=NULL;
        return Gaussian_tmp;
    }
}

// whole-function comparison on random volumes: several shapes (including lines shorter than the kernel), widths of the
// Gaussian (kernel sizes odd, even, clamped to 3), volumes that are mostly zero like the responsibilities
static long CompareWholeBlur(){
    long bad=0, cases=0;
    const int shapes[][3]={{7,5,3},{16,16,16},{17,9,5},{33,20,4},{40,31,17},{5,5,5},{64,3,2},{2,2,2},{1,8,8},{31,32,33}};
    const float stds[]={0.5f,1.0f,1.5f,2.0f,2.5f,3.0f,0.0f};
    const int factors[]={3,8};
    for (size_t si=0; si<sizeof(shapes)/sizeof(shapes[0]); si++) {
        for (size_t di=0; di<sizeof(stds)/sizeof(stds[0]); di++) {
            for (size_t fi=0; fi<sizeof(factors)/sizeof(factors[0]); fi++) {
                vector<int> dim(shapes[si],shapes[si]+3);
                const size_t total=(size_t)dim[0]*dim[1]*dim[2];
                vector<float> In(total);
                for (size_t i=0; i<total; i++) {
                    const int r=rand()%5;
                    In[i]=(r<3)?0.0f:(r==3?((float)rand()/(float)RAND_MAX):1.0f);
                }
                float * A=OldMemberBlur(In.data(),stds[di],dim,factors[fi]);
                float * B=bamos_blur::GaussianBlurRenormalised(In.data(),stds[di],dim,factors[fi]);
                cases++;
                if (memcmp(A,B,total*sizeof(float))!=0) {
                    bad++;
                    fprintf(stderr,"WHOLE BLUR MISMATCH shape %dx%dx%d std %g factor %d\n",dim[0],dim[1],dim[2],stds[di],factors[fi]);
                }
                delete [] A;
                delete [] B;
            }
        }
    }
    printf("whole blur (TreeEM::GaussianBlurring): %ld cases, %ld mismatches\n",cases,bad);
    return bad;
}

int main(){
    srand(12345);
    long bad=0, cases=0;
    // kernel sizes: odd and even, shorter and longer than the line; line lengths around the lane count
    const int sizes[]={1,2,3,5,6,7,8,9,12,15,16,17,31,32,33,47,48,49,64,100,181};
    const int kernels[]={1,2,3,4,5,6,7,9,11,12,13,25};
    for (int ni=0; ni<(int)(sizeof(sizes)/sizeof(sizes[0])); ni++) {
        for (int ki=0; ki<(int)(sizeof(kernels)/sizeof(kernels[0])); ki++) {
            const int n=sizes[ni], ks=kernels[ki];
            for (int stride=1; stride<=3; stride+=2) {
                const int outer=3;
                const size_t total=(size_t)outer*n*stride;
                vector<float> In(total), A(total,-1.0f), B(total,-2.0f), Kernel(ks);
                for (size_t i=0; i<total; i++) {
                    // mixture of exact zeros (the responsibilities are mostly zero), tiny and ordinary values
                    const int r=rand()%4;
                    In[i]=(r==0)?0.0f:((float)rand()/RAND_MAX)*((r==1)?1e-6f:1.0f);
                }
                for (int k=0; k<ks; k++) Kernel[k]=(float)(1.0/(sqrt(2.0*M_PI)*1.3)*expf(-0.5f*(float)((k-ks/2)*(k-ks/2))/(1.3f*1.3f)));
                ReferenceAxis(In.data(),A.data(),n,stride,outer,Kernel.data(),ks);
                bamos_blur::BlurAxis(In.data(),B.data(),n,stride,outer,Kernel.data(),ks);
                cases++;
                if (memcmp(A.data(),B.data(),total*sizeof(float))!=0) {
                    bad++;
                    fprintf(stderr,"MISMATCH n=%d kernel=%d stride=%d\n",n,ks,stride);
                }
            }
        }
    }
    printf("blur axis: %ld cases, %ld mismatches\n",cases,bad);
    bad+=CompareWholeBlur();
    return bad==0?0:1;
}
