// [leukoquant] One axis of the separable Gaussian blur (used by GaussianBlurring in _DirichletPriors.cpp).
//
// Contract (the one of the code this replaces, which the test keeps as its reference): every output is the float sum,
// in increasing tap index k, of Kernel[k]*input over the taps whose source voxel is inside the volume, starting
// from 0. Only the order of the independent outputs changes here, never the order of the operations of one output,
// so the result is bit for bit the same as the line-by-line version.
//
// Along the fastest axis (stride 1) the sum of one output is a serial chain of dependent additions that the compiler
// may not reorder (no -ffast-math). Adjacent outputs are independent, so interior outputs, whose taps are all inside
// the line, are computed Lanes at a time: the lane loop is what the compiler vectorises. No FMA is involved: the
// program is built for plain x86-64, and the test is built with the program's flags so that a contraction would show.
#ifndef BAMOS_BLUR_H
#define BAMOS_BLUR_H

#include <cstddef>
#include <cmath>
#include <vector>

namespace bamos_blur {

// Number of adjacent outputs computed together along a line. A multiple of the vector width so that the lane loop
// maps onto whole vectors.
enum { Lanes = 16 };

// Renormalisation of TreeEM::GaussianBlurring: where taps fall outside the volume the weights that were used no longer
// add up to 1, and the output is divided by their sum when that sum is in (0,1). The sum is that of the code this
// replaces: the float sum of Kernel[k], in increasing k, over the taps that are inside. It only depends on the
// position i along the axis. Divisor[i] is that sum when the division applies, 0 when it does not.
static inline void BlurDivisors(std::vector<float> & Divisor, int n, const float * Kernel, int kernelsize, int radius){
    Divisor.assign((size_t)n,0.0f);
    for (int i=0; i<n; i++) {
        const int klo=(radius-i>0)?(radius-i):0;
        const int khi=(n-i+radius<kernelsize)?(n-i+radius):kernelsize;
        float SumKernelTmp=0;
        for (int k=klo; k<khi; k++) SumKernelTmp+=Kernel[k];
        if (SumKernelTmp<1 && SumKernelTmp>0) Divisor[i]=SumKernelTmp;
    }
}

// One output of a line: general case, the taps outside the line [0,n) are left out.
static inline float BlurPointInLine(const float * Line, int n, int i, const float * Kernel, int kernelsize, int radius){
    const int klo=(radius-i>0)?(radius-i):0;                       // first tap with i-radius+k>=0
    const int khi=(n-i+radius<kernelsize)?(n-i+radius):kernelsize; // one past the last tap with i-radius+k<n
    float Sum=0;
    for (int k=klo; k<khi; k++) {
        Sum+=Kernel[k]*Line[i-radius+k];
    }
    return Sum;
}

// A contiguous line of n voxels (stride 1).
static inline void BlurLine(const float * Line, float * Out, int n, const float * Kernel, int kernelsize, int radius, const float * Divisor){
    // interior outputs: i-radius>=0 and i-radius+kernelsize-1<=n-1, that is every tap is inside the line
    const int iFirst=radius;
    const int iLast=n+radius-kernelsize;  // inclusive
    int i=0;
    const int boundaryEnd=(iFirst<n)?iFirst:n;
    for (; i<boundaryEnd; i++) {
        float V=BlurPointInLine(Line,n,i,Kernel,kernelsize,radius);
        if (Divisor!=NULL && Divisor[i]>0) V/=Divisor[i];
        Out[i]=V;
    }
    // every interior output has all its taps, hence the same divisor
    const float InteriorDivisor=(Divisor!=NULL && iFirst<n)?Divisor[iFirst]:0.0f;
    for (; i+Lanes-1<=iLast; i+=Lanes) {
        float Acc[Lanes];
        for (int t=0; t<Lanes; t++) Acc[t]=0;
        const float * Src=&Line[i-radius];
        for (int k=0; k<kernelsize; k++) {
            const float Kk=Kernel[k];
            for (int t=0; t<Lanes; t++) {
                Acc[t]+=Kk*Src[k+t];
            }
        }
        if (InteriorDivisor>0) {
            for (int t=0; t<Lanes; t++) Acc[t]/=InteriorDivisor;
        }
        for (int t=0; t<Lanes; t++) Out[i+t]=Acc[t];
    }
    for (; i<n; i++) {
        float V=BlurPointInLine(Line,n,i,Kernel,kernelsize,radius);
        if (Divisor!=NULL && Divisor[i]>0) V/=Divisor[i];
        Out[i]=V;
    }
}

// Blur of axis c: n voxels along it, stride between neighbours along it, outer = total / (n*stride) independent blocks.
// Renormalise: divide as described at BlurDivisors (TreeEM::GaussianBlurring); false for the free function.
static inline void BlurAxis(const float * In, float * Out, int n, int stride, int outer, const float * Kernel, int kernelsize, bool Renormalise=false){
    const int radius=kernelsize/2;
    std::vector<float> Divisor;
    if (Renormalise) BlurDivisors(Divisor,n,Kernel,kernelsize,radius);
    const float * Div=Renormalise?Divisor.data():NULL;
    for (int o=0; o<outer; o++) {
        if (stride==1) {
            BlurLine(&In[(size_t)o*n],&Out[(size_t)o*n],n,Kernel,kernelsize,radius,Div);
            continue;
        }
        for (int i=0; i<n; i++) {
            const int klo=(radius-i>0)?(radius-i):0;
            const int khi=(n-i+radius<kernelsize)?(n-i+radius):kernelsize;
            float * Dst=&Out[((size_t)o*n+i)*stride];
            for (int t=0; t<stride; t++) {
                Dst[t]=0;
            }
            for (int k=klo; k<khi; k++) {
                const float * Src=&In[((size_t)o*n+(i-radius+k))*stride];
                const float Kk=Kernel[k];
                for (int t=0; t<stride; t++) {
                    Dst[t]+=Kk*Src[t];
                }
            }
            if (Div!=NULL && Div[i]>0) {
                const float D=Div[i];
                for (int t=0; t<stride; t++) {
                    Dst[t]/=D;
                }
            }
        }
    }
}

// The Gaussian kernel of TreeEM::GaussianBlurring: KernelSizeFactor*gauss_std taps (at least 3, odd), normalised to a
// sum of 1. Returns the number of taps. gauss_std must be > 0.
static inline int MakeKernel(float gauss_std, int KernelSizeFactor, std::vector<float> & Kernel){
    int kernelsizemin=(int)floorf(gauss_std*KernelSizeFactor);
    int kernelsizemax=(int)ceilf(gauss_std*KernelSizeFactor);
    int kernelsize=0;
    (kernelsizemin/2)*2==kernelsizemin?kernelsize=kernelsizemax:kernelsize=kernelsizemin;
    kernelsize=kernelsize<3?3:kernelsize;
    const int kernelradius=kernelsize/2;
    Kernel.assign((size_t)kernelsize,0.0f);
    for (int i=0; i<kernelsize; i++) {
        Kernel[i]=1.0/(std::sqrt(2.0*M_PI)*gauss_std)*expf(-0.5*std::pow((i-kernelradius)/gauss_std,2));
    }
    float SumKernel=0;
    for (int i=0; i<kernelsize; i++) SumKernel+=Kernel[i];
    if (SumKernel>0) {
        for (int i=0; i<kernelsize; i++) Kernel[i]/=SumKernel;
    }
    return kernelsize;
}

// The whole of TreeEM::GaussianBlurring (3 arguments), same results bit for bit: kernel of KernelSizeFactor*gauss_std
// taps (at least 3) normalised to a sum of 1, blurred along each axis in turn with the renormalisation at the borders.
// gauss_std<=0 returns a copy. The result is allocated with new[].
static inline float * GaussianBlurRenormalised(const float * CountHistogram, float gauss_std, const std::vector<int> & dim, int KernelSizeFactor){
    const int numbDim=(int)dim.size();
    int SizeHistogram=1;
    for (int c=0; c<numbDim; c++) SizeHistogram*=dim[c];
    float * Result=new float[SizeHistogram];
    if (!(gauss_std>0)) {
        for (int i=0; i<SizeHistogram; i++) Result[i]=CountHistogram[i];
        return Result;
    }
    std::vector<float> Kernel;
    const int kernelsize=MakeKernel(gauss_std,KernelSizeFactor,Kernel);
    // the volume is read from the input for the first axis and ping-pongs between two buffers afterwards
    float * Other=new float[SizeHistogram];
    const float * Src=CountHistogram;
    float * Dst=Result;
    int Shift=1;
    for (int c=0; c<numbDim; c++) {
        BlurAxis(Src,Dst,dim[c],Shift,SizeHistogram/(dim[c]*Shift),Kernel.data(),kernelsize,true);
        Shift*=dim[c];
        Src=Dst;
        Dst=(Dst==Result)?Other:Result;
    }
    // Src holds the final volume; make that Result
    if (Src!=Result) {
        for (int i=0; i<SizeHistogram; i++) Result[i]=Src[i];
    }
    delete [] Other;
    return Result;
}

// The same blur, bit for bit, for callers that own both volumes and want no allocation: the blurred volume is written
// to Result (SizeHistogram floats, must not overlap Work) and Work, which holds the input on entry, is used as the
// second buffer of the ping-pong between the passes, so its content is destroyed. (GaussianBlurRenormalised needs a
// third volume for that because its input is const.) The input is only read by the first pass, after which the
// pass sequence is the one of GaussianBlurRenormalised, so every output is computed by the same BlurAxis calls
// with the same values.
static inline void GaussianBlurRenormalisedInto(float * Work, float * Result, float gauss_std, const std::vector<int> & dim, int KernelSizeFactor){
    const int numbDim=(int)dim.size();
    int SizeHistogram=1;
    for (int c=0; c<numbDim; c++) SizeHistogram*=dim[c];
    if (!(gauss_std>0)) {
        for (int i=0; i<SizeHistogram; i++) Result[i]=Work[i];
        return;
    }
    std::vector<float> Kernel;
    const int kernelsize=MakeKernel(gauss_std,KernelSizeFactor,Kernel);
    const float * Src=Work;
    float * Dst=Result;
    int Shift=1;
    for (int c=0; c<numbDim; c++) {
        BlurAxis(Src,Dst,dim[c],Shift,SizeHistogram/(dim[c]*Shift),Kernel.data(),kernelsize,true);
        Shift*=dim[c];
        Src=Dst;
        Dst=(Dst==Result)?Work:Result;  // Work is free again once the first pass has read it
    }
    // Src holds the final volume; make that Result
    if (Src!=Result) {
        for (int i=0; i<SizeHistogram; i++) Result[i]=Src[i];
    }
}

}  // namespace bamos_blur

#endif
