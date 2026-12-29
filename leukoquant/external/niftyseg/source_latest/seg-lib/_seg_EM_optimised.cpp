// [leukoquant] Faster versions of the steps of seg_EM, for the case GIF uses: one image, priors, no outlier model, one thread.
//
// The results are identical to those of the original functions in _seg_EM.cpp to the last bit: every value is computed with the
// same operations, and every sum adds its terms in the same order. What differs:
//  - classes, or the voxels of a row, are processed side by side, so that the compiler can use vector instructions. A sum of
//    floats over the voxels cannot be vectorised without changing its order, but the sums of all classes can run together;
//  - exp() is not called where its result is multiplied by a prior of 0, which is most of the classes of a voxel;
//  - what depends only on x, y or z (the powers of the bias field polynomial) is computed once.
#include "_seg_EM.h"
#include <vector>

// Largest number of terms of the polynomial: (order + 1)(order + 2)(order + 3) / 6
static const int kMaxBasis=(maxAllowedBCPowerOrder+1)*(maxAllowedBCPowerOrder+2)*(maxAllowedBCPowerOrder+3)/6;

/// @brief Whether the functions in this file cover the current options
bool seg_EM::UseOptimised() const
{
#ifdef _OPENMP
    if(omp_get_max_threads()>1) return false;   // the original functions use several threads
#endif
    return this->optimised && this->nu==1 && this->Outlierness==NULL && !this->mapStatus && this->MRFBeta==NULL &&
           this->numberOfClasses<=maxNumbClass && this->biasFieldOrder<maxAllowedBCPowerOrder;
}

/// @brief RunMaximization() for one image: the mean and the variance of each class
void seg_EM::RunMaximizationOptimised()
{
    const int numel=this->numElementsMasked, num_class=this->numberOfClasses;
    const float * image=static_cast<const float *>(this->InputImage->data);
    const int * S2L=this->S2L;
    const float * bias=this->BiasField, * expec=this->Expec;
    float weighted[maxNumbClass]= {0.0f}, weights[maxNumbClass]= {0.0f}, mean[maxNumbClass], squares[maxNumbClass]= {0.0f};

    for(int i=0; i<numel; i++)
    {
        const float intensity=bias!=NULL ? image[S2L[i]]+bias[i] : image[S2L[i]];
        for(int cl=0; cl<num_class; cl++)
        {
            const float e=expec[i+(size_t)cl*numel], value=e*intensity;
            if(value==value)
            {
                weighted[cl]+=value;
                weights[cl]+=e;
            }
        }
    }
    for(int cl=0; cl<num_class; cl++)
    {
        if(weights[cl]>0) this->M[cl]=weighted[cl]/weights[cl];
        mean[cl]=this->M[cl];
    }
    for(int i=0; i<numel; i++)
    {
        const float intensity=bias!=NULL ? image[S2L[i]]+bias[i] : image[S2L[i]];
        for(int cl=0; cl<num_class; cl++)
        {
            const float value=expec[i+(size_t)cl*numel]*(intensity-mean[cl])*(intensity-mean[cl]);
            if(value==value) squares[cl]+=value;
        }
    }
    // A class without voxels, or without variance, keeps its values
    for(int cl=0; cl<num_class; cl++)
    {
        if(weights[cl]>0 && squares[cl]/weights[cl]>0) this->V[cl]=squares[cl]/weights[cl];
    }
}

/// @brief The loop over the voxels of RunExpectation() for one image
/// @param prior numElementsMasked values per class
/// @param inv_v the inverse of the variance of each class
/// @param normaliser the factor of the Gaussian of each class
/// @return the log likelihood
float seg_EM::RunExpectationOptimised(const float * prior, const float * inv_v, const float * normaliser)
{
    const int numel=this->numElementsMasked, num_class=this->numberOfClasses;
    const float * image=static_cast<const float *>(this->InputImage->data);
    const float * bias=this->BiasField;
    float * expec=this->Expec;
    bool finite[maxNumbClass];
    for(int cl=0; cl<num_class; cl++) finite[cl]=normaliser[cl]<std::numeric_limits<float>::max();
    float loglikelihood=0.0f;

    for(int i=0; i<numel; i++)
    {
        const float intensity=bias!=NULL ? image[this->S2L[i]]+bias[i] : image[this->S2L[i]];
        float values[maxNumbClass], sum=0.0f;
        for(int cl=0; cl<num_class; cl++)
        {
            const float p=prior[i+(size_t)cl*numel], difference=intensity-this->M[cl];
            const float mahal=0.0f-(0.5f)*difference*inv_v[cl]*difference;
            // exp() of a value that is not positive is at most 1, so that a prior of 0 gives 0
            values[cl]=(p==0.0f && mahal<=0.0f && finite[cl]) ? 0.0f : p*(normaliser[cl]*expf(mahal));
            sum+=values[cl];
        }
        if(sum<=0.0f || sum!=sum)
        {
            for(int cl=0; cl<num_class; cl++) expec[i+(size_t)cl*numel]=1.0f/(float)num_class;
        }
        else
        {
            for(int cl=0; cl<num_class; cl++) expec[i+(size_t)cl*numel]=values[cl]/sum;
            loglikelihood+=logf(sum);
        }
    }
    return loglikelihood;
}

/// @brief RunMRF3D() without a map of the strength of the MRF
void seg_EM::RunMRF3DOptimised()
{
    if(!this->mrfStatus) return;
    const int numel=this->numElementsMasked, num_class=this->numberOfClasses;
    const long row=this->nx, plane=(long)this->nx*this->ny;
    const float * expec=this->Expec, * prior=this->ShortPrior;
    float G[maxNumbClass*maxNumbClass], largest=0;
    for(int i=0; i<num_class*num_class; i++)
    {
        G[i]=this->MRFTransitionMatrix[i];
        largest=std::max(largest,fabsf(G[i]));
    }
    // The responsibilities are at most 1, so that no exponent is greater than this
    const bool finite=largest*6*num_class<80;

    for(int iz=1; iz<this->nz-1; iz++)
    {
        for(int iy=1; iy<this->ny-1; iy++)
        {
            for(int ix=1; ix<this->nx-1; ix++)
            {
                const int * centre=this->L2S+ix+row*iy+plane*iz;
                if(*centre<0) continue;
                // A neighbour outside the mask counts as the first voxel in the mask, as in the original
                const size_t before=std::max(centre[-row],0), after=std::max(centre[row],0), left=std::max(centre[-1],0),
                             right=std::max(centre[1],0), above=std::max(centre[-plane],0), below=std::max(centre[plane],0);
                float exponent[maxNumbClass]= {0.0f}, values[maxNumbClass], sum=0;
                for(int neighbour=0; neighbour<num_class; neighbour++)
                {
                    const float * e=expec+(size_t)neighbour*numel, * g=G+num_class*neighbour;
                    const float inPlane=e[before]+e[after]+e[left]+e[right], acrossPlanes=e[above]+e[below];
                    for(int cl=0; cl<num_class; cl++) exponent[cl]-=g[cl]*inPlane+g[cl]*acrossPlanes;
                }
                for(int cl=0; cl<num_class; cl++)
                {
                    const float p=prior[*centre+(size_t)cl*numel];
                    values[cl]=(p==0.0f && finite) ? 0.0f : expf(exponent[cl])*p;
                    sum+=values[cl];
                }
                for(int cl=0; cl<num_class; cl++) this->MRF[*centre+(size_t)cl*numel]=values[cl]/sum;
            }
        }
    }
}

namespace
{
/// The position of a voxel along an axis of n voxels, between -1 and 1
inline float Position(int i, int n)
{
    return ((float)i-0.5f*(float)n)*(1.0f/(0.5f*(float)n));
}

/// The powers of the terms of the polynomial, in the order of its coefficients
struct Terms
{
    int count, x[kMaxBasis], y[kMaxBasis], z[kMaxBasis];
    explicit Terms(int maxOrder) : count(0)
    {
        for(int order=0; order<=maxOrder; order++)
            for(int xorder=0; xorder<=order; xorder++)
                for(int yorder=0; yorder<=order-xorder; yorder++, count++)
                {
                    x[count]=xorder;
                    y[count]=yorder;
                    z[count]=order-yorder-xorder;
                }
    }
};
}

/// @brief Minus the bias field polynomial along a row of the image
/// @param powers the powers 0 to biasFieldOrder of the position of every x, one power after the other (see PowersOfX())
/// @param field nx values
void seg_EM::BiasFieldRow(const float * coefficients, const float * powers, int iy, int iz, float * field) const
{
    const int n=this->nx;
    const float ypos=Position(iy,this->ny), zpos=Position(iz,this->nz);
    float ypower[maxAllowedBCPowerOrder], zpower[maxAllowedBCPowerOrder];
    ypower[0]=zpower[0]=1;
    for(int order=1; order<=this->biasFieldOrder; order++)
    {
        ypower[order]=ypower[order-1]*ypos;
        zpower[order]=zpower[order-1]*zpos;
    }
    const Terms terms(this->biasFieldOrder);
    for(int ix=0; ix<n; ix++) field[ix]=0.0f;
    for(int term=0; term<terms.count; term++)
    {
        const float c=coefficients[term], y=ypower[terms.y[term]], z=zpower[terms.z[term]];
        const float * x=powers+(size_t)terms.x[term]*n;
        for(int ix=0; ix<n; ix++) field[ix]-=c*x[ix]*y*z;
    }
}

/// @brief The powers of the position of every x that BiasFieldRow() needs
std::vector<float> seg_EM::PowersOfX() const
{
    const int n=this->nx;
    std::vector<float> powers((size_t)(this->biasFieldOrder+1)*n,1.0f);
    for(int order=1; order<=this->biasFieldOrder; order++)
        for(int ix=0; ix<n; ix++) powers[order*(size_t)n+ix]=powers[(order-1)*(size_t)n+ix]*Position(ix,n);
    return powers;
}

/// @brief RunBiasField3D() for one image (Van Leemput 1999, equation 7)
void seg_EM::RunBiasField3DOptimised()
{
    const int numel=this->numElementsMasked, num_class=this->numberOfClasses, step=reduxFactorForBias;
    const float * image=static_cast<const float *>(this->InputImage->data);
    const Terms terms(this->biasFieldOrder);
    const int count=terms.count;
    float inv_v[maxNumbClass], mean[maxNumbClass];
    for(int cl=0; cl<num_class; cl++)
    {
        inv_v[cl]=1.0f/this->V[cl];
        mean[cl]=this->M[cl];
    }

    // The sums A'WA (upper triangle) and A'WR over every second voxel in x, y and z
    std::vector<float> AWA((size_t)count*count,0.0f);
    float WR[kMaxBasis]= {0.0f};
    int samples=0;
    // The powers of each position, with pow_int() as in the original
    std::vector<float> powers[3];
    const int dims[3]= {this->nx,this->ny,this->nz}, orders=this->biasFieldOrder+1;
    for(int axis=0; axis<3; axis++)
    {
        powers[axis].resize((size_t)dims[axis]*orders);
        for(int i=0; i<dims[axis]; i++)
            for(int order=0; order<orders; order++) powers[axis][(size_t)i*orders+order]=pow_int(Position(i,dims[axis]),order);
    }
    for(int iz=0; iz<this->nz; iz+=step)
    {
        for(int iy=0; iy<this->ny; iy+=step)
        {
            for(int ix=0; ix<this->nx; ix+=step)
            {
                const size_t index=((size_t)iz*this->ny+iy)*this->nx+ix;
                const int masked=this->L2S[index];
                if(masked<0) continue;
                samples++;
                // The weight of the voxel, and its weighted difference from the intensity its classes predict
                float W=0, predicted=0;
                for(int cl=0; cl<num_class; cl++)
                {
                    const float w=this->Expec[masked+(size_t)cl*numel]*inv_v[cl];
                    W+=w;
                    predicted+=w*mean[cl];
                }
                const float R=W*(image[index]-(predicted/W));

                float basis[kMaxBasis], weighted[kMaxBasis];
                const float * x=&powers[0][(size_t)ix*orders], * y=&powers[1][(size_t)iy*orders], * z=&powers[2][(size_t)iz*orders];
                for(int i=0; i<count; i++) basis[i]=x[terms.x[i]]*y[terms.y[i]]*z[terms.z[i]];
                for(int i=0; i<count; i++) weighted[i]=basis[i]*W;
                for(int j=0; j<count; j++)
                {
                    float * sums=&AWA[(size_t)j*count];
                    const float b=basis[j];
                    for(int i=j; i<count; i++) sums[i]+=weighted[i]*b;
                }
                for(int i=0; i<count; i++) WR[i]+=basis[i]*R;
            }
        }
    }
    this->numelBias=samples;
    if(this->verbose_level>0)
    {
        cout << "Number of samples for BiasField = " << samples<<", with "<<count<<" basis functions\n";
        flush(cout);
    }

    seg_Matrix <double> inverse(count,count), right(count,1), solution(count,1);
    for(int j=0; j<count; j++)
    {
        for(int i=j; i<count; i++)
        {
            inverse.setvalue(i,j,(double)AWA[i+(size_t)j*count]);
            inverse.setvalue(j,i,(double)AWA[i+(size_t)j*count]);
        }
        right.setvalue(j,0,WR[j]!=WR[j] ? 1.0 : (double)WR[j]);
    }
    inverse.invert();
    solution.settoproduct(inverse,right);
    for(int i=0; i<count; i++)
    {
        double value=0;
        bool success;
        solution.getvalue(i,0,value,success);
        this->biasFieldCoeficients[i]=(float)value;
    }

    const std::vector<float> powersOfX=this->PowersOfX();
    std::vector<float> field(this->nx);
    const int * masked=this->L2S;
    for(int iz=0; iz<this->nz; iz++)
    {
        for(int iy=0; iy<this->ny; iy++, masked+=this->nx)
        {
            bool any=false;
            for(int ix=0; ix<this->nx; ix++) any|=masked[ix]>=0;
            if(!any) continue;
            this->BiasFieldRow(this->biasFieldCoeficients,powersOfX.data(),iy,iz,field.data());
            for(int ix=0; ix<this->nx; ix++)
                if(masked[ix]>=0) this->BiasField[masked[ix]]=field[ix];
        }
    }
}
