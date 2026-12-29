// [leukoquant patch] DoubleEuclideanDistance_3D gives exactly the bits of the original, copied verbatim below in namespace
// original. Random objects, sizes, speeds and labels like those of a parcellation. Exit code 0 on pass.
// Usage: test_seg_fast_marching [time]   ("time" adds a comparison of the speed on a volume of the size of a head)
#include "_seg_FMM.h"
#include "_seg_image_loops.h"

#include <math.h>
#include <stdlib.h>

#include <chrono>
#include <cstdio>
#include <cstring>
#include <map>
#include <random>
#include <vector>

namespace original
{
segPrecisionTYPE CalcGeoTime_long(long index,
                                  segPrecisionTYPE *GeoTime,
                                  segPrecisionTYPE SpeedI,
                                  int * neighbour,
                                  segPrecisionTYPE Max)
{

    segPrecisionTYPE average=0.0f;
    int neighbour_index_true;
    segPrecisionTYPE counter=0.0f;
    segPrecisionTYPE a=0.0f, c=0.0f;

    long neighbour_index[2]= {0};
    for(long i=0; i<6; i+=2)
    {
        neighbour_index[0]=index+neighbour[i];
        neighbour_index[1]=index+neighbour[i+1];
        if(((GeoTime[neighbour_index[0]]<Max &&GeoTime[neighbour_index[0]]>0) || (GeoTime[neighbour_index[1]]<Max &&GeoTime[neighbour_index[1]]>0)))
        {
            neighbour_index_true=(GeoTime[neighbour_index[0]]<GeoTime[neighbour_index[1]])?neighbour_index[0]:neighbour_index[1];
            average+=GeoTime[neighbour_index_true];
            counter+=1.0f;

        }
    }
    average=average/counter;

    for(long i=0; i<6; i+=2)
    {
        neighbour_index[0]=index+neighbour[i];
        neighbour_index[1]=index+neighbour[i+1];
        if(((GeoTime[neighbour_index[0]]<Max &&GeoTime[neighbour_index[0]]>0) || (GeoTime[neighbour_index[1]]<Max &&GeoTime[neighbour_index[1]]>0)))
        {
            a+=1.0f;
            neighbour_index_true=(GeoTime[neighbour_index[0]]<GeoTime[neighbour_index[1]])?neighbour_index[0]:neighbour_index[1];
            c += powf(GeoTime[neighbour_index_true]-average,2);
        }
    }

    c -= SpeedI;
    if((-4.0f*a*c)>0)
    {
        return sqrtf(-4.0f*a*c)/(2.0f*a)+average;
    }
    else
    {
        return average;
    }
}

float * DoubleEuclideanDistance_3D(bool *LablePtr, float * speedptr,
                                   ImageSize * CurrSizes)
{

    long i, NumElements, centre_index;
    NumElements=CurrSizes->xsize*CurrSizes->ysize*CurrSizes->zsize;
    int MaxGeoTime=200;
    i=0;
    int neighbour6[6]= {0};
    neighbour6[0]=-1;
    neighbour6[1]=1;
    neighbour6[2]=-1*CurrSizes->xsize;
    neighbour6[3]=CurrSizes->xsize;
    neighbour6[4]=-1*CurrSizes->xsize*CurrSizes->ysize;
    neighbour6[5]=CurrSizes->xsize*CurrSizes->ysize;
    float speed=1;

    typedef std::multimap <segPrecisionTYPE, long> MapLengthType;
    typedef std::pair <segPrecisionTYPE, long> PairType;


    MapLengthType MapLength;
    MapLengthType::iterator first_element=MapLength.begin();

    char * Labels = (char *) calloc(NumElements, sizeof(char));
    int mycounter=0;
    bool *Border= (bool *) calloc(NumElements, sizeof(bool));
    float *GeoTime= (float *) calloc(NumElements, sizeof(float));

    for(centre_index=0; centre_index<NumElements; centre_index++)
    {
        if(speedptr!=NULL)
        {
            if(speedptr[centre_index]<=0.000001)
                speedptr[centre_index]=speedptr[centre_index]+0.000001;
        }
        if(LablePtr[centre_index])
        {
            Labels[centre_index]=0;
            GeoTime[centre_index]=0;
        }
        else
        {
            mycounter++;
            Labels[centre_index]=2;
            GeoTime[centre_index]=MaxGeoTime;
        }
    }


    centre_index=0;
    for(long zpos=0; zpos<CurrSizes->zsize; zpos++)
    {
        for(long ypos=0; ypos<CurrSizes->ysize; ypos++)
        {
            for(long xpos=0; xpos<CurrSizes->xsize; xpos++)
            {
                Border[centre_index]=0;
                if(xpos==0 || xpos==(CurrSizes->xsize-1) || ypos==0 || ypos==(CurrSizes->ysize-1) || zpos==0 || zpos==(CurrSizes->zsize-1))
                {
                    Border[centre_index]=1;
                }
                centre_index++;
            }
        }
    }


    bool flagadd=false;
    long index_neighbour;
    for(centre_index=0; centre_index<NumElements; centre_index++)
    {
        if(!Border[centre_index] && Labels[centre_index]==2)
        {
            flagadd=false;
            for(i=0; i<6; i++)
            {
                index_neighbour=centre_index+neighbour6[i];
                if(!flagadd && index_neighbour>=0 && Labels[index_neighbour]==0)
                {
                    flagadd=true;
                }
            }
            if(flagadd)
            {
                Labels[centre_index]=1;
                if(speedptr!=NULL)speed=speedptr[centre_index];
                MapLength.insert(PairType(speed*0.5F, centre_index));
                GeoTime[centre_index]=speed*0.5F;
            }
        }
    }

    segPrecisionTYPE oldGeoTime, newGeoTime;
    while(MapLength.empty()==false)
    {
        first_element=MapLength.begin();
        centre_index=first_element->second;
        if(first_element->first==GeoTime[centre_index])
        {
            Labels[centre_index]=0;
            if(!Border[centre_index])
            {
                for(i=0; i<6; i++)
                {
                    index_neighbour=centre_index+neighbour6[i];
                    if(index_neighbour>=0)
                    {
                        if (Labels[index_neighbour]>0 && !Border[index_neighbour])
                        {
                            if(speedptr!=NULL)speed=speedptr[index_neighbour];
                            oldGeoTime=GeoTime[index_neighbour];
                            newGeoTime=CalcGeoTime_long(index_neighbour, GeoTime, speed, neighbour6, MaxGeoTime);
                            if(newGeoTime<oldGeoTime && newGeoTime<MaxGeoTime)
                            {
                                GeoTime[index_neighbour]=newGeoTime;
                                MapLength.insert(PairType(newGeoTime, index_neighbour));
                                Labels[index_neighbour]=1;
                            }
                        }
                    }
                }
            }
        }
        MapLength.erase(first_element);
    }


    centre_index=0;
    for(long zpos=0; zpos<CurrSizes->zsize; zpos++)
    {
        for(long ypos=0; ypos<CurrSizes->ysize; ypos++)
        {
            for(long xpos=0; xpos<CurrSizes->xsize; xpos++)
            {
                if(xpos==0 || xpos==(CurrSizes->xsize-1) || ypos==0 || ypos==(CurrSizes->ysize-1) || zpos==0 || zpos==(CurrSizes->zsize-1))
                {
                    GeoTime[centre_index]=MaxGeoTime;
                }
                centre_index++;
            }
        }
    }


    float *GeoTime2= (float *) calloc(NumElements, sizeof(float));
    for(centre_index=0; centre_index<NumElements; centre_index++)
    {
        if(!LablePtr[centre_index])
        {
            Labels[centre_index]=0;
            GeoTime2[centre_index]=0;
        }
        else
        {
            mycounter++;
            Labels[centre_index]=2;
            GeoTime2[centre_index]=MaxGeoTime;
        }
    }

    for(centre_index=0; centre_index<NumElements; centre_index++)
    {
        if(!Border[centre_index] && Labels[centre_index]==2)
        {
            flagadd=false;
            for(i=0; i<6; i++)
            {
                index_neighbour=centre_index+neighbour6[i];
                if(!flagadd && index_neighbour>=0 && Labels[index_neighbour]==0)
                {
                    flagadd=true;
                }
            }
            if(flagadd)
            {

                Labels[centre_index]=1;
                if(speedptr!=NULL)speed=speedptr[centre_index];

                MapLength.insert(PairType(speed*0.5F, centre_index));
                GeoTime2[centre_index]=speed*0.5F;
            }
        }
    }

    while(MapLength.empty()==false)
    {
        first_element=MapLength.begin();
        centre_index=first_element->second;
        if(first_element->first==GeoTime2[centre_index])
        {
            Labels[centre_index]=0;
            if(!Border[centre_index])
            {
                for(i=0; i<6; i++)
                {
                    index_neighbour=centre_index+neighbour6[i];
                    if(index_neighbour>=0)
                    {
                        if (Labels[index_neighbour]>0 && !Border[index_neighbour])
                        {
                            oldGeoTime=GeoTime2[index_neighbour];
                            if(speedptr!=NULL)speed=speedptr[index_neighbour];
                            newGeoTime=CalcGeoTime_long(index_neighbour, GeoTime2, speed, neighbour6, MaxGeoTime);
                            if(newGeoTime<oldGeoTime && newGeoTime<MaxGeoTime)
                            {
                                GeoTime2[index_neighbour]=newGeoTime;
                                MapLength.insert(PairType(newGeoTime, index_neighbour));
                                Labels[index_neighbour]=1;
                            }
                        }
                    }
                }
            }
        }
        MapLength.erase(first_element);
    }



    for(centre_index=0; centre_index<NumElements; centre_index++)
    {

        GeoTime[centre_index]=!LablePtr[centre_index]?(-1.0f*GeoTime[centre_index]):(GeoTime2[centre_index]);
    }

    centre_index=0;
    for(long zpos=0; zpos<CurrSizes->zsize; zpos++)
    {
        for(long ypos=0; ypos<CurrSizes->ysize; ypos++)
        {
            for(long xpos=0; xpos<CurrSizes->xsize; xpos++)
            {
                if(Border[centre_index])
                {
                    int xshift=(xpos==0)?1:(xpos==(CurrSizes->xsize-1)?-1:0);
                    int yshift=(ypos==0)?1:(ypos==(CurrSizes->ysize-1)?-1:0);
                    int zshift=(zpos==0)?1:(zpos==(CurrSizes->zsize-1)?-1:0);
                    GeoTime[centre_index]=GeoTime[(centre_index+neighbour6[1]*xshift+neighbour6[3]*yshift+neighbour6[5]*zshift)];
                }
                centre_index++;
            }
        }
    }

    free(Labels);
    free(Border);
    free(GeoTime2);
    return GeoTime;
}
void Dillate(float * Image,
             int kernel,
             ImageSize * Currentsize)
{

    int dimensions[3];
    dimensions[0]=Currentsize->xsize;
    dimensions[1]=Currentsize->ysize;
    dimensions[2]=Currentsize->zsize;
    int xyzpos[3];
    int shiftdirection[3];
    shiftdirection[0]=1;
    shiftdirection[1]=dimensions[0];
    shiftdirection[2]=dimensions[1]*dimensions[0];
    float * Buffer = new float [(dimensions[1])*(dimensions[0])*(dimensions[2])];

    if(Buffer == NULL)
    {
        fprintf(stderr,"* Error when alocating Buffer in void Dillate(): Not enough memory\n");
        exit(1);
    }

    float tmpvalue=0;
    for(int tp=0; tp<Currentsize->tsize; tp++){
        for(int currentdirection=0; currentdirection<3; currentdirection++) //Buffer aint each direction
        {
            int index=0;
            for(xyzpos[2]=0; xyzpos[2]<dimensions[2]; xyzpos[2]++)
            {
                for(xyzpos[1]=0; xyzpos[1]<dimensions[1]; xyzpos[1]++)
                {
                    for(xyzpos[0]=0; xyzpos[0]<dimensions[0]; xyzpos[0]++)
                    {
                        tmpvalue=-1e32;
                        for(int shift=((xyzpos[currentdirection]<kernel)?-xyzpos[currentdirection]:-kernel); shift<=((xyzpos[currentdirection]>=(dimensions[currentdirection]-kernel))?(int)dimensions[currentdirection]-xyzpos[currentdirection]-1:kernel); shift++)
                        {
                            if(Image[index+shift*shiftdirection[currentdirection]+tp*dimensions[0]*dimensions[1]*dimensions[2]]>tmpvalue)
                            {
                                tmpvalue=Image[index+shift*shiftdirection[currentdirection]+tp*dimensions[0]*dimensions[1]*dimensions[2]];
                            }

                        }
                        Buffer[index]=tmpvalue;
                        index++;
                    }
                }
            }
            for(int i=0; i<(dimensions[1]*dimensions[0]*dimensions[2]); i++)
            {
                Image[i+tp*dimensions[0]*dimensions[1]*dimensions[2]]=Buffer[i];
            }
        }
    }

    delete [] Buffer;

    return;
}
}  // namespace original

static double Seconds()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// Compares both functions on one object; the number of voxels that differ, and the seconds of each
static long Compare(const std::vector<char> & Object, const std::vector<float> & Speeds, int nx, int ny, int nz,
                    double * Times = NULL)
{
    ImageSize Size = ImageSize();
    Size.xsize = nx;
    Size.ysize = ny;
    Size.zsize = nz;
    Size.numel = (long)nx * ny * nz;
    std::vector<char> Mask(Object);
    std::vector<float> SpeedsA(Speeds), SpeedsB(Speeds);   // both functions change speeds of zero
    bool * Label = reinterpret_cast<bool *>(&Mask[0]);
    const double t0 = Seconds();
    float * A = original::DoubleEuclideanDistance_3D(Label, Speeds.empty() ? NULL : &SpeedsA[0], &Size);
    const double t1 = Seconds();
    float * B = ::DoubleEuclideanDistance_3D(Label, Speeds.empty() ? NULL : &SpeedsB[0], &Size);
    if (Times != NULL)
    {
        Times[0] = t1 - t0;
        Times[1] = Seconds() - t1;
    }
    long Different = 0;
    for (long v = 0; v < (long)Size.numel; v++)
        Different += memcmp(A + v, B + v, sizeof(float)) != 0;
    Different += SpeedsA != SpeedsB;
    free(B);
    // With a limit: the full distances, limited afterwards
    static const float Limits[] = {1, 2, 5, 13, 60, 199};
    for (int k = 0; k < 6 && Speeds.empty(); k++)
    {
        const double t2 = Seconds();
        float * C = ::DoubleEuclideanDistance_3D(Label, NULL, &Size, Limits[k]);
        if (Times != NULL)
            printf("  limit %.0f: %.2f s\n", Limits[k], Seconds() - t2);
        for (long v = 0; v < (long)Size.numel; v++)
        {
            const float Expected = A[v] > Limits[k] ? Limits[k] : A[v] < -Limits[k] ? -Limits[k] : A[v];
            Different += memcmp(&Expected, C + v, sizeof(float)) != 0;
        }
        free(C);
    }
    free(A);
    return Different;
}

// Dilate against the original Dillate: values with ties, zeros of both signs and NaN; the number of values that differ
static long CompareDilation(int nx, int ny, int nz, int nt, int Kernel, std::mt19937 & Random)
{
    ImageSize Size = ImageSize();
    Size.xsize = nx;
    Size.ysize = ny;
    Size.zsize = nz;
    Size.tsize = nt;
    Size.usize = 1;
    Size.numel = (long)nx * ny * nz;
    static const float Values[] = {0.0f, -0.0f, 1.0f, 2.5f, -3.0f, NAN, -1e33f, 1e30f};
    std::vector<float> A((size_t)nx * ny * nz * nt);
    const int Kinds = 1 + Random() % 8;
    for (size_t v = 0; v < A.size(); v++)
        A[v] = Values[Random() % Kinds];
    std::vector<float> B(A);
    original::Dillate(&A[0], Kernel, &Size);
    seg_image_loops::Dilate(&B[0], Kernel, &Size);
    long Different = 0;
    for (size_t v = 0; v < A.size(); v++)
        Different += memcmp(&A[v], &B[v], sizeof(float)) != 0;
    return Different;
}

// Blobs: spheres of random centre and radius
static void AddBlobs(std::vector<char> & Object, int nx, int ny, int nz, int Numb, float MaxRadius, std::mt19937 & Random)
{
    std::uniform_real_distribution<float> U(0, 1);
    for (int b = 0; b < Numb; b++)
    {
        const float cx = U(Random) * nx, cy = U(Random) * ny, cz = U(Random) * nz, r = 0.5f + U(Random) * MaxRadius;
        for (int z = 0, v = 0; z < nz; z++)
            for (int y = 0; y < ny; y++)
                for (int x = 0; x < nx; x++, v++)
                    if ((x - cx) * (x - cx) + (y - cy) * (y - cy) + (z - cz) * (z - cz) < r * r)
                        Object[v] = 1;
    }
}

int main(int argc, char ** argv)
{
    std::mt19937 Random(1);
    std::uniform_real_distribution<float> U(0, 1);
    int Failures = 0, Cases = 0;
    for (int n = 0; n < 600; n++)
    {
        const int nx = 3 + Random() % 40, ny = 3 + Random() % 40, nz = 3 + Random() % 30;
        std::vector<char> Object((size_t)nx * ny * nz, 0);
        const int Kind = n % 6;   // 0 empty or full, 1 a few voxels, 2 noise, 3 to 5 blobs
        if (Kind == 0)
            std::fill(Object.begin(), Object.end(), (char)(n / 6 % 2));
        else if (Kind == 1)
            for (int k = 0; k < 3; k++)
                Object[Random() % Object.size()] = 1;
        else if (Kind == 2)
            for (size_t v = 0; v < Object.size(); v++)
                Object[v] = U(Random) < 0.3f;
        else
            AddBlobs(Object, nx, ny, nz, 1 + Random() % 5, 10, Random);
        std::vector<float> Speeds;
        const int SpeedKind = n / 6 % 5;   // 0 none, 1 one, 2 random, 3 steps with many ties and zeros, 4 very slow
        if (SpeedKind > 0)
        {
            Speeds.resize(Object.size());
            for (size_t v = 0; v < Speeds.size(); v++)
                Speeds[v] = SpeedKind == 1 ? 1.0f : SpeedKind == 2 ? U(Random) * 3 : SpeedKind == 3 ? (float)(Random() % 3)
                                                                                                    : 100 * U(Random);
        }
        const long Different = Compare(Object, Speeds, nx, ny, nz);
        Cases++;
        if (Different)
        {
            Failures++;
            printf("FAIL: case %d (%d x %d x %d, object %d, speed %d): %ld voxels differ\n", n, nx, ny, nz, Kind, SpeedKind,
                   Different);
        }
    }
    for (int n = 0; n < 300; n++)
    {
        const int nx = 1 + Random() % 20, ny = 1 + Random() % 20, nz = 1 + Random() % 20, nt = 1 + Random() % 2, Kernel = Random() % 7;
        const long Different = CompareDilation(nx, ny, nz, nt, Kernel, Random);
        Cases++;
        Failures += Different != 0;
        if (Different)
            printf("FAIL: dilation %d x %d x %d x %d by %d: %ld values differ\n", nx, ny, nz, nt, Kernel, Different);
    }
    if (argc > 1 && strcmp(argv[1], "time") == 0)
    {
        const int nx = 192, ny = 256, nz = 256;
        std::vector<char> Object((size_t)nx * ny * nz, 0);
        AddBlobs(Object, nx, ny, nz, 8, 20, Random);
        double Times[2];
        const long Different = Compare(Object, std::vector<float>(Object.size(), 1.0f), nx, ny, nz, Times);
        Cases++;
        Failures += Different != 0;
        printf("%d x %d x %d: original %.2f s, now %.2f s, %ld voxels differ\n", nx, ny, nz, Times[0], Times[1], Different);
        const long DifferentLimited = Compare(Object, std::vector<float>(), nx, ny, nz, Times);
        Cases++;
        Failures += DifferentLimited != 0;
        printf("with limits: %ld voxels differ\n", DifferentLimited);
    }
    printf("%d cases, %d failures\n", Cases, Failures);
    return Failures != 0;
}
