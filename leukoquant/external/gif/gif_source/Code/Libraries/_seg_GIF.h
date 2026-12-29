#pragma once

// [leukoquant patch] Must come before any NiftyReg/NiftySeg headers below:
// glibc's <dirent.h> declares its own DT_UNKNOWN (directory entry type),
// which collides with NiftyReg's nifti1.h #define DT_UNKNOWN (NIfTI
// datatype code) -- whichever one the preprocessor sees first "wins" and
// corrupts the other's declaration as a raw macro substitution. Getting
// dirent.h fully parsed first, before either nifti header, avoids this
// regardless of the NiftyReg-vs-NiftySeg include order below (which is
// controlled separately, for a different collision).
#include <dirent.h>

#include "rapidxml.hpp"
#include "rapidxml_print.hpp"

#include <Eigen/LU>
#include <Eigen/Cholesky>
#include <Eigen/SVD>
#include <iostream>
#include <algorithm>
#include <fstream>
#include <string>
#include <sstream>
#include <iostream>
#include <map>
#include <cmath>
#include <cstdlib>

// [leukoquant patch] NiftyReg's nifti1_io.h and NiftySeg's own vendored
// copy of the same header share a guard name (added to NiftyReg's copy to
// stop them redefining the same structs when both are linked together --
// see niftilib/nifti1_io.h in the vendored NiftyReg source for details).
// Whichever one is #included FIRST is the one that actually runs; the
// second is just skipped. NiftyReg's copy also does real RNifti setup
// (RN_DEBUG, Rf_warning fallback macros, etc.) that NiftySeg's plain copy
// knows nothing about, so NiftyReg's needs to go first here -- if
// NiftySeg's _seg_tools.h (below) pulled its copy in first instead, that
// RNifti setup would be silently skipped and later fail to compile.
#ifdef _WIN32
#pragma push_macro("_WIN32")
#undef _WIN32
#endif
#pragma pop_macro("_WIN32")
#include "_reg_f3d2.h"
#include "_reg_aladin.h"
#include "_reg_aladin_sym.h"
#include "_reg_tools.h"
#include "HalvedImages.h"
#include "AladinContent.h"
#include "LqProfile.h"
#include "_gif_lncc.h"
#include "_gif_regions.h"

#include "_seg_tools.h"
#include "_seg_EM.h"



enum unsigned_int {LABEL,PROB,LABELSEG,PROBSEG,INTEN,INTENSORT,INTENMAP,LIKE,VEL};

using namespace std;
using namespace rapidxml;

typedef std::map <unsigned char, float> DataPointMap;
typedef std::pair <unsigned char, float> DataPointPair;

char * xmlReadFile(string filename);
xml_document<> * xmlReadFromCharPtr(char * filename);



//namespace patch
//{
//    template < typename T > std::string to_string( const T& n )
//    {
//        std::ostringstream stm ;
//        stm << n;
//        return stm.str() ;
//    }
//}


// Reference Counter
class RefCounter
{
private:
    int count;
public:
    void AddRef()
    {
        count++;
    }
    int Release()
    {
        return --count;
    }
    int getCount()
    {
        return this->count;
    }
};


// SMART Pointer

template <class T>
class smartPointer
{
private:
    T*    pData; // Generic pointer to be stored
    RefCounter* reference;
public:
    smartPointer();

    smartPointer(T* pValue);

    smartPointer(const smartPointer<T>& sp);

    T* cPTR();

    ~smartPointer();

    T& operator* ();

    T* operator-> ();

    void printCounter();

    smartPointer<T>& operator = (const smartPointer<T>& sp);
};

// Nifti_dataset class

class niftiObject
{
protected:
    string filename;

    nifti_image * file;
public:
    niftiObject();

    niftiObject(nifti_image * nifti_img);

    virtual ~niftiObject();

    virtual nifti_image * getPtr();

    string getFilename();

    void setFilename(string _filename);
};

class niftiDynamicObject : public niftiObject
{
public:

    niftiDynamicObject();

    niftiDynamicObject(nifti_image * nifti_img, bool _own);

    niftiDynamicObject(string filename,
                       bool read_data);


    nifti_image * getPtr();

    nifti_image * getPtrNoData();

    bool getLoadStatus();

    void load_data();

    void unload_data();

};

class geoObject : public niftiObject
{

public:

    geoObject();

    geoObject(nifti_image * nifti_img);

    void addIfSmaller(nifti_image * _input);

};


// Data structure to store the results dynamically.

class mapImage
{
protected:
    vector<DataPointMap *> Data;
public:
    mapImage(int size);

    mapImage(int _size,
             int * maskImage);

    ~mapImage();

    void addToPair(int index,
                   unsigned char label,
                   float value);

    void assignToPair(int index,
                      unsigned char label,
                      float value);

    void assignSortToPair(int index,
                          unsigned char maxItemsInSort,
                          float intensity,
                          float distance);

    float getValue(int index,
                   unsigned char label);

    float getValueOrNaN(int index,
                        unsigned char label);

    unsigned char getKeyWithMaxVal(int index);

    // [leukoquant] The labels present at a voxel, in ascending order, and their values; returns how many (0 outside the
    // mask). Loops over all labels that only add or compare getValue() give the same result over these few, because an
    // absent label has the value 0.
    int getPairs(int index, unsigned char (&labels)[256], float (&values)[256]);

    void mask(int * maskImage);
};


// Base database class

class Database
{
protected:
    vector< smartPointer<niftiDynamicObject> > datasets;
    string path;
    string description;
    bool initialised;

public:
    Database();
    virtual ~Database();

    virtual void init(string _folderpath,
                      string targetfilename);

    virtual void init(string _folderpath,
                      string _description,
                      string targetfilename);

    void setDescription(string _discription);

    string getDescription();

    string getPath();

    size_t getNumberOfDatasets();

    void unloadAllData(bool _verbose);

    void unloadDataFromDataset(unsigned int numb);

    nifti_image* getDatasetPtr(unsigned int numb);

    nifti_image *getDatasetNoDataPtr(unsigned int numb);

    string getDatasetName(unsigned int numb);

    void setDataset(unsigned int numb,
                    smartPointer<niftiDynamicObject> newDataset);

};


// Derived database class with extra properties

class infoDatabase : public Database
{
protected:
    string fname;
    string nt;
    vector<string> extrafiles;
    unsigned int type;
    smartPointer<niftiDynamicObject> target_nifti;
    int * target_nifti_int_mask;

public:

    using Database::init;
    void init(string _folderpath,
              smartPointer< Database>rootdb,
              string target_filename);

    void init(smartPointer<Database> rootdb);

    void setType(string _type);

    unsigned int getType();

    void setFname(string _fname);

    string getFname();

    void setExtraFiles(vector<string> _extrafiles);

    vector<string> getExtraFiles();

    int getNt();

    void unloadTarget();

    void setTarget(string _target_filename);

    nifti_image * getTargetPtr();

    void setMaskPtr(int * _mask_PTR);

    int * getMaskPtr();

    ~infoDatabase();
};


// Main GIF class

class GIF
{
protected:
    // Vars
    char * xmlFileCharPtr;
    smartPointer<Database> rootdb;
    smartPointer<infoDatabase> cppdb;
    vector< smartPointer<mapImage> > resultsInfoDB;
    vector< smartPointer<geoObject> > resultsGeoDB;
    vector< smartPointer<infoDatabase> > infoDB;
    vector< smartPointer<infoDatabase> > geoDB;
    vector< smartPointer<mat44> > affDB;

    smartPointer<niftiDynamicObject> target;
    smartPointer<niftiDynamicObject> targetLaplacian;
    smartPointer<niftiDynamicObject> groupMask;

    smartPointer<mat44> DatabaseToTargetAffine;
    smartPointer< xml_document<> > xml;
    string basePath;
    string resultsPath;
    string inputAffine;

    int * targetMask;
    int sFormAligned;
    bool saveTransformations;
    bool updateLab;
    bool saveGeo;
    bool regStopAfterAffine;
    int verbose;
    int ompj;
    float kernelstdDef;
    float kernelstdSsd;
    float kernelstdLncc;
    float kernelstdT1DTI;
    float weightLSSD;
    float weightDEF;
    float weightLNCC;
    float weightT1DTI;
    float temperature;
    unsigned char sortMaxItems;
    float sortBeta;

    int nrr_metric;
    bool regRunSecondLevel;    // set by -regSL, but there is no second level
    float regBendingEnergyWeight;
    float regJacobianLogWeight;
    int regSpeed;
    std::vector<int> labelRegion;   // [leukoquant] voxels that can get a label (_gif_regions.h); empty: compute all voxels
    std::vector<int> fieldRegion;   // [leukoquant] voxels whose deformation is needed for these
    gif_fusion::CpuLncc cpuLncc;    // [leukoquant] LNCC distance on the CPU, with what it keeps between two atlases
    int segOptim;       // [leukoquant] 1: optimised functions of seg_EM; 0: the original ones, with the same result
    int segMask;        // [leukoquant] 1: segment every tissue of the atlas; 0: only classes above 4, as the original source
    int tivMask;        // [leukoquant] 1: masks _TIV and _Brain without the labels outside the skull; 0: with them, as upstream
    std::map<int, std::vector<gif_fusion::LabelMasks>> masksOfLabels;   // [leukoquant] these masks, by information database
    int readAhead;      // [leukoquant] 1: read the next atlas on a second thread during a registration; 0: read when needed
    int regReuse;       // [leukoquant] 1: the registrations share their smoothed and halved images; 0: each makes its own
    float probthresh;

    // [leukoquant] What the registrations share. The affine and the non-linear registration use only halved images (2 and 3
    // times at most), so once these exist the full images are not read or copied any more. Values as without sharing.
    std::shared_ptr<const HalvedImages> targetHalved;
    std::shared_ptr<const HalvedImages> targetMaskHalved;               // remade when the group mask changes targetMask
    std::vector< std::shared_ptr<const HalvedImages> > atlasHalved;     // per atlas, from its affine to its non-linear registration

    float segRFsmo;
    float segRFalpha;
    float segMRFbeta;
    float segMinNumIter;

    // General Functions
    // [leukoquant] Whether the registrations of this atlas can share images (single time point, not switched off).
    bool canShareImages(unsigned int subnumb);

    // [leukoquant] Give a registration (reg_aladin or reg_f3d) the shared images, making those that do not exist yet.
    template <class Registration>
    void setSharedImages(Registration * registration, unsigned int subnumb);

    void RegisterSubjectAffine(unsigned int subnumb);

    void RegisterSubjectAffineImprove(unsigned int subnumb);

    void RegisterSubjectNRR(unsigned int subnumb);

    void RegisterAllSubjectsAndGetAffine();

    void RegisterAllSubjectsAndGetCPP();

    void AverageAffine();

    void PropagateSubjectInformation(unsigned int subnumb);

    void PropagateAllSubjectsInformation();

    // [leukoquant] Why the propagation is not the plain case that the faster versions are written for ("" if it is)
    string whyNotPlainLabels();

    // Flow Functions
    void informationFlow(unsigned int databasenumb,
                         unsigned int subnumb,
                         nifti_image * DeformationField,
                         nifti_image * DistanceImage);

    void informationFlowLabel(unsigned int databasenumb,
                              unsigned int subnumb,
                              nifti_image * DeformationField,
                              nifti_image * DistanceImage);

    void flowLabelsOfRegion(unsigned int databasenumb,
                            unsigned int subnumb,
                            nifti_image * DeformationField,
                            nifti_image * DistanceImage);

    void informationFlowProb(unsigned int databasenumb,
                             unsigned int subnumb,
                             nifti_image * DeformationField,
                             nifti_image * DistanceImage);

    void informationFlowInten(unsigned int databasenumb,
                              unsigned int subnumb,
                              nifti_image * DeformationField,
                              nifti_image * DistanceImage);

    void informationFlowIntenSort(unsigned int databasenumb,
                                  unsigned int subnumb,
                                  nifti_image * DeformationField,
                                  nifti_image * DistanceImage);

    void informationFlowIntenMAP(unsigned int databasenumb,
                                   unsigned int subnumb,
                                   nifti_image *DeformationField);

    void informationFlowLikelihood(unsigned int databasenumb,
                                   unsigned int subnumb,
                                   nifti_image *DeformationField);

    void informationFlowVelocityField(unsigned int databasenumb,
                                      unsigned int subnumb,
                                      nifti_image *DeformationField,
                                      nifti_image * DistanceImage);

    // Output functions
    void processAndSaveResults();

    void processAndSaveResultingFlow(unsigned int databasenumb);

    void processAndSaveFlowAsLabel(unsigned int databasenumb);

    void processAndSaveFlowAsProb(unsigned int databasenumb);

    void processAndSaveFlowAsLabelSeg(unsigned int databasenumb);

    void processAndSaveFlowAsProbSeg(unsigned int databasenumb);

    void processAndSaveFlowAsInten(unsigned int databasenumb);

    void processAndSaveFlowAsIntenSort(unsigned int databasenumb);

    void processAndSaveFlowAsIntenMAP(unsigned int databasenumb);

    void processAndSaveFlowAsVel(unsigned int databasenumb);

    void postprocessNeuromorphometricsFix(float * ResultingLabelsPtr, nifti_image * ResultingLabels);

    bool postprocessXML(string saveFilename,
                             string baseXMLFilename,
                             vector< vector<int> > mapping,
                             nifti_image * BiasFieldCorrected,
                             nifti_image * TissueSegmentation, nifti_image *categoricalSegmentation,
                             mapImage * currentInfoDB);

    double postprocessEstimateLabelCNR(int label1,int label2,
                                       vector< vector<int> > mapping,
                                       nifti_image * BiasFieldCorrected,
                                       nifti_image * TissueSegmentation,
                                       mapImage * resultsInfoDB);

    double postprocessEstimateTissueCNR(int tissue1,int tissue2,
                                        nifti_image * BiasFieldCorrected,
                                        nifti_image * TissueSegmentation);

    double postprocessEstimateLabelSNR(int label, vector<vector<int> > mapping,
                                       nifti_image * BiasFieldCorrected,
                                       nifti_image * TissueSegmentation,
                                       mapImage * resultsInfoDB);

    double postprocessEstimateTissueSNR(int tissue,
                                        nifti_image * BiasFieldCorrected,
                                        nifti_image * TissueSegmentation);

    // [leukoquant] Volumes of all labels in one pass over the image (index: label).
    vector<double> postprocessEstimateLabelProbabilisticVolumes(const vector<vector<int> > & mapping,
                                          nifti_image * TissueSegmentation,
                                          mapImage * resultsInfoDB);

    vector<double> postprocessEstimateLabelCategoricalVolumes(nifti_image * categoricalSegmentation);

    double postprocessEstimateTissueProbabilisticVolume(int tissue,
                                           nifti_image * TissueSegmentation);

    double postprocessEstimateTissueCategoricalVolume(int tissue,
                                           nifti_image * TissueSegmentation);

    // Tools -> Fetch data ptr (owned by the object)
    char getSformAlignedDatabase();

    bool getAndSaveTransformations();

    char getVerbose();

    nifti_image * getDatabaseTarget(unsigned int databaseNumb);

    // Tools -> Create data (owned by the caller)
    nifti_image * createResampledImageUsingDeformationField(nifti_image * ImageToResample,
                                                            nifti_image * TargetImage,
                                                            nifti_image * DeformationField,
                                                            unsigned int typeOfInterpolation,
                                                            int * mask=NULL);   // [leukoquant] voxels to compute (NULL: all); the others are not set

    nifti_image * createTransportVectorUsingDeformationField(nifti_image *ImageToResample,
                                                             nifti_image *FloatingImage,
                                                             nifti_image *TargetImage,
                                                             nifti_image * DeformationField,
                                                             unsigned int typeOfInterpolation);

    nifti_image * createResampledImageUsingSForm(nifti_image * ImageToResample,
                                                 nifti_image * TargetImage,
                                                 unsigned int typeOfInterpolation,
                                                 int * mask=NULL);  // [leukoquant] voxels to compute (NULL: all); the others are NaN

    nifti_image * createResampledImageUsingAffine(nifti_image * ImageToResample,
                                                  nifti_image * TargetImage,
                                                  mat44 * InputAffine,
                                                  unsigned int typeOfInterpolation);

    nifti_image * createDeformationFieldFromGlobalTargetToDatabaseTarget(nifti_image * DeformationField,
                                                                         unsigned int databasenumb,
                                                                         int * mask=NULL);  // [leukoquant] as above; the others are not deformed

    nifti_image * createDeformationFieldFromSubjectToGeneralTarget(unsigned int subnumb);

    nifti_image * createDistanceFromSubject(unsigned int subnumb,
                                            nifti_image * Deformation);

    nifti_image * createDistanceF(unsigned int subnumb,
                                  nifti_image * Deformation);

    nifti_image * createDistanceL(unsigned int subnumb,
                                  nifti_image * Deformation);

    nifti_image * createDistanceLNCC(unsigned int subnumb,
                                     nifti_image * Deformation);

    nifti_image * createDistanceT1DTI(unsigned int subnumb,
                                      nifti_image *Deformation);

    nifti_image * createTargetMask();


    // [leukoquant] The names of the items of one list of labels.xml ("labels" or "tissues"), by number
    std::map<int,string> readNamesXml(string _filename, const char * _list);
    // [leukoquant] Fills masksOfLabels; ends the program with an error if labels.xml does not settle them
    void findMasksOfLabels();
    vector< vector<int> > readLabMappingXml(string _filename,
                                            unsigned char _maxsize);

    void allocateInfoGeoResStuctures();

    void freeMemory();


    void normaliseImage(nifti_image *img_to_normalise, nifti_image *reference_image, int * mask);

    void processAndSaveFlowAsLike(unsigned int databasenumb);

    void WriteAffineFile(mat44 *mat, const char *fileName);

    nifti_image *createLaplacian();

    void setRoiMask(string _filename);

    void updateTargetMaskWithGroupMask();

public:
    GIF(string _xmlFilename,
        string _target_filename);

    ~GIF();

    // Main control/execute function

    void Run();

    // Object setup
    void setTransformationsFolder(string _target_folder);

    void setRootTargetMask(string _target_filename);

    void setDatabaseTarget(string _database_fname,
                           string _target_filename);

    void setDatabaseTargetMask(string _database_fname,
                               string _target_filename);

    void setSformAlignedDatabase(char _sform_aligned);

    void setInputAffineFromDatabase(string _input_affine);

    void setResultsPath(string _path);

    void setVerbose(char _verbose);

    void set_kernelstd_def(float _value);

    void set_kernelstd_ssd(float _value);

    void set_kernelstd_lncc(float _value);

    void set_kernelstd_t1dti(float _value);

    void set_weight_def(float _value);

    void set_weight_ssd(float _value);

    void set_weight_lncc(float _value);

    void set_weight_t1dti(float _value);

    void set_temperature(float _value);

    void set_nrr_metric(char _value);

    void set_sort_beta(float _value);

    void set_sort_number(char _value);

    void set_regRunSecondLevel(bool _value);

    void set_regBendingEnergyWeight(float _value);

    void set_regJacobianLogWeight(float _value);

    void set_regSpeed(int _value);

    void set_regReuse(int _value);

    void set_readAhead(int _value);
    void set_segOptim(int _value);
    void set_segMask(int _value);
    void set_tivMask(int _value);

    void set_probthresh(float _value);

    void set_segRFsmo(float _value);

    void set_segRFalpha(float _value);

    void set_segMRFbeta(float _value);

    void set_segMinNumIter(float _value);

    void set_updateLab(bool _value);

    void set_saveGeo(bool _value);

    void set_regAffOnly(bool _value);

    void set_ompj(int ompj);

};

