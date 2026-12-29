#include "Platform.h"
#include "CpuKernelFactory.h"
// [leukoquant] This copy has the CPU platform only; the others of upstream stay in the list of names in Platform.h.

/* *************************************************************** */
Platform::Platform(const PlatformType platformTypeIn) {
    platformType = platformTypeIn;
    if (platformType == PlatformType::Cpu) {
        platformName = "CPU";
        computeFactory = new ComputeFactory();
        contentCreatorFactory = new ContentCreatorFactory();
        kernelFactory = new CpuKernelFactory();
        measureCreatorFactory = new MeasureCreatorFactory();
    }
    else NR_FATAL_ERROR("Unsupported platform type");
}
/* *************************************************************** */
Platform::~Platform() {
    delete computeFactory;
    delete contentCreatorFactory;
    delete kernelFactory;
    delete measureCreatorFactory;
}
/* *************************************************************** */
std::string Platform::GetName() const {
    return platformName;
}
/* *************************************************************** */
PlatformType Platform::GetPlatformType() const {
    return platformType;
}
/* *************************************************************** */
void Platform::SetGpuIdx(unsigned gpuIdxIn) {
    if (platformType == PlatformType::Cpu) {
        gpuIdx = 999;
    }
}
/* *************************************************************** */
Compute* Platform::CreateCompute(Content& con) const {
    return computeFactory->Produce(con);
}
/* *************************************************************** */
ContentCreator* Platform::CreateContentCreator(const ContentType conType) const {
    return contentCreatorFactory->Produce(conType);
}
/* *************************************************************** */
Kernel* Platform::CreateKernel(const std::string& name, Content *con) const {
    return kernelFactory->Produce(name, con);
}
/* *************************************************************** */
MeasureCreator* Platform::CreateMeasureCreator() const {
    // The OpenCL backend only implements the reg_aladin kernels and leaves the measure factory
    // unset; the non-rigid registrations that need one must stop with a diagnosis, not a null call
    if (!measureCreatorFactory)
        NR_FATAL_ERROR("The " + platformName + " platform does not provide similarity measures - only reg_aladin is supported on it");
    return measureCreatorFactory->Produce();
}
/* *************************************************************** */
template<typename Type>
Optimiser<Type>* Platform::CreateOptimiser(F3dContent& con,
                                           InterfaceOptimiser& opt,
                                           size_t maxIterationNumber,
                                           bool useConjGradient,
                                           bool optimiseX,
                                           bool optimiseY,
                                           bool optimiseZ,
                                           F3dContent *conBw) const {
    Optimiser<Type> *optimiser;
    nifti_image *controlPointGrid = con.F3dContent::GetControlPointGrid();
    nifti_image *controlPointGridBw = conBw ? static_cast<nifti_image*>(conBw->F3dContent::GetControlPointGrid()) : nullptr;
    Type *controlPointGridData, *transformationGradientData;
    Type *controlPointGridDataBw = nullptr, *transformationGradientDataBw = nullptr;

    if (platformType == PlatformType::Cpu) {
        optimiser = useConjGradient ? new ConjugateGradient<Type>() : new Optimiser<Type>();
        controlPointGridData = static_cast<Type*>(controlPointGrid->data);
        transformationGradientData = static_cast<Type*>(con.GetTransformationGradient()->data);
        if (conBw) {
            controlPointGridDataBw = static_cast<Type*>(controlPointGridBw->data);
            transformationGradientDataBw = static_cast<Type*>(conBw->GetTransformationGradient()->data);
        }
    }

    optimiser->Initialise(controlPointGrid->nvox,
                          controlPointGrid->nz > 1 ? 3 : 2,
                          optimiseX,
                          optimiseY,
                          optimiseZ,
                          maxIterationNumber,
                          0,
                          &opt,
                          controlPointGridData,
                          transformationGradientData,
                          controlPointGridBw ? controlPointGridBw->nvox : 0,
                          controlPointGridDataBw,
                          transformationGradientDataBw);

    return optimiser;
}
template Optimiser<float>* Platform::CreateOptimiser(F3dContent&, InterfaceOptimiser&, size_t, bool, bool, bool, bool, F3dContent*) const;
template Optimiser<double>* Platform::CreateOptimiser(F3dContent&, InterfaceOptimiser&, size_t, bool, bool, bool, bool, F3dContent*) const;
/* *************************************************************** */
