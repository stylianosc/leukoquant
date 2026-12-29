#pragma once

#include "F3dContent.h"
#include "ComputeFactory.h"
#include "ContentCreatorFactory.h"
#include "KernelFactory.h"
#include "MeasureCreatorFactory.hpp"
#include "Optimiser.hpp"

enum class PlatformType { Cpu, Cuda, OpenCl };
constexpr PlatformType PlatformTypes[] = {
    PlatformType::Cpu,
};

class Platform {
public:
    Platform() = delete;
    Platform(const Platform&) = delete;
    Platform(const PlatformType platformTypeIn);
    ~Platform();

    Platform& operator=(const Platform&) = delete;

    std::string GetName() const;
    PlatformType GetPlatformType() const;
    void SetGpuIdx(unsigned gpuIdxIn);

    Compute* CreateCompute(Content& con) const;
    ContentCreator* CreateContentCreator(const ContentType conType = ContentType::Base) const;
    Kernel* CreateKernel(const std::string& name, Content *con) const;
    MeasureCreator* CreateMeasureCreator() const;
    template<typename Type>
    Optimiser<Type>* CreateOptimiser(F3dContent& con,
                                     InterfaceOptimiser& opt,
                                     size_t maxIterationNumber,
                                     bool useConjGradient,
                                     bool optimiseX,
                                     bool optimiseY,
                                     bool optimiseZ,
                                     F3dContent *conBw = nullptr) const;

    static constexpr bool IsCudaEnabled() {
        return false;
    }
    static constexpr bool IsOpenClEnabled() {
        return false;
    }

private:
    ComputeFactory *computeFactory = nullptr;
    ContentCreatorFactory *contentCreatorFactory = nullptr;
    KernelFactory *kernelFactory = nullptr;
    MeasureCreatorFactory *measureCreatorFactory = nullptr;
    std::string platformName;
    PlatformType platformType;
    unsigned gpuIdx = 0;
};
