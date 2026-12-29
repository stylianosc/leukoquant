#-----------------------------------------------------------------------------

    SET(NAME _seg_tools)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp _seg_matrix.h)
    TARGET_LINK_LIBRARIES(${NAME} _seg_FMM _seg_Topo _seg_nifti _seg_BiasCorrection)
    INSTALL(TARGETS ${NAME}
        RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
        LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
        ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)
    INSTALL(FILES _seg_common.h DESTINATION include)
    INSTALL(FILES _seg_matrix.h DESTINATION include)

    SET(NAME _seg_MRF)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp _seg_common.h )
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _seg_BiasCorrection)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _seg_FMM)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _seg_LoAd)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp)
    TARGET_LINK_LIBRARIES(${NAME} _seg_nifti _seg_tools _seg_FMM _seg_Topo _seg_MRF)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _seg_EM)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp)
    TARGET_LINK_LIBRARIES(${NAME} _seg_nifti _seg_tools _seg_FMM _seg_Topo _seg_MRF)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _seg_LabFusion)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp _seg_tools)
    TARGET_LINK_LIBRARIES(${NAME} _seg_nifti _seg_tools _seg_FMM _seg_Topo)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _seg_Topo)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
   INSTALL(FILES ${NAME}.h DESTINATION include)

#    SET(NAME _TreeEM)
#    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp _SVDCov.h _EigenvaluesCov.h)
#    TARGET_LINK_LIBRARIES(${NAME} _seg_nifti)
#    INSTALL(TARGETS ${NAME}
#            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
#            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
#            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
#    )
#    INSTALL(FILES ${NAME}.h DESTINATION include)
#    INSTALL(FILES _seg_matrix.h DESTINATION include)
#    INSTALL(FILES _SVDCov.h DESTINATION include)
#    INSTALL(FILES _EigenvalueCov.h DESTINATION include)

    SET(NAME _TreeEM_new)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp _SVDCov.h _EigenvaluesCov.h)
    TARGET_LINK_LIBRARIES(${NAME} _seg_nifti _seg_tools)
    # [leukoquant] OpenMP for the EM hot loops only. It is applied to this one file,
    # not globally (USE_OPENMP), because older NiftySeg files carry untested pragmas,
    # some with per-thread float sums that would make results depend on thread count.
    IF(BAMOS_USE_OPENMP)
        FIND_PACKAGE(OpenMP REQUIRED)
        TARGET_COMPILE_OPTIONS(${NAME} PRIVATE ${OpenMP_CXX_FLAGS})
        TARGET_LINK_LIBRARIES(${NAME} ${OpenMP_CXX_LIBRARIES})
    ENDIF(BAMOS_USE_OPENMP)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    # The exhaustive tests split the 2^32 inputs over std::thread workers; with glibc < 2.34 that needs libpthread.
    FIND_PACKAGE(Threads REQUIRED)
    # [leukoquant] Exhaustive test (2^32 inputs) of the machine-independent logf against the C library's.
    ADD_EXECUTABLE(test_bamos_logf test_bamos_logf.cpp _bamos_logf.h _bamos_float_bits.h)
    TARGET_COMPILE_OPTIONS(test_bamos_logf PRIVATE -ffp-contract=off)
    TARGET_LINK_LIBRARIES(test_bamos_logf Threads::Threads)

    # [leukoquant] Exhaustive test (2^32 inputs) of the expf and logf for CPUs without FMA against the fused ones, built with
    # the flags of the program (GCC's default fp-contract): the split versions must hold with those.
    ADD_EXECUTABLE(test_bamos_no_fma test_bamos_no_fma.cpp _bamos_expf.h _bamos_logf.h _bamos_float_bits.h)
    TARGET_LINK_LIBRARIES(test_bamos_no_fma Threads::Threads)

    # [leukoquant] The MRF neighbour sums (one byte of neighbours per voxel, shared divisors) against the original loop.
    ADD_EXECUTABLE(test_bamos_mrf_distance test_bamos_mrf_distance.cpp _bamos_mrf_distance.h)
    TARGET_COMPILE_OPTIONS(test_bamos_mrf_distance PRIVATE -ffp-contract=off)

    # [leukoquant] The k-means of the uniform split against the original loop, converging and stuck.
    ADD_EXECUTABLE(test_bamos_kmeans test_bamos_kmeans.cpp _bamos_kmeans.h)
    TARGET_COMPILE_OPTIONS(test_bamos_kmeans PRIVATE -ffp-contract=off)

    # [leukoquant] Test that the per-component voxel lists give the results of the full-volume scans they replace.
    ADD_EXECUTABLE(test_bamos_label_index test_bamos_label_index.cpp _bamos_label_index.h)

    # [leukoquant] Test that the component labelling / ordering of the juxtacortical correction (_bamos_juxta.h)
    # gives the labels of the original recursive code, quirks included, and reports the case it does not cover.
    ADD_EXECUTABLE(test_bamos_juxta test_bamos_juxta.cpp _bamos_juxta.h _bamos_label_index.h)

    # [leukoquant] Exhaustive test (2^32 inputs) of the machine-independent expf against the C library's.
    ADD_EXECUTABLE(test_bamos_expf test_bamos_expf.cpp _bamos_expf.h)

    # [leukoquant] AVX2 CPU loops vs their scalar references, bit for bit. Built with the same flags as the program
    # (GCC's default fp-contract), so that a fusion the compiler adds to a SIMD loop would show up as a mismatch.
    ADD_EXECUTABLE(test_bamos_simd test_bamos_simd.cpp _bamos_simd.h _bamos_expf.h _bamos_logf.h _bamos_float_bits.h)

    # [leukoquant] The voxel loops of an EM iteration (_bamos_em_loops.h) vs the loops they replace, bit for bit (flags as above).
    ADD_EXECUTABLE(test_bamos_em_loops test_bamos_em_loops.cpp _bamos_em_loops.h _bamos_simd.h _bamos_expf.h _bamos_logf.h)

    # [leukoquant] The blur axis passes (_bamos_blur.h) against the line-by-line version they replace, bit for bit,
    # built with the flags of the program (see above).
    ADD_EXECUTABLE(test_bamos_blur test_bamos_blur.cpp _bamos_blur.h)

    # [leukoquant] The fused loops of the prior adaptation and normalisation (_bamos_priors.h, and the blur that works in
    # the caller's buffers) against the code they replace, bit for bit, built with the flags of the program.
    ADD_EXECUTABLE(test_bamos_priors test_bamos_priors.cpp _bamos_priors.h _bamos_blur.h)

    SET(NAME _Seg_InitAndRun)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp )
    TARGET_LINK_LIBRARIES(${NAME} _seg_nifti _seg_tools _TreeEM_new _DirichletPriors)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _DirichletPriors)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp )
    TARGET_LINK_LIBRARIES(${NAME} _TreeEM_new)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)

    SET(NAME _Seg_Analysis)
    ADD_LIBRARY(${NAME} ${LIBRARY_TYPE} ${NAME}.h ${NAME}.cpp )
    TARGET_LINK_LIBRARIES(${NAME} _seg_tools _seg_nifti _TreeEM_new _Seg_InitAndRun)
    # [leukoquant] The lesion-local computation of the outlier statistics (_bamos_lesion_local.h) against the original
    # full-volume functions of the library, bit for bit.
    ADD_EXECUTABLE(test_bamos_lesion_local test_bamos_lesion_local.cpp _bamos_lesion_local.h _bamos_label_index.h)
    TARGET_LINK_LIBRARIES(test_bamos_lesion_local _Seg_Analysis)
    # [leukoquant] The connected-component steps (_bamos_components.h) against verbatim copies of the originals.
    ADD_EXECUTABLE(test_bamos_components test_bamos_components.cpp _bamos_components.h _bamos_label_index.h)
    TARGET_LINK_LIBRARIES(test_bamos_components _Seg_Analysis)
    # [leukoquant] Fast marching and borders (_bamos_distance.h) against verbatim copies of the originals.
    ADD_EXECUTABLE(test_bamos_distance test_bamos_distance.cpp _bamos_distance.h)
    TARGET_LINK_LIBRARIES(test_bamos_distance _Seg_Analysis)
    INSTALL(TARGETS ${NAME}
            RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
            LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
            ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
    )
    INSTALL(FILES ${NAME}.h DESTINATION include)


    INSTALL(FILES _seg_matrix.h DESTINATION include)
    INSTALL(FILES _SVDCov.h DESTINATION include)
    INSTALL(FILES _EigenvaluesCov.h DESTINATION include)



