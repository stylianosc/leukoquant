#-----------------------------------------------------------------------------
# [leukoquant] libdeflate, unchanged sources (see README.leukoquant). It picks the instructions at run time, so one binary
# suits every node.
SET(NAME reg_deflate)

# As in libdeflate's own CMakeLists.txt: gcc may know instructions that an older assembler (binutils) does not, and the
# sources can only test the version of gcc.
IF(UNIX AND CMAKE_C_COMPILER_ID STREQUAL "GNU")
  EXECUTE_PROCESS(COMMAND ${CMAKE_C_COMPILER} -dumpmachine OUTPUT_VARIABLE DEFLATE_MACHINE)
  MACRO(DEFLATE_CHECK_ASSEMBLER FEATURE CODE)
    EXECUTE_PROCESS(COMMAND echo "${CODE}" COMMAND ${CMAKE_C_COMPILER} -c -x assembler -o /dev/null -
                    RESULT_VARIABLE DEFLATE_RESULT ERROR_QUIET)
    IF(NOT "${DEFLATE_RESULT}" STREQUAL "0")
      ADD_DEFINITIONS(-DLIBDEFLATE_ASSEMBLER_DOES_NOT_SUPPORT_${FEATURE})
      MESSAGE(STATUS "libdeflate: the assembler does not support ${FEATURE}, built without it")
    ENDIF()
  ENDMACRO()
  IF("${DEFLATE_MACHINE}" MATCHES "^(x86_64|i[3-6]86)")
    DEFLATE_CHECK_ASSEMBLER(AVX512VNNI "vpdpbusd %zmm0, %zmm0, %zmm0")
    DEFLATE_CHECK_ASSEMBLER(VPCLMULQDQ "vpclmulqdq $0, %zmm0, %zmm0, %zmm0")
    DEFLATE_CHECK_ASSEMBLER(AVX_VNNI "{vex} vpdpbusd %ymm0, %ymm0, %ymm0")
  ELSEIF("${DEFLATE_MACHINE}" MATCHES "^aarch64")
    DEFLATE_CHECK_ASSEMBLER(DOTPROD ".arch armv8.2-a+dotprod\nudot v0.4s, v0.16b, v0.16b")
    DEFLATE_CHECK_ASSEMBLER(SHA3 ".arch armv8.2-a+sha3\neor3 v0.16b, v0.16b, v0.16b, v0.16b")
  ENDIF()
ENDIF()

ADD_LIBRARY(${NAME} STATIC lib/utils.c lib/crc32.c lib/deflate_compress.c lib/deflate_decompress.c
            lib/gzip_compress.c lib/gzip_decompress.c lib/x86/cpu_features.c lib/arm/cpu_features.c)
SET_TARGET_PROPERTIES(${NAME} PROPERTIES POSITION_INDEPENDENT_CODE ON)
INSTALL(TARGETS ${NAME}
    LIBRARY DESTINATION lib COMPONENT Development
    ARCHIVE DESTINATION lib COMPONENT Development
)
#-----------------------------------------------------------------------------
