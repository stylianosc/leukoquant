# Unit and kernel tests (cmake -DBUILD_GIF_TESTS=ON). Each one is a program that returns non-zero on failure.
foreach(test test_profile test_readahead)
  add_executable(${test} ${test}.cpp)
  target_link_libraries(${test} pthread)
  install(TARGETS ${test} RUNTIME DESTINATION bin)
endforeach()

foreach(test test_labels test_cpureg test_halved test_em test_gzread test_affinefile test_f3d)
  add_executable(${test} ${test}.cpp)
  target_link_libraries(${test} _seg_GIF)
  install(TARGETS ${test} RUNTIME DESTINATION bin)
endforeach()
