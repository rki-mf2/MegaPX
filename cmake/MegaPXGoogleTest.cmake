include(GoogleTest)
# A LibTorch distribution using the old libstdc++ ABI also needs GoogleTest
# compiled with that ABI for assertions containing std::string.
if(NOT TARGET GTest::gtest_main AND NOT TORCH_CXX_FLAGS MATCHES "_GLIBCXX_USE_CXX11_ABI=0")
  find_package(GTest 1.11 CONFIG QUIET)
endif()
if(NOT TARGET GTest::gtest_main)
  include(FetchContent)
  set(INSTALL_GTEST OFF CACHE BOOL "")
  set(BUILD_GMOCK OFF CACHE BOOL "")
  FetchContent_Declare(googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG b514bdc898e2951020cbdca1304b75f5950d1f59) # v1.15.2
  FetchContent_MakeAvailable(googletest)
  if(TORCH_CXX_FLAGS MATCHES "_GLIBCXX_USE_CXX11_ABI=0")
    target_compile_definitions(gtest PUBLIC _GLIBCXX_USE_CXX11_ABI=0)
  endif()
endif()
