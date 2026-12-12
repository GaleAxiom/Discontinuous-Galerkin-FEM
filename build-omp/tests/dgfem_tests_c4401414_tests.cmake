add_test([=[ConfigTest.InstanceReturnsTheSameObjectEveryCall]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConfigTest.InstanceReturnsTheSameObjectEveryCall]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConfigTest.InstanceReturnsTheSameObjectEveryCall]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/config/config_test.cpp:18]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConfigTest.MutationThroughOneReferenceIsVisibleThroughAnother]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConfigTest.MutationThroughOneReferenceIsVisibleThroughAnother]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConfigTest.MutationThroughOneReferenceIsVisibleThroughAnother]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/config/config_test.cpp:24]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConfigTest.UseTrianglesMutationThroughOneReferenceIsVisibleThroughAnother]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConfigTest.UseTrianglesMutationThroughOneReferenceIsVisibleThroughAnother]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConfigTest.UseTrianglesMutationThroughOneReferenceIsVisibleThroughAnother]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/config/config_test.cpp:36]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.ThrowsErrorForHighOrder]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.ThrowsErrorForHighOrder]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.ThrowsErrorForHighOrder]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:13]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.CorrectBasisCount]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.CorrectBasisCount]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.CorrectBasisCount]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:18]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.EvaluateAtOrigin]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.EvaluateAtOrigin]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.EvaluateAtOrigin]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:27]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.EvaluateGradientAtOrigin]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.EvaluateGradientAtOrigin]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.EvaluateGradientAtOrigin]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:54]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.EvaluateAtCorners]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.EvaluateAtCorners]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.EvaluateAtCorners]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:86]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.OrthogonalityVerification]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.OrthogonalityVerification]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.OrthogonalityVerification]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:110]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.NumericalGradientVerification]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.NumericalGradientVerification]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.NumericalGradientVerification]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:163]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LegendreBasisTest.GradientAtDomainEdgesMatchesExactEndpointDerivatives]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LegendreBasisTest.GradientAtDomainEdgesMatchesExactEndpointDerivatives]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LegendreBasisTest.GradientAtDomainEdgesMatchesExactEndpointDerivatives]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/legendre_test.cpp:193]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[OrthogonalBasisTest.ConstructorAndGetters]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=OrthogonalBasisTest.ConstructorAndGetters]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[OrthogonalBasisTest.ConstructorAndGetters]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/orthogonal_test.cpp:25]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[OrthogonalBasisTest.EvaluateCalled]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=OrthogonalBasisTest.EvaluateCalled]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[OrthogonalBasisTest.EvaluateCalled]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/orthogonal_test.cpp:35]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[OrthogonalBasisTest.EvaluateGradientCalled]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=OrthogonalBasisTest.EvaluateGradientCalled]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[OrthogonalBasisTest.EvaluateGradientCalled]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/orthogonal_test.cpp:45]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.ThrowsErrorForInvalidOrder]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.ThrowsErrorForInvalidOrder]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.ThrowsErrorForInvalidOrder]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:13]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.ValidOrdersDoNotThrow]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.ValidOrdersDoNotThrow]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.ValidOrdersDoNotThrow]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:20]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.CorrectBasisCount]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.CorrectBasisCount]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.CorrectBasisCount]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:26]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.EvaluateAtVertex]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.EvaluateAtVertex]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.EvaluateAtVertex]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:34]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.EvaluateGradientAtOrigin]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.EvaluateGradientAtOrigin]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.EvaluateGradientAtOrigin]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:62]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.SingularityHandling]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.SingularityHandling]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.SingularityHandling]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:90]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.NormalizationFactors]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.NormalizationFactors]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.NormalizationFactors]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:106]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.OrthonormalityVerification]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.OrthonormalityVerification]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.OrthonormalityVerification]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:133]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.PolynomialCompleteness]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.PolynomialCompleteness]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.PolynomialCompleteness]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:184]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DubinerBasisTest.NumericalGradientVerification]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DubinerBasisTest.NumericalGradientVerification]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DubinerBasisTest.NumericalGradientVerification]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/dubiner_test.cpp:225]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.ThrowsErrorForInvalidOrder]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.ThrowsErrorForInvalidOrder]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.ThrowsErrorForInvalidOrder]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:12]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.ValidOrdersDoNotThrow]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.ValidOrdersDoNotThrow]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.ValidOrdersDoNotThrow]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:20]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.CorrectBasisCount]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.CorrectBasisCount]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.CorrectBasisCount]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:26]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.EvaluateAtPoint]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.EvaluateAtPoint]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.EvaluateAtPoint]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:34]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.EvaluateGradientAtOrigin]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.EvaluateGradientAtOrigin]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.EvaluateGradientAtOrigin]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:52]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.EvaluateGradientAtPoint]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.EvaluateGradientAtPoint]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.EvaluateGradientAtPoint]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:80]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.PolynomialCompleteness]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.PolynomialCompleteness]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.PolynomialCompleteness]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:104]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.HighOrderEvaluation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.HighOrderEvaluation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.HighOrderEvaluation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:134]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MonomialBasisTriangleTest.NumericalGradientVerification]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MonomialBasisTriangleTest.NumericalGradientVerification]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MonomialBasisTriangleTest.NumericalGradientVerification]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/basis/monomial_test.cpp:158]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.TriangleShapeFunctions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.TriangleShapeFunctions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.TriangleShapeFunctions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:21]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.QuadShapeFunctions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.QuadShapeFunctions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.QuadShapeFunctions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:40]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.TriangleShapeFunctionDerivatives]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.TriangleShapeFunctionDerivatives]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.TriangleShapeFunctionDerivatives]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:59]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.QuadShapeFunctionDerivatives]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.QuadShapeFunctionDerivatives]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.QuadShapeFunctionDerivatives]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:82]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.ComputeMapping]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.ComputeMapping]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.ComputeMapping]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:105]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.SingularJacobian]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.SingularJacobian]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.SingularJacobian]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:136]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.AffineMappingTriangle]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.AffineMappingTriangle]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.AffineMappingTriangle]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:153]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.BilinearQuadMapping]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.BilinearQuadMapping]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.BilinearQuadMapping]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:186]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.InverseMappingTriangle]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.InverseMappingTriangle]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.InverseMappingTriangle]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:215]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.InverseMappingQuad]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.InverseMappingQuad]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.InverseMappingQuad]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:244]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.InverseMappingOutside]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.InverseMappingOutside]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.InverseMappingOutside]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:270]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.JacobianConsistency]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.JacobianConsistency]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.JacobianConsistency]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:293]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GeometricMappingTest.MapToPhysical]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GeometricMappingTest.MapToPhysical]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GeometricMappingTest.MapToPhysical]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/mapping_test.cpp:321]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceTriangleTest.VertexCount]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceTriangleTest.VertexCount]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceTriangleTest.VertexCount]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:25]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceTriangleTest.VertexLocations]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceTriangleTest.VertexLocations]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceTriangleTest.VertexLocations]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:32]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceTriangleTest.ContainsPoint]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceTriangleTest.ContainsPoint]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceTriangleTest.ContainsPoint]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:45]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceTriangleTest.EdgeVertices]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceTriangleTest.EdgeVertices]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceTriangleTest.EdgeVertices]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:60]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceTriangleTest.ShapeFunctions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceTriangleTest.ShapeFunctions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceTriangleTest.ShapeFunctions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:78]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceTriangleTest.ShapeFunctionGradients]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceTriangleTest.ShapeFunctionGradients]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceTriangleTest.ShapeFunctionGradients]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:115]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceTriangleTest.ProjectToBounds]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceTriangleTest.ProjectToBounds]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceTriangleTest.ProjectToBounds]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:141]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceQuadTest.VertexCount]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceQuadTest.VertexCount]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceQuadTest.VertexCount]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:168]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceQuadTest.VertexLocations]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceQuadTest.VertexLocations]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceQuadTest.VertexLocations]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:175]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceQuadTest.ContainsPoint]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceQuadTest.ContainsPoint]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceQuadTest.ContainsPoint]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:190]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceQuadTest.EdgeVertices]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceQuadTest.EdgeVertices]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceQuadTest.EdgeVertices]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:205]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceQuadTest.ShapeFunctions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceQuadTest.ShapeFunctions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceQuadTest.ShapeFunctions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:227]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceQuadTest.ShapeFunctionGradients]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceQuadTest.ShapeFunctionGradients]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceQuadTest.ShapeFunctionGradients]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:270]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceQuadTest.ProjectToBounds]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceQuadTest.ProjectToBounds]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceQuadTest.ProjectToBounds]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:299]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ReferenceElementTest.PolymorphicShapeFunctions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ReferenceElementTest.PolymorphicShapeFunctions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ReferenceElementTest.PolymorphicShapeFunctions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/elements_test.cpp:328]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadElementTest.ReferenceVertices]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadElementTest.ReferenceVertices]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadElementTest.ReferenceVertices]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:59]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadElementTest.EdgeVertices]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadElementTest.EdgeVertices]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadElementTest.EdgeVertices]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:76]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadElementTest.ContainsPoint]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadElementTest.ContainsPoint]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadElementTest.ContainsPoint]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:94]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadElementTest.BilinearMapping]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadElementTest.BilinearMapping]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadElementTest.BilinearMapping]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:104]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadElementTest.MappingAtCorners]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadElementTest.MappingAtCorners]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadElementTest.MappingAtCorners]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:130]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadLegendreBasisTest.NumberOfBasisFunctions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadLegendreBasisTest.NumberOfBasisFunctions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadLegendreBasisTest.NumberOfBasisFunctions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:162]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadLegendreBasisTest.EvaluateAtCenter]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadLegendreBasisTest.EvaluateAtCenter]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadLegendreBasisTest.EvaluateAtCenter]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:167]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadLegendreBasisTest.GradientAtCenter]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadLegendreBasisTest.GradientAtCenter]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadLegendreBasisTest.GradientAtCenter]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:186]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadDGSpaceTest.Initialization]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadDGSpaceTest.Initialization]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadDGSpaceTest.Initialization]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:216]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadDGSpaceTest.FaceQuadratureMapping]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadDGSpaceTest.FaceQuadratureMapping]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadDGSpaceTest.FaceQuadratureMapping]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:222]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadDGSpaceTest.FaceNormals]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadDGSpaceTest.FaceNormals]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadDGSpaceTest.FaceNormals]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:243]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadVolumeIntegralTest.StiffnessMatrix]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadVolumeIntegralTest.StiffnessMatrix]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadVolumeIntegralTest.StiffnessMatrix]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:283]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadConvergenceTest.PolynomialSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadConvergenceTest.PolynomialSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadConvergenceTest.PolynomialSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/quad_test.cpp:324]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.TriangleFaceIntegralConstant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.TriangleFaceIntegralConstant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.TriangleFaceIntegralConstant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:44]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.TriangleFaceIntegralLinear]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.TriangleFaceIntegralLinear]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.TriangleFaceIntegralLinear]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:63]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.TriangleFaceIntegralQuadratic]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.TriangleFaceIntegralQuadratic]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.TriangleFaceIntegralQuadratic]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:86]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.QuadFaceIntegralConstant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.QuadFaceIntegralConstant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.QuadFaceIntegralConstant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:104]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.QuadFaceIntegralLinear]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.QuadFaceIntegralLinear]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.QuadFaceIntegralLinear]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:117]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.QuadFaceIntegralQuadratic]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.QuadFaceIntegralQuadratic]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.QuadFaceIntegralQuadratic]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:139]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.BasisFunctionFaceIntegral]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.BasisFunctionFaceIntegral]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.BasisFunctionFaceIntegral]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:161]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.NormalDerivativeIntegral]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.NormalDerivativeIntegral]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.NormalDerivativeIntegral]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:191]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.PhysicalFaceIntegral]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.PhysicalFaceIntegral]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.PhysicalFaceIntegral]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:206]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.HighOrderQuadratureAccuracy]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.HighOrderQuadratureAccuracy]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.HighOrderQuadratureAccuracy]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:226]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.FaceOrientationConsistency]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.FaceOrientationConsistency]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.FaceOrientationConsistency]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:270]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FaceIntegralTest.JacobianCorrectness]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FaceIntegralTest.JacobianCorrectness]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FaceIntegralTest.JacobianCorrectness]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reference/face_integral_test.cpp:288]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.GaussLegendre1D]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.GaussLegendre1D]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.GaussLegendre1D]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:73]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.GaussLegendreQuad]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.GaussLegendreQuad]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.GaussLegendreQuad]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:91]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.DunavantTriangleOrder1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.DunavantTriangleOrder1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.DunavantTriangleOrder1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:113]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.DunavantTriangleHighOrder]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.DunavantTriangleHighOrder]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.DunavantTriangleHighOrder]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:129]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.TensorProductTriangle]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.TensorProductTriangle]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.TensorProductTriangle]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:151]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.IntegrationAccuracy]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.IntegrationAccuracy]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.IntegrationAccuracy]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:169]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.WeightPositivity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.WeightPositivity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.WeightPositivity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:217]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.DegreeOfPrecision]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.DegreeOfPrecision]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.DegreeOfPrecision]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:264]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.GaussLegendreSymmetry]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.GaussLegendreSymmetry]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.GaussLegendreSymmetry]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:313]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.QuadratureConvergence]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.QuadratureConvergence]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.QuadratureConvergence]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:330]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.TrianglePointsInDomain]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.TrianglePointsInDomain]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.TrianglePointsInDomain]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:363]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.QuadPointsInDomain]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.QuadPointsInDomain]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.QuadPointsInDomain]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:382]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.ConstantFunctionIntegration]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.ConstantFunctionIntegration]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.ConstantFunctionIntegration]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:400]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.LinearFunctionIntegration]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.LinearFunctionIntegration]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.LinearFunctionIntegration]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:426]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.QuadraticFunctionIntegration]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.QuadraticFunctionIntegration]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.QuadraticFunctionIntegration]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:469]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.GaussLegendreExactForEveryPointCountUpTo24]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.GaussLegendreExactForEveryPointCountUpTo24]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.GaussLegendreExactForEveryPointCountUpTo24]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:515]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.DunavantTriangleExactToRequestedOrderForAllTabulatedOrders]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.DunavantTriangleExactToRequestedOrderForAllTabulatedOrders]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.DunavantTriangleExactToRequestedOrderForAllTabulatedOrders]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:532]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.DGSpaceTriangleRulesExactForEverySupportedOrder]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.DGSpaceTriangleRulesExactForEverySupportedOrder]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.DGSpaceTriangleRulesExactForEverySupportedOrder]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:540]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.DGSpaceQuadRulesExactForEverySupportedOrder]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.DGSpaceQuadRulesExactForEverySupportedOrder]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.DGSpaceQuadRulesExactForEverySupportedOrder]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:557]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[QuadratureFactoryTest.TriangleMassMatrixIsExactAtP5]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=QuadratureFactoryTest.TriangleMassMatrixIsExactAtP5]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[QuadratureFactoryTest.TriangleMassMatrixIsExactAtP5]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/quadrature/factory_test.cpp:579]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshBoundaryConditionTest.SetAndGetRoundTripsToBoundaryFace]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshBoundaryConditionTest.SetAndGetRoundTripsToBoundaryFace]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshBoundaryConditionTest.SetAndGetRoundTripsToBoundaryFace]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:34]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshBoundaryConditionTest.SetThrowsOnUnknownTag]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshBoundaryConditionTest.SetThrowsOnUnknownTag]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshBoundaryConditionTest.SetThrowsOnUnknownTag]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:45]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshBoundaryConditionTest.GetReturnsNullForInteriorFace]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshBoundaryConditionTest.GetReturnsNullForInteriorFace]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshBoundaryConditionTest.GetReturnsNullForInteriorFace]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:51]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshBoundaryConditionTest.GetReflectsConditionSetByCreateTestMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshBoundaryConditionTest.GetReflectsConditionSetByCreateTestMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshBoundaryConditionTest.GetReflectsConditionSetByCreateTestMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:59]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshBoundaryConditionEulerTest.SetAndGetByTagNameRoundTrips]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshBoundaryConditionEulerTest.SetAndGetByTagNameRoundTrips]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshBoundaryConditionEulerTest.SetAndGetByTagNameRoundTrips]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:71]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshBoundaryConditionEulerTest.GetByTagNameReturnsNullForUnknownTag]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshBoundaryConditionEulerTest.GetByTagNameReturnsNullForUnknownTag]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshBoundaryConditionEulerTest.GetByTagNameReturnsNullForUnknownTag]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:83]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshBoundaryConditionEulerTest.GetByElementFaceMatchesGetByTagName]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshBoundaryConditionEulerTest.GetByElementFaceMatchesGetByTagName]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshBoundaryConditionEulerTest.GetByElementFaceMatchesGetByTagName]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshFaceBoundaryTagTest.ReturnsTagNameForEachBoundaryFace]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshFaceBoundaryTagTest.ReturnsTagNameForEachBoundaryFace]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshFaceBoundaryTagTest.ReturnsTagNameForEachBoundaryFace]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:101]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshFaceBoundaryTagTest.ReturnsEmptyStringForInteriorFace]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshFaceBoundaryTagTest.ReturnsEmptyStringForInteriorFace]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshFaceBoundaryTagTest.ReturnsEmptyStringForInteriorFace]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:109]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshNeighborConnectivityTest.SharedDiagonalFaceIsMutuallyConsistent]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshNeighborConnectivityTest.SharedDiagonalFaceIsMutuallyConsistent]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshNeighborConnectivityTest.SharedDiagonalFaceIsMutuallyConsistent]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:115]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshNeighborConnectivityTest.GetElementNeighborsThrowsOnOutOfRangeElement]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshNeighborConnectivityTest.GetElementNeighborsThrowsOnOutOfRangeElement]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshNeighborConnectivityTest.GetElementNeighborsThrowsOnOutOfRangeElement]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:138]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshPrecomputedFaceConnectivityTest.InteriorFaceMatchesSharedDiagonal]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshPrecomputedFaceConnectivityTest.InteriorFaceMatchesSharedDiagonal]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshPrecomputedFaceConnectivityTest.InteriorFaceMatchesSharedDiagonal]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:144]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGMeshPrecomputedFaceConnectivityTest.BoundaryFacesCoverAllFourTagsExactlyOnce]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGMeshPrecomputedFaceConnectivityTest.BoundaryFacesCoverAllFourTagsExactlyOnce]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGMeshPrecomputedFaceConnectivityTest.BoundaryFacesCoverAllFourTagsExactlyOnce]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/mesh_test.cpp:160]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceConstructionTest.ThrowsOnUnknownElementType]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceConstructionTest.ThrowsOnUnknownElementType]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceConstructionTest.ThrowsOnUnknownElementType]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:39]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceConstructionTest.ThrowsOnOrderOutOfRange]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceConstructionTest.ThrowsOnOrderOutOfRange]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceConstructionTest.ThrowsOnOrderOutOfRange]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:43]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceComputeElementDataTest.JacobianDeterminantIsConstantForUnitSquareQuad]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceComputeElementDataTest.JacobianDeterminantIsConstantForUnitSquareQuad]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceComputeElementDataTest.JacobianDeterminantIsConstantForUnitSquareQuad]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:48]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceComputeElementDataTest.VolumeBasisValuesMatchRawLegendreTensorProduct]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceComputeElementDataTest.VolumeBasisValuesMatchRawLegendreTensorProduct]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceComputeElementDataTest.VolumeBasisValuesMatchRawLegendreTensorProduct]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:62]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceComputeFaceDataTest.OutwardNormalsAndGeometryForUnitSquareQuad]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceComputeFaceDataTest.OutwardNormalsAndGeometryForUnitSquareQuad]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceComputeFaceDataTest.OutwardNormalsAndGeometryForUnitSquareQuad]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:79]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceComputeFacePermutationTest.ReversedForGeometricallyAdjacentQuads]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceComputeFacePermutationTest.ReversedForGeometricallyAdjacentQuads]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceComputeFacePermutationTest.ReversedForGeometricallyAdjacentQuads]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:103]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceComputeFacePermutationTest.IdentityForSameOrientationEdges]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceComputeFacePermutationTest.IdentityForSameOrientationEdges]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceComputeFacePermutationTest.IdentityForSameOrientationEdges]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:120]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceMapFaceQuadPointTest.QuadFacesMatchKnownReferenceEdgeParametrization]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceMapFaceQuadPointTest.QuadFacesMatchKnownReferenceEdgeParametrization]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceMapFaceQuadPointTest.QuadFacesMatchKnownReferenceEdgeParametrization]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:135]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceMapFaceQuadPointTest.QuadThrowsOnInvalidFaceId]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceMapFaceQuadPointTest.QuadThrowsOnInvalidFaceId]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceMapFaceQuadPointTest.QuadThrowsOnInvalidFaceId]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:155]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceMapFaceQuadPointTest.TriangleFacesMatchKnownReferenceEdgeParametrization]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceMapFaceQuadPointTest.TriangleFacesMatchKnownReferenceEdgeParametrization]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceMapFaceQuadPointTest.TriangleFacesMatchKnownReferenceEdgeParametrization]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:161]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSpaceMapFaceQuadPointTest.TriangleThrowsOnInvalidFaceId]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSpaceMapFaceQuadPointTest.TriangleThrowsOnInvalidFaceId]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSpaceMapFaceQuadPointTest.TriangleThrowsOnInvalidFaceId]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/space_test.cpp:178]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionElementCoeffsTest.SetAndGetMatrixRoundTrips]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionElementCoeffsTest.SetAndGetMatrixRoundTrips]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionElementCoeffsTest.SetAndGetMatrixRoundTrips]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:11]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionElementCoeffsTest.SetMatrixThrowsOnSizeMismatch]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionElementCoeffsTest.SetMatrixThrowsOnSizeMismatch]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionElementCoeffsTest.SetMatrixThrowsOnSizeMismatch]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:40]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionElementCoeffsTest.MatrixAccessorsThrowOnOutOfRangeElement]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionElementCoeffsTest.MatrixAccessorsThrowOnOutOfRangeElement]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionElementCoeffsTest.MatrixAccessorsThrowOnOutOfRangeElement]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:46]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionElementCoeffsTest.SetAndGetPerVariableRoundTrips]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionElementCoeffsTest.SetAndGetPerVariableRoundTrips]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionElementCoeffsTest.SetAndGetPerVariableRoundTrips]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:55]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionElementCoeffsTest.PerVariableAccessorsThrowOnOutOfRangeVariable]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionElementCoeffsTest.PerVariableAccessorsThrowOnOutOfRangeVariable]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionElementCoeffsTest.PerVariableAccessorsThrowOnOutOfRangeVariable]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:77]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionGlobalCoeffsTest.SetAndGetGlobalVectorRoundTrips]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionGlobalCoeffsTest.SetAndGetGlobalVectorRoundTrips]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionGlobalCoeffsTest.SetAndGetGlobalVectorRoundTrips]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:86]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionGlobalCoeffsTest.SetGlobalThrowsOnSizeMismatch]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionGlobalCoeffsTest.SetGlobalThrowsOnSizeMismatch]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionGlobalCoeffsTest.SetGlobalThrowsOnSizeMismatch]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:108]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionZeroTest.ZeroesPreviouslyNonzeroData]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionZeroTest.ZeroesPreviouslyNonzeroData]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionZeroTest.ZeroesPreviouslyNonzeroData]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:114]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionDofIndicesTest.MatchesDocumentedFlatIndexFormula]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionDofIndicesTest.MatchesDocumentedFlatIndexFormula]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionDofIndicesTest.MatchesDocumentedFlatIndexFormula]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:142]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionDofIndicesTest.DofIndicesAreConsistentWithGlobalCoeffsLayout]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionDofIndicesTest.DofIndicesAreConsistentWithGlobalCoeffsLayout]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionDofIndicesTest.DofIndicesAreConsistentWithGlobalCoeffsLayout]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:159]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionDofIndicesTest.ThrowsOnOutOfRangeElementOrVariable]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionDofIndicesTest.ThrowsOnOutOfRangeElementOrVariable]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionDofIndicesTest.ThrowsOnOutOfRangeElementOrVariable]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:182]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGSolutionGettersTest.ReportConstructorDimensions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGSolutionGettersTest.ReportConstructorDimensions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGSolutionGettersTest.ReportConstructorDimensions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/solution_test.cpp:190]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PeriodicMeshTest.BoundaryFaceListsStayConsistentAfterPairing]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PeriodicMeshTest.BoundaryFaceListsStayConsistentAfterPairing]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PeriodicMeshTest.BoundaryFaceListsStayConsistentAfterPairing]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/periodic_mesh_test.cpp:171]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PeriodicMeshTest.ResidualAssemblerDoesNotVisitPeriodicFacesAsBoundaries]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PeriodicMeshTest.ResidualAssemblerDoesNotVisitPeriodicFacesAsBoundaries]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PeriodicMeshTest.ResidualAssemblerDoesNotVisitPeriodicFacesAsBoundaries]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/periodic_mesh_test.cpp:191]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PeriodicMeshTest.PeriodicAdvectionConservesMassAndConverges]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PeriodicMeshTest.PeriodicAdvectionConservesMassAndConverges]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PeriodicMeshTest.PeriodicAdvectionConservesMassAndConverges]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/core/periodic_mesh_test.cpp:202]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGAssemblerTest.Construction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGAssemblerTest.Construction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGAssemblerTest.Construction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/assembler_test.cpp:78]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGAssemblerTest.AssembleLaplaceSystem]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGAssemblerTest.AssembleLaplaceSystem]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGAssemblerTest.AssembleLaplaceSystem]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/assembler_test.cpp:92]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGAssemblerTest.DistributeSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGAssemblerTest.DistributeSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGAssemblerTest.DistributeSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/assembler_test.cpp:143]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DGAssemblerTest.VariableDofIndicesMatchInterleavedLayout]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DGAssemblerTest.VariableDofIndicesMatchInterleavedLayout]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DGAssemblerTest.VariableDofIndicesMatchInterleavedLayout]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/assembler_test.cpp:169]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AssemblerKokkosKernelTest.NavierStokesResidualCompletesInsideKokkosKernels]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AssemblerKokkosKernelTest.NavierStokesResidualCompletesInsideKokkosKernels]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AssemblerKokkosKernelTest.NavierStokesResidualCompletesInsideKokkosKernels]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/assembler_kokkos_kernel_test.cpp:84]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AssemblerKokkosKernelTest.KernelBodyExceptionPropagatesToCaller]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AssemblerKokkosKernelTest.KernelBodyExceptionPropagatesToCaller]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AssemblerKokkosKernelTest.KernelBodyExceptionPropagatesToCaller]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/assembler_kokkos_kernel_test.cpp:106]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AssemblerKokkosKernelTest.DefaultIntoFallbackThrowsInsideParallelRegionInsteadOfHanging]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AssemblerKokkosKernelTest.DefaultIntoFallbackThrowsInsideParallelRegionInsteadOfHanging]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AssemblerKokkosKernelTest.DefaultIntoFallbackThrowsInsideParallelRegionInsteadOfHanging]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/assembler_kokkos_kernel_test.cpp:144]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.PenaltyParameter]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.PenaltyParameter]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.PenaltyParameter]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:30]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.RejectsNonPositivePenaltyParameter]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.RejectsNonPositivePenaltyParameter]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.RejectsNonPositivePenaltyParameter]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:45]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.VolumeIntegral]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.VolumeIntegral]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.VolumeIntegral]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:50]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.InteriorFaceIntegral]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.InteriorFaceIntegral]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.InteriorFaceIntegral]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:71]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.InteriorFaceIntegralDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.InteriorFaceIntegralDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.InteriorFaceIntegralDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:135]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.CornerElementIndependentBoundaryFaces]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.CornerElementIndependentBoundaryFaces]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.CornerElementIndependentBoundaryFaces]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:326]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.NeumannBoundaryFaceIntegralHasNoMatrixContribution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.NeumannBoundaryFaceIntegralHasNoMatrixContribution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.NeumannBoundaryFaceIntegralHasNoMatrixContribution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:363]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.NeumannBoundaryRhsIntegralIsLinearAndFaceSpecific]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.NeumannBoundaryRhsIntegralIsLinearAndFaceSpecific]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.NeumannBoundaryRhsIntegralIsLinearAndFaceSpecific]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:380]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.RobinBoundaryFaceIntegralScalesLinearlyWithAlpha]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.RobinBoundaryFaceIntegralScalesLinearlyWithAlpha]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.RobinBoundaryFaceIntegralScalesLinearlyWithAlpha]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:412]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceWeakFormulationTest.RobinAndNeumannRhsIntegralsMatchForSameFluxData]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceWeakFormulationTest.RobinAndNeumannRhsIntegralsMatchForSameFluxData]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceWeakFormulationTest.RobinAndNeumannRhsIntegralsMatchForSameFluxData]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:438]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.Construction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.Construction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.Construction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:464]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.MassIntegral]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.MassIntegral]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.MassIntegral]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:472]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.MassIntegralDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.MassIntegralDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.MassIntegralDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:512]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.StiffnessIntegral]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.StiffnessIntegral]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.StiffnessIntegral]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:551]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.StiffnessIntegralDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.StiffnessIntegralDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.StiffnessIntegralDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:585]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.InteriorFaceIntegralUpwind]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.InteriorFaceIntegralUpwind]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.InteriorFaceIntegralUpwind]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:621]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralInflow]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.BoundaryFaceIntegralInflow]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralInflow]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:674]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralInflowDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.BoundaryFaceIntegralInflowDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralInflowDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:710]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflow]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflow]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflow]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:741]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflowDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflowDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflowDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:779]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.MassMatrixAssembly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.MassMatrixAssembly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.MassMatrixAssembly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:815]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.AdvectionOperatorAssembly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.AdvectionOperatorAssembly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.AdvectionOperatorAssembly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:843]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionWeakFormulationTest.ZeroVelocityProperty]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionWeakFormulationTest.ZeroVelocityProperty]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionWeakFormulationTest.ZeroVelocityProperty]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:869]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerWeakFormulationTest.Construction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerWeakFormulationTest.Construction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerWeakFormulationTest.Construction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:893]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerWeakFormulationTest.ConservedPrimitiveConversion]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerWeakFormulationTest.ConservedPrimitiveConversion]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerWeakFormulationTest.ConservedPrimitiveConversion]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:897]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerWeakFormulationTest.RusanovFlux]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerWeakFormulationTest.RusanovFlux]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerWeakFormulationTest.RusanovFlux]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:909]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerWeakFormulationTest.FreestreamPreservationHasZeroTotalElementResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerWeakFormulationTest.FreestreamPreservationHasZeroTotalElementResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerWeakFormulationTest.FreestreamPreservationHasZeroTotalElementResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/weak_form_test.cpp:944]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.Construction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.Construction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.Construction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:37]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.SolveWithoutSource]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.SolveWithoutSource]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.SolveWithoutSource]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:43]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.AllNeumannWithZeroDataGivesTrivialSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.AllNeumannWithZeroDataGivesTrivialSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.AllNeumannWithZeroDataGivesTrivialSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:58]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.NeumannBoundaryRecoversLinearManufacturedSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.NeumannBoundaryRecoversLinearManufacturedSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.NeumannBoundaryRecoversLinearManufacturedSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:82]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.RobinBoundaryRecoversLinearManufacturedSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.RobinBoundaryRecoversLinearManufacturedSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.RobinBoundaryRecoversLinearManufacturedSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:109]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.SolveWithSource]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.SolveWithSource]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.SolveWithSource]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:137]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.ComputeError]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.ComputeError]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.ComputeError]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:157]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.FullSolver]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.FullSolver]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.FullSolver]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:186]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.SystemMatrixTest]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.SystemMatrixTest]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.SystemMatrixTest]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:252]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceDGSolverTest.SystemMatrixTestDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceDGSolverTest.SystemMatrixTestDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceDGSolverTest.SystemMatrixTestDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:314]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionDGSolverTest.WeakFormConstruction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionDGSolverTest.WeakFormConstruction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionDGSolverTest.WeakFormConstruction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:527]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionDGSolverTest.MassMatrixAssembly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionDGSolverTest.MassMatrixAssembly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionDGSolverTest.MassMatrixAssembly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:536]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionDGSolverTest.ElementIntegralComputation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionDGSolverTest.ElementIntegralComputation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionDGSolverTest.ElementIntegralComputation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:561]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionDGSolverTest.SolveRejectsNonPositiveDtOrTFinal]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionDGSolverTest.SolveRejectsNonPositiveDtOrTFinal]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionDGSolverTest.SolveRejectsNonPositiveDtOrTFinal]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:587]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AdvectionDGSolverTest.WeakFormVelocityFields]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AdvectionDGSolverTest.WeakFormVelocityFields]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AdvectionDGSolverTest.WeakFormVelocityFields]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/dg_solver_test.cpp:601]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceRateTest.HConvergenceTrianglesOrder1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceRateTest.HConvergenceTrianglesOrder1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceRateTest.HConvergenceTrianglesOrder1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/convergence_test.cpp:59]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceRateTest.HConvergenceTrianglesOrder2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceRateTest.HConvergenceTrianglesOrder2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceRateTest.HConvergenceTrianglesOrder2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/convergence_test.cpp:137]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceRateTest.HConvergenceQuadsOrder2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceRateTest.HConvergenceQuadsOrder2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceRateTest.HConvergenceQuadsOrder2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/convergence_test.cpp:208]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceRateTest.PolynomialReproductionOrder2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceRateTest.PolynomialReproductionOrder2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceRateTest.PolynomialReproductionOrder2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/convergence_test.cpp:297]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceRateTest.HConvergenceMixedDirichletNeumann]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceRateTest.HConvergenceMixedDirichletNeumann]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceRateTest.HConvergenceMixedDirichletNeumann]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/convergence_test.cpp:377]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceRateTest.HConvergenceMixedDirichletRobin]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceRateTest.HConvergenceMixedDirichletRobin]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceRateTest.HConvergenceMixedDirichletRobin]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/convergence_test.cpp:437]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PRefinementTest.SmoothSolutionPConvergence]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PRefinementTest.SmoothSolutionPConvergence]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PRefinementTest.SmoothSolutionPConvergence]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/p_convergence_test.cpp:27]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PRefinementTest.PolynomialSolutionExactness]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PRefinementTest.PolynomialSolutionExactness]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PRefinementTest.PolynomialSolutionExactness]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/p_convergence_test.cpp:91]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PRefinementTest.HPRefinementCombination]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PRefinementTest.HPRefinementCombination]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PRefinementTest.HPRefinementCombination]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/p_convergence_test.cpp:174]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeDependentSolverTest.AdvectionSolvePreservesUniformFieldExactly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeDependentSolverTest.AdvectionSolvePreservesUniformFieldExactly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeDependentSolverTest.AdvectionSolvePreservesUniformFieldExactly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/time_dependent_test.cpp:83]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeDependentSolverTest.AdvectionSolveConservesMassWithMatchedBoundaryValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeDependentSolverTest.AdvectionSolveConservesMassWithMatchedBoundaryValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeDependentSolverTest.AdvectionSolveConservesMassWithMatchedBoundaryValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/time_dependent_test.cpp:114]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeDependentSolverTest.HeatEquationTimeAccuracy]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeDependentSolverTest.HeatEquationTimeAccuracy]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeDependentSolverTest.HeatEquationTimeAccuracy]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/time_dependent_test.cpp:146]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeDependentSolverTest.RK4TimeIntegration]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeDependentSolverTest.RK4TimeIntegration]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeDependentSolverTest.RK4TimeIntegration]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/time_dependent_test.cpp:205]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeDependentSolverTest.ImplicitEulerStability]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeDependentSolverTest.ImplicitEulerStability]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeDependentSolverTest.ImplicitEulerStability]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/time_dependent_test.cpp:237]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeDependentSolverTest.CFLConditionViolation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeDependentSolverTest.CFLConditionViolation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeDependentSolverTest.CFLConditionViolation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/time_dependent_test.cpp:269]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionConvergenceTest.HRefinementHasExpectedSIPGScaling]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionConvergenceTest.HRefinementHasExpectedSIPGScaling]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionConvergenceTest.HRefinementHasExpectedSIPGScaling]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/scalar_advection_diffusion_convergence_test.cpp:104]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionConvergenceTest.PRefinementImprovesSmoothManufacturedSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionConvergenceTest.PRefinementImprovesSmoothManufacturedSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionConvergenceTest.PRefinementImprovesSmoothManufacturedSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/scalar_advection_diffusion_convergence_test.cpp:114]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRetainsManufacturedHScaling]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRetainsManufacturedHScaling]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRetainsManufacturedHScaling]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/scalar_advection_diffusion_convergence_test.cpp:122]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRemainsStableOnGradedAnisotropicMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRemainsStableOnGradedAnisotropicMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRemainsStableOnGradedAnisotropicMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/scalar_advection_diffusion_convergence_test.cpp:133]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionInflowTest.NearlyPureAdvectionTransportsConstantInflowValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionInflowTest.NearlyPureAdvectionTransportsConstantInflowValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionInflowTest.NearlyPureAdvectionTransportsConstantInflowValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/scalar_advection_inflow_test.cpp:72]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionInflowTest.AdvectionDominatedManufacturedSolutionConvergesAtOptimalRate]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionInflowTest.AdvectionDominatedManufacturedSolutionConvergesAtOptimalRate]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionInflowTest.AdvectionDominatedManufacturedSolutionConvergesAtOptimalRate]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/scalar_advection_inflow_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LaplaceOrientationTest.ClockwiseMeshGivesSameSolutionAsCounterClockwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LaplaceOrientationTest.ClockwiseMeshGivesSameSolutionAsCounterClockwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LaplaceOrientationTest.ClockwiseMeshGivesSameSolutionAsCounterClockwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/laplace_orientation_test.cpp:86]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.Construction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.Construction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.Construction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:216]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.RejectsNonPositiveViscosity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.RejectsNonPositiveViscosity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.RejectsNonPositiveViscosity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:220]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.RejectsNonPositivePrandtl]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.RejectsNonPositivePrandtl]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.RejectsNonPositivePrandtl]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:225]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.RejectsNonPositivePenaltyPrefactor]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.RejectsNonPositivePenaltyPrefactor]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.RejectsNonPositivePenaltyPrefactor]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:230]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.PenaltyParameterScaling]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.PenaltyParameterScaling]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.PenaltyParameterScaling]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:235]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.UniformFlowHasZeroResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.UniformFlowHasZeroResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.UniformFlowHasZeroResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:252]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.UniformFlowHasZeroResidualDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.UniformFlowHasZeroResidualDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.UniformFlowHasZeroResidualDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:313]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalytic]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalytic]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalytic]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:373]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalyticDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalyticDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalyticDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:433]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalytic]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalytic]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalytic]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:500]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalyticDubinerBasis]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalyticDubinerBasis]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalyticDubinerBasis]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:587]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.ShearFlowBoundaryFaceResidualMatchesAnalytic]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.ShearFlowBoundaryFaceResidualMatchesAnalytic]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.ShearFlowBoundaryFaceResidualMatchesAnalytic]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:677]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.NoSlipBoundaryGeneratesResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.NoSlipBoundaryGeneratesResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.NoSlipBoundaryGeneratesResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:782]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.NoSlipWallDefaultAdiabaticGivesZeroEnergyPenalty]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.NoSlipWallDefaultAdiabaticGivesZeroEnergyPenalty]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.NoSlipWallDefaultAdiabaticGivesZeroEnergyPenalty]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:814]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.NoSlipWallIsothermalTemperatureDrivesEnergyPenaltyToHandDerivedTarget]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.NoSlipWallIsothermalTemperatureDrivesEnergyPenaltyToHandDerivedTarget]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.NoSlipWallIsothermalTemperatureDrivesEnergyPenaltyToHandDerivedTarget]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:848]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesHandDerivedConsistencyAndPenalty]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesHandDerivedConsistencyAndPenalty]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesHandDerivedConsistencyAndPenalty]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:914]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticIsZeroForNonWallBoundaryCondition]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticIsZeroForNonWallBoundaryCondition]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticIsZeroForNonWallBoundaryCondition]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:966]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.FarFieldBoundaryGeneratesResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.FarFieldBoundaryGeneratesResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.FarFieldBoundaryGeneratesResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:993]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.SlipWallBoundaryGeneratesResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.SlipWallBoundaryGeneratesResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.SlipWallBoundaryGeneratesResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1027]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.NavierStokesSolverConstructs]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.NavierStokesSolverConstructs]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.NavierStokesSolverConstructs]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1065]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.DetectsDivergenceFromNonFiniteState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.DetectsDivergenceFromNonFiniteState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.DetectsDivergenceFromNonFiniteState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1075]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.SolveRejectsNonPositiveDtOrTFinal]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.SolveRejectsNonPositiveDtOrTFinal]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.SolveRejectsNonPositiveDtOrTFinal]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1094]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.EulerVolumeResidualPerformance]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.EulerVolumeResidualPerformance]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.EulerVolumeResidualPerformance]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1108]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.EulerInteriorFaceResidualPerformance]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.EulerInteriorFaceResidualPerformance]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.EulerInteriorFaceResidualPerformance]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1161]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesLinearShearAtBothBottomAndTopWalls]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesLinearShearAtBothBottomAndTopWalls]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesLinearShearAtBothBottomAndTopWalls]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1254]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.WallConvectiveMomentumFluxIsTheRusanovTractionAndMatchesTheAppliedResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.WallConvectiveMomentumFluxIsTheRusanovTractionAndMatchesTheAppliedResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.WallConvectiveMomentumFluxIsTheRusanovTractionAndMatchesTheAppliedResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1329]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.SlipWallProjectsViscousTractionToNormalAndZeroesEnergyFlux]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.SlipWallProjectsViscousTractionToNormalAndZeroesEnergyFlux]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.SlipWallProjectsViscousTractionToNormalAndZeroesEnergyFlux]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1410]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.ObliqueSubsonicInflowTotalUsesOutwardFaceNormal]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.ObliqueSubsonicInflowTotalUsesOutwardFaceNormal]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.ObliqueSubsonicInflowTotalUsesOutwardFaceNormal]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1478]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesWeakFormulationTest.FusedLaminarResidualsMatchEulerPlusNavierStokesAcrossAllBCs]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesWeakFormulationTest.FusedLaminarResidualsMatchEulerPlusNavierStokesAcrossAllBCs]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesWeakFormulationTest.FusedLaminarResidualsMatchEulerPlusNavierStokesAcrossAllBCs]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp:1508]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.LinearizedViscousOperatorIsSymmetricAtRest]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.LinearizedViscousOperatorIsSymmetricAtRest]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.LinearizedViscousOperatorIsSymmetricAtRest]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:159]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.AdiabaticNoSlipWallCarriesNoEnergyFlux]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.AdiabaticNoSlipWallCarriesNoEnergyFlux]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.AdiabaticNoSlipWallCarriesNoEnergyFlux]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:230]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.AdiabaticWallManufacturedSolutionConverges]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.AdiabaticWallManufacturedSolutionConverges]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.AdiabaticWallManufacturedSolutionConverges]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:287]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.HeatConductionManufacturedSolutionConverges]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.HeatConductionManufacturedSolutionConverges]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.HeatConductionManufacturedSolutionConverges]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:298]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.ViscousFaceTermsIgnoreEntropyDirectionJump]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.ViscousFaceTermsIgnoreEntropyDirectionJump]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.ViscousFaceTermsIgnoreEntropyDirectionJump]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:313]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:354]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.ManufacturedSolveAcceptsResidualBelowAcceptTolerance]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.ManufacturedSolveAcceptsResidualBelowAcceptTolerance]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.ManufacturedSolveAcceptsResidualBelowAcceptTolerance]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:378]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP3]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP3]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP3]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:394]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.FarFieldViscousFluxIsEvaluatedAtTheBoundaryState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.FarFieldViscousFluxIsEvaluatedAtTheBoundaryState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.FarFieldViscousFluxIsEvaluatedAtTheBoundaryState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:416]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.MovingAdiabaticWallPenaltyDoesWorkAtTheWallVelocity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.MovingAdiabaticWallPenaltyDoesWorkAtTheWallVelocity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.MovingAdiabaticWallPenaltyDoesWorkAtTheWallVelocity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:485]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.GradedAspectRatio100MeshKeepsTheP1VelocityRate]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.GradedAspectRatio100MeshKeepsTheP1VelocityRate]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.GradedAspectRatio100MeshKeepsTheP1VelocityRate]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:519]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesSIPGTest.GradedAspectRatio100MeshPseudoTransientNewtonConvergesAtP2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesSIPGTest.GradedAspectRatio100MeshPseudoTransientNewtonConvergesAtP2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesSIPGTest.GradedAspectRatio100MeshPseudoTransientNewtonConvergesAtP2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/navier_stokes_sipg_test.cpp:545]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BodyForcedNavierStokesWeakFormulationTest.ZeroForceMatchesBaseClassExactly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BodyForcedNavierStokesWeakFormulationTest.ZeroForceMatchesBaseClassExactly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BodyForcedNavierStokesWeakFormulationTest.ZeroForceMatchesBaseClassExactly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/body_forced_navier_stokes_weak_formulation_test.cpp:57]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BodyForcedNavierStokesWeakFormulationTest.AddsExpectedMomentumForceAndEnergyWorkTermFromIndependentQuadrature]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BodyForcedNavierStokesWeakFormulationTest.AddsExpectedMomentumForceAndEnergyWorkTermFromIndependentQuadrature]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BodyForcedNavierStokesWeakFormulationTest.AddsExpectedMomentumForceAndEnergyWorkTermFromIndependentQuadrature]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/body_forced_navier_stokes_weak_formulation_test.cpp:90]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BodyForcedNavierStokesWeakFormulationTest.InteriorAndBoundaryFaceResidualsUnaffectedByBodyForce]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BodyForcedNavierStokesWeakFormulationTest.InteriorAndBoundaryFaceResidualsUnaffectedByBodyForce]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BodyForcedNavierStokesWeakFormulationTest.InteriorAndBoundaryFaceResidualsUnaffectedByBodyForce]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/body_forced_navier_stokes_weak_formulation_test.cpp:141]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesShearFlowAccuracyTest.MaintainsManufacturedShearProfile]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesShearFlowAccuracyTest.MaintainsManufacturedShearProfile]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesShearFlowAccuracyTest.MaintainsManufacturedShearProfile]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/shear_flow_accuracy_test.cpp:83]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NavierStokesBlasiusAccuracyTest.MaintainsCompressibleBlasiusProfile]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NavierStokesBlasiusAccuracyTest.MaintainsCompressibleBlasiusProfile]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NavierStokesBlasiusAccuracyTest.MaintainsCompressibleBlasiusProfile]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_blasius_accuracy_test.cpp:200]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NeighborConnectivityTest.InteriorElementHasAllFourNeighbors]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NeighborConnectivityTest.InteriorElementHasAllFourNeighbors]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NeighborConnectivityTest.InteriorElementHasAllFourNeighbors]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/connectivity/neighbor_connectivity_test.cpp:73]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NeighborConnectivityTest.CornerElementHasNoLeftOrBottomNeighbor]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NeighborConnectivityTest.CornerElementHasNoLeftOrBottomNeighbor]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NeighborConnectivityTest.CornerElementHasNoLeftOrBottomNeighbor]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/connectivity/neighbor_connectivity_test.cpp:94]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NeighborConnectivityTest.ElementDxMatchesUniformGridSpacing]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NeighborConnectivityTest.ElementDxMatchesUniformGridSpacing]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NeighborConnectivityTest.ElementDxMatchesUniformGridSpacing]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/connectivity/neighbor_connectivity_test.cpp:110]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NeighborConnectivityTest.GetAxisNeighborsIgnoresOtherDirections]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NeighborConnectivityTest.GetAxisNeighborsIgnoresOtherDirections]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NeighborConnectivityTest.GetAxisNeighborsIgnoresOtherDirections]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/connectivity/neighbor_connectivity_test.cpp:118]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NeighborConnectivityTest.MissingDirectionYieldsSentinel]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NeighborConnectivityTest.MissingDirectionYieldsSentinel]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NeighborConnectivityTest.MissingDirectionYieldsSentinel]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/connectivity/neighbor_connectivity_test.cpp:142]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerEigensystemTest.LInverseOfRAcrossRepresentativeStates]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerEigensystemTest.LInverseOfRAcrossRepresentativeStates]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerEigensystemTest.LInverseOfRAcrossRepresentativeStates]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/eigensystems/euler_eigensystem_test.cpp:69]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerEigensystemTest.RColumnsAreGenuineEigenvectors]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerEigensystemTest.RColumnsAreGenuineEigenvectors]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerEigensystemTest.RColumnsAreGenuineEigenvectors]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/eigensystems/euler_eigensystem_test.cpp:89]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerEigensystemTest.CoupledFieldConfigForFourVars]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerEigensystemTest.CoupledFieldConfigForFourVars]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerEigensystemTest.CoupledFieldConfigForFourVars]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/eigensystems/euler_eigensystem_test.cpp:107]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerEigensystemTest.BuildThrowsOnNonXDirection]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerEigensystemTest.BuildThrowsOnNonXDirection]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerEigensystemTest.BuildThrowsOnNonXDirection]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/eigensystems/euler_eigensystem_test.cpp:114]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerEigensystemTest.GetTypeReportsEulerXDirection]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerEigensystemTest.GetTypeReportsEulerXDirection]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerEigensystemTest.GetTypeReportsEulerXDirection]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/eigensystems/euler_eigensystem_test.cpp:121]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[Order1QuadBasisModeMapTest.LinearModeIndices]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=Order1QuadBasisModeMapTest.LinearModeIndices]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[Order1QuadBasisModeMapTest.LinearModeIndices]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/basis_mode_map_test.cpp:14]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[Order1QuadBasisModeMapTest.DependentCrossTermIndices]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=Order1QuadBasisModeMapTest.DependentCrossTermIndices]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[Order1QuadBasisModeMapTest.DependentCrossTermIndices]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/basis_mode_map_test.cpp:21]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[Order1QuadBasisModeMapTest.GetTypeReportsOrder1Quad]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=Order1QuadBasisModeMapTest.GetTypeReportsOrder1Quad]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[Order1QuadBasisModeMapTest.GetTypeReportsOrder1Quad]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/basis_mode_map_test.cpp:28]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PerssonPeraireIndicatorTest.SmoothFieldNotFlagged]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PerssonPeraireIndicatorTest.SmoothFieldNotFlagged]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PerssonPeraireIndicatorTest.SmoothFieldNotFlagged]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/troubled_cell_indicator_test.cpp:67]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PerssonPeraireIndicatorTest.DiscontinuousFieldFlagged]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PerssonPeraireIndicatorTest.DiscontinuousFieldFlagged]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PerssonPeraireIndicatorTest.DiscontinuousFieldFlagged]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/troubled_cell_indicator_test.cpp:79]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PerssonPeraireIndicatorTest.BoundaryElementNeverFlaggedEvenIfWildlyDiscontinuous]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PerssonPeraireIndicatorTest.BoundaryElementNeverFlaggedEvenIfWildlyDiscontinuous]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PerssonPeraireIndicatorTest.BoundaryElementNeverFlaggedEvenIfWildlyDiscontinuous]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/troubled_cell_indicator_test.cpp:91]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PerssonPeraireIndicatorTest.ExtraYDirectionEntriesDoNotChangeResult]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PerssonPeraireIndicatorTest.ExtraYDirectionEntriesDoNotChangeResult]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PerssonPeraireIndicatorTest.ExtraYDirectionEntriesDoNotChangeResult]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/troubled_cell_indicator_test.cpp:103]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PerssonPeraireIndicatorTest.GetTypeReportsPerssonPeraire]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PerssonPeraireIndicatorTest.GetTypeReportsPerssonPeraire]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PerssonPeraireIndicatorTest.GetTypeReportsPerssonPeraire]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/troubled_cell_indicator_test.cpp:117]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AlwaysTroubledIndicatorTest.FlagsEveryInteriorElement]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AlwaysTroubledIndicatorTest.FlagsEveryInteriorElement]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AlwaysTroubledIndicatorTest.FlagsEveryInteriorElement]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/troubled_cell_indicator_test.cpp:122]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[AlwaysTroubledIndicatorTest.GetTypeReportsAlwaysTroubled]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=AlwaysTroubledIndicatorTest.GetTypeReportsAlwaysTroubled]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[AlwaysTroubledIndicatorTest.GetTypeReportsAlwaysTroubled]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/troubled_cell_indicator_test.cpp:135]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WenoBlendSlopesTest.AllEqualCandidatesReturnsThatValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WenoBlendSlopesTest.AllEqualCandidatesReturnsThatValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WenoBlendSlopesTest.AllEqualCandidatesReturnsThatValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/reconstruction_technique_test.cpp:62]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WenoBlendSlopesTest.SmoothOwnSlopeStaysCloseToOwn]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WenoBlendSlopesTest.SmoothOwnSlopeStaysCloseToOwn]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WenoBlendSlopesTest.SmoothOwnSlopeStaysCloseToOwn]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/reconstruction_technique_test.cpp:67]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WenoBlendSlopesTest.MixedSignCandidatesDivergeFromMinmod]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WenoBlendSlopesTest.MixedSignCandidatesDivergeFromMinmod]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WenoBlendSlopesTest.MixedSignCandidatesDivergeFromMinmod]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/reconstruction_technique_test.cpp:75]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MinmodReconstructionTest.ApplyMatchesPrefactorCharacteristicFormula]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MinmodReconstructionTest.ApplyMatchesPrefactorCharacteristicFormula]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MinmodReconstructionTest.ApplyMatchesPrefactorCharacteristicFormula]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/reconstruction_technique_test.cpp:86]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MinmodReconstructionTest.MockBasisModeMapChangesWhichModeIsReadAndZeroed]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MinmodReconstructionTest.MockBasisModeMapChangesWhichModeIsReadAndZeroed]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MinmodReconstructionTest.MockBasisModeMapChangesWhichModeIsReadAndZeroed]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/reconstruction_technique_test.cpp:204]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WenoReconstructionTest.ApplyAtSonicStateMatchesHandDerivedBlend]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WenoReconstructionTest.ApplyAtSonicStateMatchesHandDerivedBlend]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WenoReconstructionTest.ApplyAtSonicStateMatchesHandDerivedBlend]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/reconstruction_technique_test.cpp:151]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleDGSolverLimiterTest.ThrowsOnTriangleMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleDGSolverLimiterTest.ThrowsOnTriangleMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleDGSolverLimiterTest.ThrowsOnTriangleMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/compressible_dg_solver_limiter_test.cpp:65]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleDGSolverLimiterTest.ThrowsOnOrderTwoQuadMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleDGSolverLimiterTest.ThrowsOnOrderTwoQuadMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleDGSolverLimiterTest.ThrowsOnOrderTwoQuadMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/compressible_dg_solver_limiter_test.cpp:75]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleDGSolverLimiterTest.LazyDefaultEnablesWithoutThrowingAndChangesResult]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleDGSolverLimiterTest.LazyDefaultEnablesWithoutThrowingAndChangesResult]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleDGSolverLimiterTest.LazyDefaultEnablesWithoutThrowingAndChangesResult]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/compressible_dg_solver_limiter_test.cpp:85]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleDGSolverLimiterTest.AlwaysTroubledMinmodPairingRunsAndChangesResult]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleDGSolverLimiterTest.AlwaysTroubledMinmodPairingRunsAndChangesResult]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleDGSolverLimiterTest.AlwaysTroubledMinmodPairingRunsAndChangesResult]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/reconstruction/compressible_dg_solver_limiter_test.cpp:118]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SodShockTubeTest.IndicatorWenoSurvivesNearVacuumWhereUnlimitedFails]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SodShockTubeTest.IndicatorWenoSurvivesNearVacuumWhereUnlimitedFails]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SodShockTubeTest.IndicatorWenoSurvivesNearVacuumWhereUnlimitedFails]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/sod_shock_tube_test.cpp:214]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SodShockTubeTest.ExactRiemannSolverMatchesPublishedReferenceStarState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SodShockTubeTest.ExactRiemannSolverMatchesPublishedReferenceStarState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SodShockTubeTest.ExactRiemannSolverMatchesPublishedReferenceStarState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/sod_shock_tube_test.cpp:283]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SodShockTubeTest.IndicatorWenoSuppressesDensityOvershootThatUnlimitedProduces]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SodShockTubeTest.IndicatorWenoSuppressesDensityOvershootThatUnlimitedProduces]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SodShockTubeTest.IndicatorWenoSuppressesDensityOvershootThatUnlimitedProduces]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/sod_shock_tube_test.cpp:289]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SodShockTubeTest.IndicatorWenoImprovesAccuracyOverOldAlwaysOnMinmod]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SodShockTubeTest.IndicatorWenoImprovesAccuracyOverOldAlwaysOnMinmod]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SodShockTubeTest.IndicatorWenoImprovesAccuracyOverOldAlwaysOnMinmod]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/sod_shock_tube_test.cpp:306]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SmoothAdvectionLimiterTest.WenoPreservesSmoothPeakBetterThanPlainMinmodUnderForcedLimiting]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SmoothAdvectionLimiterTest.WenoPreservesSmoothPeakBetterThanPlainMinmodUnderForcedLimiting]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SmoothAdvectionLimiterTest.WenoPreservesSmoothPeakBetterThanPlainMinmodUnderForcedLimiting]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/smooth_advection_limiter_test.cpp:189]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SolveToSteadyStateTest.ConvergesToMatchingFarFieldStateWithoutDiverging]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SolveToSteadyStateTest.ConvergesToMatchingFarFieldStateWithoutDiverging]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SolveToSteadyStateTest.ConvergesToMatchingFarFieldStateWithoutDiverging]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/solve_to_steady_state_test.cpp:39]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SolveToSteadyStateTest.ResidualCallbackFiresOncePerPseudoStepWithFiniteValues]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SolveToSteadyStateTest.ResidualCallbackFiresOncePerPseudoStepWithFiniteValues]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SolveToSteadyStateTest.ResidualCallbackFiresOncePerPseudoStepWithFiniteValues]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/solve_to_steady_state_test.cpp:110]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SolveToSteadyStateTest.ThrowsRuntimeErrorOnNonFiniteResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SolveToSteadyStateTest.ThrowsRuntimeErrorOnNonFiniteResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SolveToSteadyStateTest.ThrowsRuntimeErrorOnNonFiniteResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/solve_to_steady_state_test.cpp:155]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.CflFollowsTheSwitchedEvolutionRelaxationLaw]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.CflFollowsTheSwitchedEvolutionRelaxationLaw]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.CflFollowsTheSwitchedEvolutionRelaxationLaw]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:71]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ReusesTheSymbolicFactorizationAcrossJacobianRefreshes]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ReusesTheSymbolicFactorizationAcrossJacobianRefreshes]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ReusesTheSymbolicFactorizationAcrossJacobianRefreshes]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:99]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.JfnkWithLaggedKluPreconditionerConverges]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.JfnkWithLaggedKluPreconditionerConverges]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.JfnkWithLaggedKluPreconditionerConverges]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:129]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.JfnkWithLaggedBlockIluOrLinePreconditionerConverges]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.JfnkWithLaggedBlockIluOrLinePreconditionerConverges]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.JfnkWithLaggedBlockIluOrLinePreconditionerConverges]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:157]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.MdfOrderedBlockIluIsExactOnAShuffledStronglyCoupledChain]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.MdfOrderedBlockIluIsExactOnAShuffledStronglyCoupledChain]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.MdfOrderedBlockIluIsExactOnAShuffledStronglyCoupledChain]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:187]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.TwoLevelCoarseCorrectionMatchesKluWithFewerIterations]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.TwoLevelCoarseCorrectionMatchesKluWithFewerIterations]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.TwoLevelCoarseCorrectionMatchesKluWithFewerIterations]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:256]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.PMultigridMatchesKluWithNoMoreIterationsThanBlockIlu]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.PMultigridMatchesKluWithNoMoreIterationsThanBlockIlu]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.PMultigridMatchesKluWithNoMoreIterationsThanBlockIlu]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:331]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.LocalTrustRegionCutsOnlyTheOffendingElement]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.LocalTrustRegionCutsOnlyTheOffendingElement]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.LocalTrustRegionCutsOnlyTheOffendingElement]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:408]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.RejectsAnOvershootingStepAndCutsTheCfl]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.RejectsAnOvershootingStepAndCutsTheCfl]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.RejectsAnOvershootingStepAndCutsTheCfl]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:465]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.SlowlyDecayingResidualStillRampsTheCfl]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.SlowlyDecayingResidualStillRampsTheCfl]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.SlowlyDecayingResidualStillRampsTheCfl]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:494]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ObserverSeesTheInitialAndEveryAcceptedState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ObserverSeesTheInitialAndEveryAcceptedState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ObserverSeesTheInitialAndEveryAcceptedState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:516]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ExitStatusConvergedIsTheOnlyConvergedStatus]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ExitStatusConvergedIsTheOnlyConvergedStatus]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ExitStatusConvergedIsTheOnlyConvergedStatus]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:570]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ExitStatusFloorReachedAtARoundOffFloor]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ExitStatusFloorReachedAtARoundOffFloor]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ExitStatusFloorReachedAtARoundOffFloor]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:582]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ExitStatusStagnatedAboveTheFloorThreshold]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ExitStatusStagnatedAboveTheFloorThreshold]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ExitStatusStagnatedAboveTheFloorThreshold]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:597]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.NoStagnationStopOutsideTheNewtonRegimeGivesMaxSteps]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.NoStagnationStopOutsideTheNewtonRegimeGivesMaxSteps]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.NoStagnationStopOutsideTheNewtonRegimeGivesMaxSteps]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:608]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ExitStatusTimeLimit]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ExitStatusTimeLimit]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ExitStatusTimeLimit]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:623]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.MinStepFractionRejectsAndExhaustsIntoRejectionsStatus]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.MinStepFractionRejectsAndExhaustsIntoRejectionsStatus]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.MinStepFractionRejectsAndExhaustsIntoRejectionsStatus]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:633]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.MinStepFractionRejectionRecoversAtASmallerCfl]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.MinStepFractionRejectionRecoversAtASmallerCfl]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.MinStepFractionRejectionRecoversAtASmallerCfl]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:649]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ResidualGrowthRejectsAFiniteOvershoot]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ResidualGrowthRejectsAFiniteOvershoot]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ResidualGrowthRejectsAFiniteOvershoot]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:670]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.SlowStaleJacobianStepTriggersARefresh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.SlowStaleJacobianStepTriggersARefresh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.SlowStaleJacobianStepTriggersARefresh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:697]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.RejectionWithAStaleJacobianRefreshesIt]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.RejectionWithAStaleJacobianRefreshesIt]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.RejectionWithAStaleJacobianRefreshesIt]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:729]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ConfigValidationRejectsInvalidParameters]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ConfigValidationRejectsInvalidParameters]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ConfigValidationRejectsInvalidParameters]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:751]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.MassMatricesAndEquationScalesDefineTheNorms]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.MassMatricesAndEquationScalesDefineTheNorms]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.MassMatricesAndEquationScalesDefineTheNorms]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:781]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.ContinuationDataRepeatsTheUninterruptedSolveBitForBit]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.ContinuationDataRepeatsTheUninterruptedSolveBitForBit]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.ContinuationDataRepeatsTheUninterruptedSolveBitForBit]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:805]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.GmresBlockOperatorMatchesCrsBlockIlu]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.GmresBlockOperatorMatchesCrsBlockIlu]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.GmresBlockOperatorMatchesCrsBlockIlu]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1037]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.EisenstatWalkerReducesGmresItersAndMatchesSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.EisenstatWalkerReducesGmresItersAndMatchesSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.EisenstatWalkerReducesGmresItersAndMatchesSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1127]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.CflGatedJacobianReuseCutsLowCflRefreshesAndRefreshesAboveCeiling]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.CflGatedJacobianReuseCutsLowCflRefreshesAndRefreshesAboveCeiling]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.CflGatedJacobianReuseCutsLowCflRefreshesAndRefreshesAboveCeiling]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1283]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientNewtonTest.CflGatedStaleJacobianFailureRetriesFreshAtSameCfl]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientNewtonTest.CflGatedStaleJacobianFailureRetriesFreshAtSameCfl]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientNewtonTest.CflGatedStaleJacobianFailureRetriesFreshAtSameCfl]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1344]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientCflGrowthTest.SlowResidualRiseGrowsTheCflOnlyWhenEnabledAndClean]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientCflGrowthTest.SlowResidualRiseGrowsTheCflOnlyWhenEnabledAndClean]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientCflGrowthTest.SlowResidualRiseGrowsTheCflOnlyWhenEnabledAndClean]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:884]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientCflGrowthTest.CumulativeGrowthGuardDefaultsAndValidation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientCflGrowthTest.CumulativeGrowthGuardDefaultsAndValidation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientCflGrowthTest.CumulativeGrowthGuardDefaultsAndValidation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:897]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientConstrainedTest.OffByDefaultLeavesTheSolveBitIdentical]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientConstrainedTest.OffByDefaultLeavesTheSolveBitIdentical]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientConstrainedTest.OffByDefaultLeavesTheSolveBitIdentical]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:907]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientConstrainedTest.RelativeChangeLimiterKeepsAPositiveVariablePositive]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientConstrainedTest.RelativeChangeLimiterKeepsAPositiveVariablePositive]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientConstrainedTest.RelativeChangeLimiterKeepsAPositiveVariablePositive]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:966]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientConstrainedTest.LineSearchRejectionCutsTheCflByCflDecrease]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientConstrainedTest.LineSearchRejectionCutsTheCflByCflDecrease]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientConstrainedTest.LineSearchRejectionCutsTheCflByCflDecrease]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1002]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PseudoTransientConstrainedTest.RelativeChangeFractionHonoursLimitedVariables]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PseudoTransientConstrainedTest.RelativeChangeFractionHonoursLimitedVariables]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PseudoTransientConstrainedTest.RelativeChangeFractionHonoursLimitedVariables]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1028]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BlockILU0Test.WavefrontApplyIsBitwiseIdenticalToSerial]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BlockILU0Test.WavefrontApplyIsBitwiseIdenticalToSerial]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BlockILU0Test.WavefrontApplyIsBitwiseIdenticalToSerial]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1067]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BlockILU0Test.LapackInvertMatchesGaussJordanToMachinePrecision]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BlockILU0Test.LapackInvertMatchesGaussJordanToMachinePrecision]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BlockILU0Test.LapackInvertMatchesGaussJordanToMachinePrecision]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/pseudo_transient_newton_test.cpp:1266]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.RelativeDropIsPerEquationAgainstTheInitialResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.RelativeDropIsPerEquationAgainstTheInitialResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.RelativeDropIsPerEquationAgainstTheInitialResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:29]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.ZeroInitialEquationUsesTheFlooredReference]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.ZeroInitialEquationUsesTheFlooredReference]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.ZeroInitialEquationUsesTheFlooredReference]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:44]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.AbsoluteToleranceUsesFixedScalesAndCanBeRequiredTogether]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.AbsoluteToleranceUsesFixedScalesAndCanBeRequiredTogether]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.AbsoluteToleranceUsesFixedScalesAndCanBeRequiredTogether]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:56]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.ReferenceWindowTakesTheMaximumOfTheFirstRecords]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.ReferenceWindowTakesTheMaximumOfTheFirstRecords]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.ReferenceWindowTakesTheMaximumOfTheFirstRecords]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:78]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.EquationScalesMakeTheFloorAndCombinedNormUnitConsistent]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.EquationScalesMakeTheFloorAndCombinedNormUnitConsistent]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.EquationScalesMakeTheFloorAndCombinedNormUnitConsistent]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:143]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.MassWeightedNormIsThePhysicalL2Norm]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.MassWeightedNormIsThePhysicalL2Norm]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.MassWeightedNormIsThePhysicalL2Norm]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:170]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.PresetReferenceReplacesTheMeasuredOne]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.PresetReferenceReplacesTheMeasuredOne]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.PresetReferenceReplacesTheMeasuredOne]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:266]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyResidualMonitorTest.NanAndInfResidualsNeverReportConverged]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyResidualMonitorTest.NanAndInfResidualsNeverReportConverged]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyResidualMonitorTest.NanAndInfResidualsNeverReportConverged]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:282]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyConvergenceSolverTest.PipePhysicsAbsoluteToleranceIsUnreachableButRelativeStops]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyConvergenceSolverTest.PipePhysicsAbsoluteToleranceIsUnreachableButRelativeStops]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyConvergenceSolverTest.PipePhysicsAbsoluteToleranceIsUnreachableButRelativeStops]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:195]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SteadyConvergenceSolverTest.PipePhysicsPseudoTransientNewtonDropsTenOrders]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SteadyConvergenceSolverTest.PipePhysicsPseudoTransientNewtonDropsTenOrders]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SteadyConvergenceSolverTest.PipePhysicsPseudoTransientNewtonDropsTenOrders]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/steady_convergence_test.cpp:230]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleMaxPhysicalStepTest.DenseFastFlowWithTinyIncrementIsFullyAdmissible]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleMaxPhysicalStepTest.DenseFastFlowWithTinyIncrementIsFullyAdmissible]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleMaxPhysicalStepTest.DenseFastFlowWithTinyIncrementIsFullyAdmissible]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:67]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleMaxPhysicalStepTest.EnergyDecrementIsLimitedByFractionToBoundaryOnPressure]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleMaxPhysicalStepTest.EnergyDecrementIsLimitedByFractionToBoundaryOnPressure]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleMaxPhysicalStepTest.EnergyDecrementIsLimitedByFractionToBoundaryOnPressure]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:80]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleMaxPhysicalStepTest.NonRealizableBasePointsDoNotPinAlphaToZero]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleMaxPhysicalStepTest.NonRealizableBasePointsDoNotPinAlphaToZero]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleMaxPhysicalStepTest.NonRealizableBasePointsDoNotPinAlphaToZero]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:252]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleRunTimeIntegrationTest.LastStepIsClippedToLandExactlyOnFinalTime]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleRunTimeIntegrationTest.LastStepIsClippedToLandExactlyOnFinalTime]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleRunTimeIntegrationTest.LastStepIsClippedToLandExactlyOnFinalTime]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:113]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleRunTimeIntegrationTest.RoundoffInAccumulatedTimeDoesNotAddASliverStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleRunTimeIntegrationTest.RoundoffInAccumulatedTimeDoesNotAddASliverStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleRunTimeIntegrationTest.RoundoffInAccumulatedTimeDoesNotAddASliverStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:124]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleRunTimeIntegrationTest.RejectedStepsAreRetriedWithHalvedDt]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleRunTimeIntegrationTest.RejectedStepsAreRetriedWithHalvedDt]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleRunTimeIntegrationTest.RejectedStepsAreRetriedWithHalvedDt]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:223]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleRunTimeIntegrationTest.PersistentlyRejectedStepFlagsDivergenceAfterBoundedRetries]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleRunTimeIntegrationTest.PersistentlyRejectedStepFlagsDivergenceAfterBoundedRetries]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleRunTimeIntegrationTest.PersistentlyRejectedStepFlagsDivergenceAfterBoundedRetries]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:240]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[CompressibleRunTimeIntegrationTest.UnconvergedNewtonStepIsNotSilentlyAccepted]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=CompressibleRunTimeIntegrationTest.UnconvergedNewtonStepIsNotSilentlyAccepted]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[CompressibleRunTimeIntegrationTest.UnconvergedNewtonStepIsNotSilentlyAccepted]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:348]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSPRK3AdmissibilityTest.TimeAccurateStepIsRejectedInsteadOfSilentlyShortened]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSPRK3AdmissibilityTest.TimeAccurateStepIsRejectedInsteadOfSilentlyShortened]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSPRK3AdmissibilityTest.TimeAccurateStepIsRejectedInsteadOfSilentlyShortened]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:190]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSPRK3AdmissibilityTest.SteadyModeKeepsAlphaScalingAndCountsActivations]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSPRK3AdmissibilityTest.SteadyModeKeepsAlphaScalingAndCountsActivations]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSPRK3AdmissibilityTest.SteadyModeKeepsAlphaScalingAndCountsActivations]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:208]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SolveToSteadyStateStepControlTest.UnconvergedIntegratorStepIsRejectedAndRetried]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SolveToSteadyStateStepControlTest.UnconvergedIntegratorStepIsRejectedAndRetried]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SolveToSteadyStateStepControlTest.UnconvergedIntegratorStepIsRejectedAndRetried]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:303]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SolveToSteadyStateStepControlTest.ReportsMaxStepsReachedWithoutConvergence]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SolveToSteadyStateStepControlTest.ReportsMaxStepsReachedWithoutConvergence]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SolveToSteadyStateStepControlTest.ReportsMaxStepsReachedWithoutConvergence]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:319]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SolveToSteadyStateStepControlTest.PersistentlyUnconvergedNewtonThrows]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SolveToSteadyStateStepControlTest.PersistentlyUnconvergedNewtonThrows]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SolveToSteadyStateStepControlTest.PersistentlyUnconvergedNewtonThrows]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:335]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKStepControlTest.UnconvergedGmresIsReportedInDiagnostics]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKStepControlTest.UnconvergedGmresIsReportedInDiagnostics]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKStepControlTest.UnconvergedGmresIsReportedInDiagnostics]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/solver/compressible_transient_regression_test.cpp:361]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.ExtractChannelProfileRecoversExactDGGradientForLinearField]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.ExtractChannelProfileRecoversExactDGGradientForLinearField]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.ExtractChannelProfileRecoversExactDGGradientForLinearField]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:47]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.ClassifiesExactExponentialDecayAsExponential]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.ClassifiesExactExponentialDecayAsExponential]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.ClassifiesExactExponentialDecayAsExponential]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:81]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.ClassifiesExactPowerLawDecayAsPowerLaw]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.ClassifiesExactPowerLawDecayAsPowerLaw]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.ClassifiesExactPowerLawDecayAsPowerLaw]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:92]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.ClassifiesFlatNoisyPlateauAsStalled]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.ClassifiesFlatNoisyPlateauAsStalled]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.ClassifiesFlatNoisyPlateauAsStalled]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:103]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.ClassifiesTooFewPointsAsInsufficientData]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.ClassifiesTooFewPointsAsInsufficientData]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.ClassifiesTooFewPointsAsInsufficientData]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:114]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.IgnoresNonPositiveResidualsWithoutCrashing]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.IgnoresNonPositiveResidualsWithoutCrashing]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.IgnoresNonPositiveResidualsWithoutCrashing]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:120]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.RecoversExactLinearityForAnalyticLaminarProfile]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.RecoversExactLinearityForAnalyticLaminarProfile]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.RecoversExactLinearityForAnalyticLaminarProfile]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:129]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.DetectsAPerturbedNonLinearStressProfile]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.DetectsAPerturbedNonLinearStressProfile]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.DetectsAPerturbedNonLinearStressProfile]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:147]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.ZeroTauWallOrTooFewPointsIsHandledGracefully]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.ZeroTauWallOrTooFewPointsIsHandledGracefully]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.ZeroTauWallOrTooFewPointsIsHandledGracefully]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:170]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.RecoversExactAnalyticMatchForNoiselessLaminarProfile]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.RecoversExactAnalyticMatchForNoiselessLaminarProfile]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.RecoversExactAnalyticMatchForNoiselessLaminarProfile]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:183]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.DetectsADeviatingProfile]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.DetectsADeviatingProfile]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.DetectsADeviatingProfile]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:194]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelFlowDiagnosticsTest.CellAverageCorrectionIsExactForTheQuadraticPoiseuilleSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelFlowDiagnosticsTest.CellAverageCorrectionIsExactForTheQuadraticPoiseuilleSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelFlowDiagnosticsTest.CellAverageCorrectionIsExactForTheQuadraticPoiseuilleSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/channel_flow_diagnostics_test.cpp:208]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LocalStabilityRateTest.EulerAdvectiveRateMatchesHandDerivedValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LocalStabilityRateTest.EulerAdvectiveRateMatchesHandDerivedValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LocalStabilityRateTest.EulerAdvectiveRateMatchesHandDerivedValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:43]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[LocalStabilityRateTest.NavierStokesAddsViscousRateOnTopOfAdvective]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=LocalStabilityRateTest.NavierStokesAddsViscousRateOnTopOfAdvective]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[LocalStabilityRateTest.NavierStokesAddsViscousRateOnTopOfAdvective]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:67]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SourceJacobianDiagTest.EulerAndPlainNavierStokesDefaultToAllZero]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SourceJacobianDiagTest.EulerAndPlainNavierStokesDefaultToAllZero]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SourceJacobianDiagTest.EulerAndPlainNavierStokesDefaultToAllZero]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:104]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimestepControllerTest.GlobalControllerReturnsSameDtEverywhereEqualToTheMostRestrictive]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimestepControllerTest.GlobalControllerReturnsSameDtEverywhereEqualToTheMostRestrictive]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimestepControllerTest.GlobalControllerReturnsSameDtEverywhereEqualToTheMostRestrictive]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:133]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimestepControllerTest.LocalControllerReturnsPerElementDt]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimestepControllerTest.LocalControllerReturnsPerElementDt]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimestepControllerTest.LocalControllerReturnsPerElementDt]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:144]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimestepControllerTest.LocalControllerOnUniformRatesMatchesGlobalController]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimestepControllerTest.LocalControllerOnUniformRatesMatchesGlobalController]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimestepControllerTest.LocalControllerOnUniformRatesMatchesGlobalController]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:154]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeIntegratorTest.SSPRK3WithUniformDtMatchesHandComputedForwardEulerFirstStage]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeIntegratorTest.SSPRK3WithUniformDtMatchesHandComputedForwardEulerFirstStage]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeIntegratorTest.SSPRK3WithUniformDtMatchesHandComputedForwardEulerFirstStage]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:169]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TimeIntegratorTest.SSPRK3UsesOptionalAdmissibilityHookAtEveryStage]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TimeIntegratorTest.SSPRK3UsesOptionalAdmissibilityHookAtEveryStage]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TimeIntegratorTest.SSPRK3UsesOptionalAdmissibilityHookAtEveryStage]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/local_stability_rate_test.cpp:196]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookIsAbsent]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookIsAbsent]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookIsAbsent]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/point_implicit_time_integrator_test.cpp:30]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookReturnsAllZero]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookReturnsAllZero]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookReturnsAllZero]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/point_implicit_time_integrator_test.cpp:56]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PointImplicitTimeIntegratorTest.ExactNoOpAtFixedPointForArbitraryDtAndJacobianQuality]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PointImplicitTimeIntegratorTest.ExactNoOpAtFixedPointForArbitraryDtAndJacobianQuality]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PointImplicitTimeIntegratorTest.ExactNoOpAtFixedPointForArbitraryDtAndJacobianQuality]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/point_implicit_time_integrator_test.cpp:80]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PointImplicitTimeIntegratorTest.LinearStiffSourceMatchesClosedFormThreeStageDecayAndStaysBoundedAtLargeLambdaDt]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PointImplicitTimeIntegratorTest.LinearStiffSourceMatchesClosedFormThreeStageDecayAndStaysBoundedAtLargeLambdaDt]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PointImplicitTimeIntegratorTest.LinearStiffSourceMatchesClosedFormThreeStageDecayAndStaysBoundedAtLargeLambdaDt]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/point_implicit_time_integrator_test.cpp:105]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PointImplicitTimeIntegratorTest.NonStiffAndStiffVariablesAreIndependentWithinSameElement]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PointImplicitTimeIntegratorTest.NonStiffAndStiffVariablesAreIndependentWithinSameElement]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PointImplicitTimeIntegratorTest.NonStiffAndStiffVariablesAreIndependentWithinSameElement]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/point_implicit_time_integrator_test.cpp:150]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PointImplicitTimeIntegratorTest.LimiterFuncAppliedAfterEachOfTheThreeStages]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PointImplicitTimeIntegratorTest.LimiterFuncAppliedAfterEachOfTheThreeStages]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PointImplicitTimeIntegratorTest.LimiterFuncAppliedAfterEachOfTheThreeStages]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/point_implicit_time_integrator_test.cpp:191]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[PointImplicitTimeIntegratorTest.GetTypeReturnsPointImplicit]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=PointImplicitTimeIntegratorTest.GetTypeReturnsPointImplicit]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[PointImplicitTimeIntegratorTest.GetTypeReturnsPointImplicit]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/point_implicit_time_integrator_test.cpp:217]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:31]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.ConvergesLinearImplicitSystemInVeryFewNewtonSteps]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.ConvergesLinearImplicitSystemInVeryFewNewtonSteps]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.ConvergesLinearImplicitSystemInVeryFewNewtonSteps]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:51]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:91]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:134]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.LineSearchRejectsAResidualIncreasingFullStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.LineSearchRejectsAResidualIncreasingFullStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.LineSearchRejectsAResidualIncreasingFullStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:168]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.ToleranceFloorUsesReferenceFromEarlierSteps]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.ToleranceFloorUsesReferenceFromEarlierSteps]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.ToleranceFloorUsesReferenceFromEarlierSteps]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:192]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.NearBoundaryDofProbesBothDirectionsForCentralDifference]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.NearBoundaryDofProbesBothDirectionsForCentralDifference]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.NearBoundaryDofProbesBothDirectionsForCentralDifference]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:236]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.GetTypeReturnsImplicitEulerNewton]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.GetTypeReturnsImplicitEulerNewton]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.GetTypeReturnsImplicitEulerNewton]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:294]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerNewtonTimeIntegratorTest.DiagnosticsPopulatedAfterStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerNewtonTimeIntegratorTest.DiagnosticsPopulatedAfterStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerNewtonTimeIntegratorTest.DiagnosticsPopulatedAfterStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_time_integrator_test.cpp:299]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ColoredFDJacobianTest.DistanceTwoColoringRecoversSingleHopBlockJacobian]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ColoredFDJacobianTest.DistanceTwoColoringRecoversSingleHopBlockJacobian]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ColoredFDJacobianTest.DistanceTwoColoringRecoversSingleHopBlockJacobian]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/colored_fd_jacobian_test.cpp:29]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ColoredFDJacobianTest.ChooseFeasibleEpsFullStateAndElementPredicatesAgree]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ColoredFDJacobianTest.ChooseFeasibleEpsFullStateAndElementPredicatesAgree]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ColoredFDJacobianTest.ChooseFeasibleEpsFullStateAndElementPredicatesAgree]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/colored_fd_jacobian_test.cpp:109]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ColoredFDJacobianTest.ElementLocalVariableFloorResolvesMultiScaleDerivatives]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ColoredFDJacobianTest.ElementLocalVariableFloorResolvesMultiScaleDerivatives]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ColoredFDJacobianTest.ElementLocalVariableFloorResolvesMultiScaleDerivatives]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/colored_fd_jacobian_test.cpp:180]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ShiftedBlockJacobianOperatorTest.MatchesCrsMatrixApplyAndHandlesAlphaBetaAndErrors]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ShiftedBlockJacobianOperatorTest.MatchesCrsMatrixApplyAndHandlesAlphaBetaAndErrors]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ShiftedBlockJacobianOperatorTest.MatchesCrsMatrixApplyAndHandlesAlphaBetaAndErrors]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/colored_fd_jacobian_test.cpp:222]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[KokkosMathStrictFiniteTest.BranchlessIsFiniteStrictHandlesAllIeee754EdgeCases]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=KokkosMathStrictFiniteTest.BranchlessIsFiniteStrictHandlesAllIeee754EdgeCases]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[KokkosMathStrictFiniteTest.BranchlessIsFiniteStrictHandlesAllIeee754EdgeCases]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/colored_fd_jacobian_test.cpp:328]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_jfnk_time_integrator_test.cpp:38]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKTimeIntegratorTest.ConvergesLinearImplicitSystemToTheExactSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKTimeIntegratorTest.ConvergesLinearImplicitSystemToTheExactSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKTimeIntegratorTest.ConvergesLinearImplicitSystemToTheExactSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_jfnk_time_integrator_test.cpp:64]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_jfnk_time_integrator_test.cpp:99]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_jfnk_time_integrator_test.cpp:141]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKTimeIntegratorTest.GetTypeReturnsImplicitEulerJFNK]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKTimeIntegratorTest.GetTypeReturnsImplicitEulerJFNK]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKTimeIntegratorTest.GetTypeReturnsImplicitEulerJFNK]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_jfnk_time_integrator_test.cpp:177]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKTimeIntegratorTest.DiagnosticsPopulatedAfterStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKTimeIntegratorTest.DiagnosticsPopulatedAfterStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKTimeIntegratorTest.DiagnosticsPopulatedAfterStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_jfnk_time_integrator_test.cpp:182]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ImplicitEulerJFNKTimeIntegratorTest.BlockJacobiPreconditionerNeedsFarFewerKrylovIterationsThanUnpreconditionedOnAStiffRing]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ImplicitEulerJFNKTimeIntegratorTest.BlockJacobiPreconditionerNeedsFarFewerKrylovIterationsThanUnpreconditionedOnAStiffRing]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ImplicitEulerJFNKTimeIntegratorTest.BlockJacobiPreconditionerNeedsFarFewerKrylovIterationsThanUnpreconditionedOnAStiffRing]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_jfnk_time_integrator_test.cpp:202]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NewtonBaseFailureTest.ReportsNotConvergedWhenMaxNewtonItersIsExhausted<dgfem::ImplicitEulerNewtonTimeIntegrator>]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NewtonBaseFailureTest/Colored.ReportsNotConvergedWhenMaxNewtonItersIsExhausted]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NewtonBaseFailureTest.ReportsNotConvergedWhenMaxNewtonItersIsExhausted<dgfem::ImplicitEulerNewtonTimeIntegrator>]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_base_failure_test.cpp:72]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NewtonBaseFailureTest.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep<dgfem::ImplicitEulerNewtonTimeIntegrator>]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NewtonBaseFailureTest/Colored.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NewtonBaseFailureTest.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep<dgfem::ImplicitEulerNewtonTimeIntegrator>]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_base_failure_test.cpp:93]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NewtonBaseFailureTest.ReportsNotConvergedWhenMaxNewtonItersIsExhausted<dgfem::ImplicitEulerJFNKTimeIntegrator>]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NewtonBaseFailureTest/JFNK.ReportsNotConvergedWhenMaxNewtonItersIsExhausted]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NewtonBaseFailureTest.ReportsNotConvergedWhenMaxNewtonItersIsExhausted<dgfem::ImplicitEulerJFNKTimeIntegrator>]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_base_failure_test.cpp:72]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NewtonBaseFailureTest.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep<dgfem::ImplicitEulerJFNKTimeIntegrator>]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NewtonBaseFailureTest/JFNK.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NewtonBaseFailureTest.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep<dgfem::ImplicitEulerJFNKTimeIntegrator>]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/implicit_euler_newton_base_failure_test.cpp:93]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSPRKStepRK3Test.ConstantRhsAdvancesStateByExactlyRhsTimesDt]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSPRKStepRK3Test.ConstantRhsAdvancesStateByExactlyRhsTimesDt]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSPRKStepRK3Test.ConstantRhsAdvancesStateByExactlyRhsTimesDt]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/time_stepping_test.cpp:50]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSPRKStepRK3Test.SingleStepMatchesHandDerivedThirdOrderStabilityPolynomial]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSPRKStepRK3Test.SingleStepMatchesHandDerivedThirdOrderStabilityPolynomial]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSPRKStepRK3Test.SingleStepMatchesHandDerivedThirdOrderStabilityPolynomial]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/time_stepping_test.cpp:68]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSPRKStepRK3Test.RepeatedStepsConvergeAtThirdOrder]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSPRKStepRK3Test.RepeatedStepsConvergeAtThirdOrder]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSPRKStepRK3Test.RepeatedStepsConvergeAtThirdOrder]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/time_integration/time_stepping_test.cpp:97]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceAnalysisTest.RecoversExactSecondOrderFromSyntheticSequence]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceAnalysisTest.RecoversExactSecondOrderFromSyntheticSequence]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceAnalysisTest.RecoversExactSecondOrderFromSyntheticSequence]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/convergence_analysis_test.cpp:14]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceAnalysisTest.RecoversExactFirstOrderFromSyntheticSequence]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceAnalysisTest.RecoversExactFirstOrderFromSyntheticSequence]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceAnalysisTest.RecoversExactFirstOrderFromSyntheticSequence]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/convergence_analysis_test.cpp:29]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceAnalysisTest.DetectsIncreasingRateForSuperlinearPRefinementLikeSequence]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceAnalysisTest.DetectsIncreasingRateForSuperlinearPRefinementLikeSequence]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceAnalysisTest.DetectsIncreasingRateForSuperlinearPRefinementLikeSequence]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/convergence_analysis_test.cpp:39]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceAnalysisTest.ThrowsOnMismatchedLengths]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceAnalysisTest.ThrowsOnMismatchedLengths]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceAnalysisTest.ThrowsOnMismatchedLengths]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/convergence_analysis_test.cpp:55]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceAnalysisTest.ThrowsOnTooFewPoints]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceAnalysisTest.ThrowsOnTooFewPoints]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceAnalysisTest.ThrowsOnTooFewPoints]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/convergence_analysis_test.cpp:66]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceAnalysisTest.ThrowsOnNonPositiveError]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceAnalysisTest.ThrowsOnNonPositiveError]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceAnalysisTest.ThrowsOnNonPositiveError]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/convergence_analysis_test.cpp:77]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ConvergenceAnalysisTest.ThrowsOnDuplicateAdjacentParam]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ConvergenceAnalysisTest.ThrowsOnDuplicateAdjacentParam]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ConvergenceAnalysisTest.ThrowsOnDuplicateAdjacentParam]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/convergence_analysis_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WallDistanceTest.MatchesAnalyticChannelDistanceOnQuads]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WallDistanceTest.MatchesAnalyticChannelDistanceOnQuads]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WallDistanceTest.MatchesAnalyticChannelDistanceOnQuads]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/wall_distance_test.cpp:79]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WallDistanceTest.MatchesAnalyticChannelDistanceOnTriangles]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WallDistanceTest.MatchesAnalyticChannelDistanceOnTriangles]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WallDistanceTest.MatchesAnalyticChannelDistanceOnTriangles]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/wall_distance_test.cpp:83]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WallDistanceTest.IsExactlyZeroOnWallFacesAndPositiveOnInflowFaces]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WallDistanceTest.IsExactlyZeroOnWallFacesAndPositiveOnInflowFaces]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WallDistanceTest.IsExactlyZeroOnWallFacesAndPositiveOnInflowFaces]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/wall_distance_test.cpp:87]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WallDistanceTest.PerElementCentroidDistanceAndTagSelection]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WallDistanceTest.PerElementCentroidDistanceAndTagSelection]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WallDistanceTest.PerElementCentroidDistanceAndTagSelection]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/wall_distance_test.cpp:103]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[WallDistanceTest.MeshWithoutWallsIsRejectedByTheField]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=WallDistanceTest.MeshWithoutWallsIsRejectedByTheField]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[WallDistanceTest.MeshWithoutWallsIsRejectedByTheField]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/wall_distance_test.cpp:125]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FlatPlateDiagnostics.GeometricRatioRoundTrip]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FlatPlateDiagnostics.GeometricRatioRoundTrip]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FlatPlateDiagnostics.GeometricRatioRoundTrip]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/flat_plate_diagnostics_test.cpp:15]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FlatPlateDiagnostics.CorrelationAndWallUnits]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FlatPlateDiagnostics.CorrelationAndWallUnits]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FlatPlateDiagnostics.CorrelationAndWallUnits]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/flat_plate_diagnostics_test.cpp:24]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FlatPlateDiagnostics.DragOfAnalyticShearIsExactForFaceAverages]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FlatPlateDiagnostics.DragOfAnalyticShearIsExactForFaceAverages]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FlatPlateDiagnostics.DragOfAnalyticShearIsExactForFaceAverages]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/flat_plate_diagnostics_test.cpp:32]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[StateTransfer.RefinedMeshHigherOrderIsExact]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=StateTransfer.RefinedMeshHigherOrderIsExact]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[StateTransfer.RefinedMeshHigherOrderIsExact]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/state_transfer_test.cpp:137]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[StateTransfer.SameMeshOrderElevationIsExact]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=StateTransfer.SameMeshOrderElevationIsExact]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[StateTransfer.SameMeshOrderElevationIsExact]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/state_transfer_test.cpp:166]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[StateTransfer.SmoothFieldConvergesWithSourceRefinement]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=StateTransfer.SmoothFieldConvergesWithSourceRefinement]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[StateTransfer.SmoothFieldConvergesWithSourceRefinement]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/state_transfer_test.cpp:192]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[StateTransfer.PointOutsideSourceThrows]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=StateTransfer.PointOutsideSourceThrows]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[StateTransfer.PointOutsideSourceThrows]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/diagnostics/state_transfer_test.cpp:225]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.DirichletConstantValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.DirichletConstantValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.DirichletConstantValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:16]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.DirichletFunctionValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.DirichletFunctionValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.DirichletFunctionValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:25]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.NeumannConstantValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.NeumannConstantValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.NeumannConstantValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:34]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.NeumannFunctionValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.NeumannFunctionValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.NeumannFunctionValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:41]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.RobinConstantValueWithAlpha]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.RobinConstantValueWithAlpha]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.RobinConstantValueWithAlpha]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:49]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.RobinFunctionValueWithAlpha]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.RobinFunctionValueWithAlpha]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.RobinFunctionValueWithAlpha]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:58]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.NonRobinTypeWithAlphaThrowsConstantOverload]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.NonRobinTypeWithAlphaThrowsConstantOverload]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.NonRobinTypeWithAlphaThrowsConstantOverload]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:67]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.NonRobinTypeWithAlphaThrowsFunctionOverload]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.NonRobinTypeWithAlphaThrowsFunctionOverload]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.NonRobinTypeWithAlphaThrowsFunctionOverload]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:72]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionTest.NonRobinConstructorsDefaultAlphaToZero]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionTest.NonRobinConstructorsDefaultAlphaToZero]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionTest.NonRobinConstructorsDefaultAlphaToZero]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:78]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionFactoryTest.MakeDirichletBcConstant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionFactoryTest.MakeDirichletBcConstant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionFactoryTest.MakeDirichletBcConstant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:90]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionFactoryTest.MakeDirichletBcFunction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionFactoryTest.MakeDirichletBcFunction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionFactoryTest.MakeDirichletBcFunction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:97]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionFactoryTest.MakeNeumannBcConstant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionFactoryTest.MakeNeumannBcConstant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionFactoryTest.MakeNeumannBcConstant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:104]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionFactoryTest.MakeNeumannBcFunction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionFactoryTest.MakeNeumannBcFunction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionFactoryTest.MakeNeumannBcFunction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:111]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionFactoryTest.MakeRobinBcConstant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionFactoryTest.MakeRobinBcConstant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionFactoryTest.MakeRobinBcConstant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:118]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionFactoryTest.MakeRobinBcFunction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionFactoryTest.MakeRobinBcFunction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionFactoryTest.MakeRobinBcFunction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:126]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionEulerTest.FarFieldConstantValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionEulerTest.FarFieldConstantValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionEulerTest.FarFieldConstantValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:138]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionEulerTest.SlipWallConstantValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionEulerTest.SlipWallConstantValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionEulerTest.SlipWallConstantValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:150]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionEulerTest.NoSlipWallConstantValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionEulerTest.NoSlipWallConstantValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionEulerTest.NoSlipWallConstantValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:160]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionEulerTest.PeriodicConstantValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionEulerTest.PeriodicConstantValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionEulerTest.PeriodicConstantValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:170]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[BoundaryConditionEulerTest.FunctionValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=BoundaryConditionEulerTest.FunctionValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[BoundaryConditionEulerTest.FunctionValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:179]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.TmrRatios]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.TmrRatios]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.TmrRatios]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:228]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.FreestreamInteriorGivesNoJump]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.FreestreamInteriorGivesNoJump]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.FreestreamInteriorGivesNoJump]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:235]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.ObliqueFreestreamGivesNoJump]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.ObliqueFreestreamGivesNoJump]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.ObliqueFreestreamGivesNoJump]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:250]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.PerturbedInteriorKeepsExactTotalsAndInvariant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.PerturbedInteriorKeepsExactTotalsAndInvariant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.PerturbedInteriorKeepsExactTotalsAndInvariant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:270]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.RejectsInvalidConstruction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.RejectsInvalidConstruction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.RejectsInvalidConstruction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:295]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.FreestreamTotalInflowDataMatchesTmrAndPreservesFreestream]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.FreestreamTotalInflowDataMatchesTmrAndPreservesFreestream]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.FreestreamTotalInflowDataMatchesTmrAndPreservesFreestream]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:306]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.FreestreamTotalInflowDataGeneralGasConstant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.FreestreamTotalInflowDataGeneralGasConstant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.FreestreamTotalInflowDataGeneralGasConstant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:333]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.ChokedInflowClampsAtSonicMachOne]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.ChokedInflowClampsAtSonicMachOne]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.ChokedInflowClampsAtSonicMachOne]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:347]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SubsonicInflowTotalTest.SuperStagnationInvariantClampsToStagnation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SubsonicInflowTotalTest.SuperStagnationInvariantClampsToStagnation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SubsonicInflowTotalTest.SuperStagnationInvariantClampsToStagnation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:369]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FarFieldRiemannTest.ConstructsAsPrimitiveFarField]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FarFieldRiemannTest.ConstructsAsPrimitiveFarField]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FarFieldRiemannTest.ConstructsAsPrimitiveFarField]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:420]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FarFieldRiemannTest.FreestreamInteriorGivesFreestream]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FarFieldRiemannTest.FreestreamInteriorGivesFreestream]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FarFieldRiemannTest.FreestreamInteriorGivesFreestream]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:430]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FarFieldRiemannTest.PerturbedInteriorPreservesInvariants]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FarFieldRiemannTest.PerturbedInteriorPreservesInvariants]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FarFieldRiemannTest.PerturbedInteriorPreservesInvariants]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:448]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[FarFieldRiemannTest.SupersonicLimits]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=FarFieldRiemannTest.SupersonicLimits]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[FarFieldRiemannTest.SupersonicLimits]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/boundary/boundary_conditions_test.cpp:475]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.ConstructsZeroInitializedAtGivenSize]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.ConstructsZeroInitializedAtGivenSize]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.ConstructsZeroInitializedAtGivenSize]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:15]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.ImplicitlyConvertsFromVec4]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.ImplicitlyConvertsFromVec4]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.ImplicitlyConvertsFromVec4]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:23]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.Vec4LiteralImplicitlyConvertsWhenPassedToADynVecParameter]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.Vec4LiteralImplicitlyConvertsWhenPassedToADynVecParameter]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.Vec4LiteralImplicitlyConvertsWhenPassedToADynVecParameter]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:32]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.ConstructsFromInitializerList]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.ConstructsFromInitializerList]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.ConstructsFromInitializerList]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:40]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.AdditionAndSubtraction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.AdditionAndSubtraction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.AdditionAndSubtraction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:49]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.ScalarMultiplicationBothOrders]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.ScalarMultiplicationBothOrders]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.ScalarMultiplicationBothOrders]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:61]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.UnaryNegation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.UnaryNegation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.UnaryNegation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:71]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.CompoundAssignment]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.CompoundAssignment]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.CompoundAssignment]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:79]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.DotAndNorm]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.DotAndNorm]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.DotAndNorm]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:96]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.InlineCapacityBoundaryAtEightStaysCorrect]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.InlineCapacityBoundaryAtEightStaysCorrect]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.InlineCapacityBoundaryAtEightStaysCorrect]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:107]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[DynVecTest.SpillsToHeapPastCapacityAndStaysCorrect]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=DynVecTest.SpillsToHeapPastCapacityAndStaysCorrect]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[DynVecTest.SpillsToHeapPastCapacityAndStaysCorrect]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:128]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[KokkosMathTest.InvertDenseInvertsANonDiagonalSPDMatrix]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=KokkosMathTest.InvertDenseInvertsANonDiagonalSPDMatrix]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[KokkosMathTest.InvertDenseInvertsANonDiagonalSPDMatrix]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:176]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[KokkosMathTest.InvertDenseLeavesTheInputUntouched]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=KokkosMathTest.InvertDenseLeavesTheInputUntouched]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[KokkosMathTest.InvertDenseLeavesTheInputUntouched]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/kokkos_math_test.cpp:189]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.CreateRectangularMeshTriangles]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.CreateRectangularMeshTriangles]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.CreateRectangularMeshTriangles]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:24]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.SingleElementMeshHasNoInteriorFaces]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.SingleElementMeshHasNoInteriorFaces]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.SingleElementMeshHasNoInteriorFaces]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:48]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.SetPeriodicBoundariesPairsLeftRightFaces]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.SetPeriodicBoundariesPairsLeftRightFaces]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.SetPeriodicBoundariesPairsLeftRightFaces]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:65]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.SetPeriodicBoundariesThrowsOnUnknownTag]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.SetPeriodicBoundariesThrowsOnUnknownTag]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.SetPeriodicBoundariesThrowsOnUnknownTag]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:99]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.CreateRectangularMeshQuads]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.CreateRectangularMeshQuads]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.CreateRectangularMeshQuads]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:108]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.CreateEulerMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.CreateEulerMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.CreateEulerMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:144]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.CreateCustomDomainMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.CreateCustomDomainMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.CreateCustomDomainMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:168]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationFixture.BoundaryTagsExist]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationFixture.BoundaryTagsExist]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationFixture.BoundaryTagsExist]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:185]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationUtilsTest.FindReferenceCoordsQuadCenter]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationUtilsTest.FindReferenceCoordsQuadCenter]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationUtilsTest.FindReferenceCoordsQuadCenter]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:213]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationUtilsTest.FindReferenceCoordsQuadCorners]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationUtilsTest.FindReferenceCoordsQuadCorners]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationUtilsTest.FindReferenceCoordsQuadCorners]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:231]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationUtilsTest.FindReferenceCoordsQuadEdges]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationUtilsTest.FindReferenceCoordsQuadEdges]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationUtilsTest.FindReferenceCoordsQuadEdges]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:258]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationUtilsTest.FindReferenceCoordsOutsideElement]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationUtilsTest.FindReferenceCoordsOutsideElement]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationUtilsTest.FindReferenceCoordsOutsideElement]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:285]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationUtilsTest.FindReferenceCoordsTriangle]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationUtilsTest.FindReferenceCoordsTriangle]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationUtilsTest.FindReferenceCoordsTriangle]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:299]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[MeshCreationUtilsTest.FindReferenceCoordsNonStandardQuad]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=MeshCreationUtilsTest.FindReferenceCoordsNonStandardQuad]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[MeshCreationUtilsTest.FindReferenceCoordsNonStandardQuad]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/mesh_creation_test.cpp:317]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[VTKWriterTest.WriteMeshOnly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=VTKWriterTest.WriteMeshOnly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[VTKWriterTest.WriteMeshOnly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/vtk_writer_test.cpp:38]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[VTKWriterTest.WriteSimpleTriangleSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=VTKWriterTest.WriteSimpleTriangleSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[VTKWriterTest.WriteSimpleTriangleSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/vtk_writer_test.cpp:48]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[VTKWriterTest.WriteQuadSolution]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=VTKWriterTest.WriteQuadSolution]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[VTKWriterTest.WriteQuadSolution]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/vtk_writer_test.cpp:73]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GMSHVTKWriterTest.WriteWithAnalyticalComparison]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GMSHVTKWriterTest.WriteWithAnalyticalComparison]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GMSHVTKWriterTest.WriteWithAnalyticalComparison]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/gmsh_vtk_writer_test.cpp:68]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GMSHVTKWriterTest.MultiVariableOutput]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GMSHVTKWriterTest.MultiVariableOutput]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GMSHVTKWriterTest.MultiVariableOutput]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/gmsh_vtk_writer_test.cpp:129]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.CtorThrowsRuntimeErrorOnNonexistentPath]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.CtorThrowsRuntimeErrorOnNonexistentPath]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.CtorThrowsRuntimeErrorOnNonexistentPath]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:55]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.CtorSucceedsOnValidFixture]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.CtorSucceedsOnValidFixture]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.CtorSucceedsOnValidFixture]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:59]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.RequireReturnsIntValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.RequireReturnsIntValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.RequireReturnsIntValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:63]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.RequireReturnsDoubleValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.RequireReturnsDoubleValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.RequireReturnsDoubleValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:68]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.RequireReturnsStringValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.RequireReturnsStringValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.RequireReturnsStringValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:73]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.RequireReturnsBoolValue]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.RequireReturnsBoolValue]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.RequireReturnsBoolValue]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:78]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.RequireThrowsRuntimeErrorWhenKeyMissing]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.RequireThrowsRuntimeErrorWhenKeyMissing]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.RequireThrowsRuntimeErrorWhenKeyMissing]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:83]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.RequireThrowsRuntimeErrorWhenTypeMismatches]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.RequireThrowsRuntimeErrorWhenTypeMismatches]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.RequireThrowsRuntimeErrorWhenTypeMismatches]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.GetReturnsActualValueWhenPresent]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.GetReturnsActualValueWhenPresent]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.GetReturnsActualValueWhenPresent]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:95]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.GetReturnsFallbackWhenKeyMissing]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.GetReturnsFallbackWhenKeyMissing]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.GetReturnsFallbackWhenKeyMissing]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:100]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.HasSectionTrueForExistingSection]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.HasSectionTrueForExistingSection]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.HasSectionTrueForExistingSection]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:105]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.HasSectionFalseForNonexistentSection]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.HasSectionFalseForNonexistentSection]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.HasSectionFalseForNonexistentSection]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:111]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[YamlConfigTest.MultiSectionAccessReadsCorrectSection]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=YamlConfigTest.MultiSectionAccessReadsCorrectSection]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[YamlConfigTest.MultiSectionAccessReadsCorrectSection]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:116]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ResolveConfigPathTest.ReturnsDefaultWhenNoArgvOverride]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ResolveConfigPathTest.ReturnsDefaultWhenNoArgvOverride]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ResolveConfigPathTest.ReturnsDefaultWhenNoArgvOverride]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:121]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ResolveConfigPathTest.ReturnsArgvOverrideWhenProvided]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ResolveConfigPathTest.ReturnsArgvOverrideWhenProvided]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ResolveConfigPathTest.ReturnsArgvOverrideWhenProvided]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/yaml_config_test.cpp:128]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TmrBumpGeometry.HeightIsZeroOutsideAndPeaksAtCentre]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TmrBumpGeometry.HeightIsZeroOutsideAndPeaksAtCentre]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TmrBumpGeometry.HeightIsZeroOutsideAndPeaksAtCentre]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/tmr_bump_geometry_test.cpp:10]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[TmrBumpGeometry.GeometricRatioReproducesLengthAndFirstCell]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=TmrBumpGeometry.GeometricRatioReproducesLengthAndFirstCell]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[TmrBumpGeometry.GeometricRatioReproducesLengthAndFirstCell]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/utils/tmr_bump_geometry_test.cpp:21]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NumericFloorsTest.ValuesAndRelationshipsAreLockedToDocumentedSafetyTuning]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NumericFloorsTest.ValuesAndRelationshipsAreLockedToDocumentedSafetyTuning]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NumericFloorsTest.ValuesAndRelationshipsAreLockedToDocumentedSafetyTuning]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/numeric_floors_test.cpp:22]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NumericFloorsTest.DensityFloorKeepsViscousResidualFiniteAtExactVacuumDensity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NumericFloorsTest.DensityFloorKeepsViscousResidualFiniteAtExactVacuumDensity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NumericFloorsTest.DensityFloorKeepsViscousResidualFiniteAtExactVacuumDensity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/numeric_floors_test.cpp:30]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[NumericFloorsTest.MeshSizeFloorClampsLaplacePenaltyParameterAtDegenerateElementSize]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=NumericFloorsTest.MeshSizeFloorClampsLaplacePenaltyParameterAtDegenerateElementSize]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[NumericFloorsTest.MeshSizeFloorClampsLaplacePenaltyParameterAtDegenerateElementSize]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/numeric_floors_test.cpp:55]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerBoundaryConventionTest.FarFieldReadsPrimitiveStateAndPreservesFreestream]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerBoundaryConventionTest.FarFieldReadsPrimitiveStateAndPreservesFreestream]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerBoundaryConventionTest.FarFieldReadsPrimitiveStateAndPreservesFreestream]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/euler_boundary_convention_test.cpp:90]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerBoundaryConventionTest.FarFieldFunctionFormReadsPrimitiveState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerBoundaryConventionTest.FarFieldFunctionFormReadsPrimitiveState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerBoundaryConventionTest.FarFieldFunctionFormReadsPrimitiveState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/euler_boundary_convention_test.cpp:96]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerBoundaryConventionTest.NoSlipWallReadsPrimitiveWallVelocity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerBoundaryConventionTest.NoSlipWallReadsPrimitiveWallVelocity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerBoundaryConventionTest.NoSlipWallReadsPrimitiveWallVelocity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/euler_boundary_convention_test.cpp:103]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerBoundaryConventionTest.OutflowReadsPrimitiveBackPressure]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerBoundaryConventionTest.OutflowReadsPrimitiveBackPressure]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerBoundaryConventionTest.OutflowReadsPrimitiveBackPressure]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/euler_boundary_convention_test.cpp:112]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerBoundaryConventionTest.SlipWallPreservesFluidAtRest]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerBoundaryConventionTest.SlipWallPreservesFluidAtRest]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerBoundaryConventionTest.SlipWallPreservesFluidAtRest]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/euler_boundary_convention_test.cpp:119]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerRusanovFluxTest.NegativePressureTraceThrowsClearError]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerRusanovFluxTest.NegativePressureTraceThrowsClearError]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerRusanovFluxTest.NegativePressureTraceThrowsClearError]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/euler_boundary_convention_test.cpp:129]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[EulerRusanovFluxTest.NonPositiveDensityTraceThrowsClearError]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=EulerRusanovFluxTest.NonPositiveDensityTraceThrowsClearError]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[EulerRusanovFluxTest.NonPositiveDensityTraceThrowsClearError]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/euler_boundary_convention_test.cpp:147]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidConstruction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidConstruction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidConstruction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:52]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidDiffusionAtAssembly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidDiffusionAtAssembly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidDiffusionAtAssembly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:62]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.VolumeDiffusionScalesWithCoefficient]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.VolumeDiffusionScalesWithCoefficient]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.VolumeDiffusionScalesWithCoefficient]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:70]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.VariableDiffusionIsEvaluatedAtQuadraturePoints]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.VariableDiffusionIsEvaluatedAtQuadraturePoints]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.VariableDiffusionIsEvaluatedAtQuadraturePoints]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:89]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.InteriorDiffusionFaceCancelsForConstantState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.InteriorDiffusionFaceCancelsForConstantState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.InteriorDiffusionFaceCancelsForConstantState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:110]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.NeumannBoundaryAddsFluxWithoutPenaltyMatrix]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.NeumannBoundaryAddsFluxWithoutPenaltyMatrix]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.NeumannBoundaryAddsFluxWithoutPenaltyMatrix]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:130]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.DirichletBoundaryProducesSIPGMatrixAndRhs]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.DirichletBoundaryProducesSIPGMatrixAndRhs]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.DirichletBoundaryProducesSIPGMatrixAndRhs]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:141]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.AssemblesThroughGenericTimeDependentPath]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.AssemblesThroughGenericTimeDependentPath]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.AssemblesThroughGenericTimeDependentPath]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:151]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.GenericSourceHookMatchesMappedPhysicalQuadrature]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.GenericSourceHookMatchesMappedPhysicalQuadrature]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.GenericSourceHookMatchesMappedPhysicalQuadrature]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:170]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.MeshNeumannBoundaryOverridesDefaultDirichlet]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.MeshNeumannBoundaryOverridesDefaultDirichlet]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.MeshNeumannBoundaryOverridesDefaultDirichlet]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:188]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ScalarAdvectionDiffusionWeakFormulationTest.MeshRobinBoundaryAddsReactionMatrix]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ScalarAdvectionDiffusionWeakFormulationTest.MeshRobinBoundaryAddsReactionMatrix]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ScalarAdvectionDiffusionWeakFormulationTest.MeshRobinBoundaryAddsReactionMatrix]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp:212]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.EvaluatesFiniteBlendedCoefficientsAndSources]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.EvaluatesFiniteBlendedCoefficientsAndSources]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.EvaluatesFiniteBlendedCoefficientsAndSources]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:30]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.ProductionLimiterBoundsKProduction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.ProductionLimiterBoundsKProduction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.ProductionLimiterBoundsKProduction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:44]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.ZeroGradientsRemoveCrossDiffusion]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.ZeroGradientsRemoveCrossDiffusion]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.ZeroGradientsRemoveCrossDiffusion]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:54]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.RejectsNonAdmissibleInputs]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.RejectsNonAdmissibleInputs]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.RejectsNonAdmissibleInputs]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:64]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.TmrSstConstantsArePinned]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.TmrSstConstantsArePinned]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.TmrSstConstantsArePinned]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.BlendedGammaUsesComputedInnerAndOuterValues]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.BlendedGammaUsesComputedInnerAndOuterValues]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.BlendedGammaUsesComputedInnerAndOuterValues]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:109]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.ProductionBelowTwentyBetaStarIsNotLimited]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.ProductionBelowTwentyBetaStarIsNotLimited]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.ProductionBelowTwentyBetaStarIsNotLimited]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:142]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.ProductionAboveTwentyBetaStarIsCappedInKEquation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.ProductionAboveTwentyBetaStarIsCappedInKEquation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.ProductionAboveTwentyBetaStarIsCappedInKEquation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:152]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.OmegaProductionUsesUnlimitedProduction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.OmegaProductionUsesUnlimitedProduction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.OmegaProductionUsesUnlimitedProduction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:164]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SstProductionIncludesDilatationTerms]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SstProductionIncludesDilatationTerms]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SstProductionIncludesDilatationTerms]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:180]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SstVmUsesVorticityProduction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SstVmUsesVorticityProduction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SstVmUsesVorticityProduction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:203]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.ProductionFormsAgreeInPureShear]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.ProductionFormsAgreeInPureShear]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.ProductionFormsAgreeInPureShear]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:227]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.NegativeKIsClippedInsideTheClosureAndCounted]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.NegativeKIsClippedInsideTheClosureAndCounted]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.NegativeKIsClippedInsideTheClosureAndCounted]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:241]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.CountsProductionLimiterActivationsAndResets]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.CountsProductionLimiterActivationsAndResets]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.CountsProductionLimiterActivationsAndResets]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:275]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SmoothKClipMatchesHardClipAwayFromZeroAndIsDifferentiable]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SmoothKClipMatchesHardClipAwayFromZeroAndIsDifferentiable]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SmoothKClipMatchesHardClipAwayFromZeroAndIsDifferentiable]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:300]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SwitchSmoothingIsExactAwayFromSwitchesAndSmoothAcrossThem]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SwitchSmoothingIsExactAwayFromSwitchesAndSmoothAcrossThem]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SwitchSmoothingIsExactAwayFromSwitchesAndSmoothAcrossThem]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:338]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SwitchSmoothingKeepsF1AtTheCrossDiffusionFloor]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SwitchSmoothingKeepsF1AtTheCrossDiffusionFloor]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SwitchSmoothingKeepsF1AtTheCrossDiffusionFloor]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:375]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.ZeroSwitchSmoothingIsBitIdenticalToDefault]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.ZeroSwitchSmoothingIsBitIdenticalToDefault]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.ZeroSwitchSmoothingIsBitIdenticalToDefault]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:411]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SaNegKPlusIsC1AnalyticallyAndNumerically]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SaNegKPlusIsC1AnalyticallyAndNumerically]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SaNegKPlusIsC1AnalyticallyAndNumerically]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:444]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.NegativeKOptionParsingAndDefaults]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.NegativeKOptionParsingAndDefaults]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.NegativeKOptionParsingAndDefaults]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:499]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SaNegStyleIsBitIdenticalToClipForKAboveDelta]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SaNegStyleIsBitIdenticalToClipForKAboveDelta]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SaNegStyleIsBitIdenticalToClipForKAboveDelta]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:535]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SaNegStyleNegativeKIsLinearAndRestoring]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SaNegStyleNegativeKIsLinearAndRestoring]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SaNegStyleNegativeKIsLinearAndRestoring]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:563]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SaNegStyleClosureIsC1ThroughZeroAndDelta]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SaNegStyleClosureIsC1ThroughZeroAndDelta]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SaNegStyleClosureIsC1ThroughZeroAndDelta]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:594]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SaNegStyleCrossDiffusionFloorKeepsWallF1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SaNegStyleCrossDiffusionFloorKeepsWallF1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SaNegStyleCrossDiffusionFloorKeepsWallF1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:620]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.SaNegStyleF1NearZeroKWithOrdinaryCrossDiffusion]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.SaNegStyleF1NearZeroKWithOrdinaryCrossDiffusion]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.SaNegStyleF1NearZeroKWithOrdinaryCrossDiffusion]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:670]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanModelTest.EvaluateFaceCoefficientsMatchesFullEvaluationBitwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanModelTest.EvaluateFaceCoefficientsMatchesFullEvaluationBitwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanModelTest.EvaluateFaceCoefficientsMatchesFullEvaluationBitwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_model_test.cpp:716]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.Cw1MatchesDefinition]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.Cw1MatchesDefinition]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.Cw1MatchesDefinition]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:51]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.Fv1IsHalfAtChiEqualCv1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.Fv1IsHalfAtChiEqualCv1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.Fv1IsHalfAtChiEqualCv1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:56]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.EddyViscosityZeroForNegativeNuTilde]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.EddyViscosityZeroForNegativeNuTilde]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.EddyViscosityZeroForNegativeNuTilde]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:68]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.DiffusionCoefficientContinuousAcrossZero]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.DiffusionCoefficientContinuousAcrossZero]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.DiffusionCoefficientContinuousAcrossZero]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:75]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.NegativeBranchSourceMatchesHandFormula]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.NegativeBranchSourceMatchesHandFormula]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.NegativeBranchSourceMatchesHandFormula]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:91]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.PositiveBranchNormalSTilde]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.PositiveBranchNormalSTilde]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.PositiveBranchNormalSTilde]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:114]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.PositiveBranchModifiedSTilde]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.PositiveBranchModifiedSTilde]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.PositiveBranchModifiedSTilde]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:126]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.RIsClippedAtTen]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.RIsClippedAtTen]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.RIsClippedAtTen]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:137]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.FiniteAtZeroWallDistanceAndZeroNuTilde]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.FiniteAtZeroWallDistanceAndZeroNuTilde]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.FiniteAtZeroWallDistanceAndZeroNuTilde]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:158]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModel.Ft2ReducesProductionWhenEnabled]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModel.Ft2ReducesProductionWhenEnabled]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModel.Ft2ReducesProductionWhenEnabled]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_model_test.cpp:181]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegFreestreamTest.UniformFreeStreamGivesZeroAssembledResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegFreestreamTest.UniformFreeStreamGivesZeroAssembledResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegFreestreamTest.UniformFreeStreamGivesZeroAssembledResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_freestream_test.cpp:44]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegFreestreamTest.BodyForceAddsWeightedForceAndWorkToResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegFreestreamTest.BodyForceAddsWeightedForceAndWorkToResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegFreestreamTest.BodyForceAddsWeightedForceAndWorkToResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_freestream_test.cpp:107]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_freestream_test.cpp:222]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_freestream_test.cpp:323]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_freestream_test.cpp:441]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_freestream_test.cpp:482]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegModelTest.FaceCoefficientsMatchFullModelEvaluateBitwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegModelTest.FaceCoefficientsMatchFullModelEvaluateBitwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegModelTest.FaceCoefficientsMatchFullModelEvaluateBitwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_freestream_test.cpp:543]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegManufacturedSolution.PositiveFamilyMatchesProductionClosure]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegManufacturedSolution.PositiveFamilyMatchesProductionClosure]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegManufacturedSolution.PositiveFamilyMatchesProductionClosure]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_manufactured_solution_test.cpp:111]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegManufacturedSolution.CrossingFamilyMatchesProductionClosure]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegManufacturedSolution.CrossingFamilyMatchesProductionClosure]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegManufacturedSolution.CrossingFamilyMatchesProductionClosure]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_manufactured_solution_test.cpp:115]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SANegManufacturedSolution.ForcingBalancesProjectedResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SANegManufacturedSolution.ForcingBalancesProjectedResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SANegManufacturedSolution.ForcingBalancesProjectedResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_neg_manufactured_solution_test.cpp:120]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.DefaultsAreOff]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.DefaultsAreOff]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.DefaultsAreOff]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:70]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.CompZeroForUniformFlow]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.CompZeroForUniformFlow]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.CompZeroForUniformFlow]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:84]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.CompMatchesHandFormula]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.CompMatchesHandFormula]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.CompMatchesHandFormula]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:92]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.CompRequiresPositiveSoundSpeed]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.CompRequiresPositiveSoundSpeed]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.CompRequiresPositiveSoundSpeed]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:106]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.QcrZeroRotationLeavesStressUnchanged]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.QcrZeroRotationLeavesStressUnchanged]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.QcrZeroRotationLeavesStressUnchanged]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:110]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.QcrSimpleShearByHand]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.QcrSimpleShearByHand]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.QcrSimpleShearByHand]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:124]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.QcrMatchesIndexReferenceGeneralGradient]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.QcrMatchesIndexReferenceGeneralGradient]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.QcrMatchesIndexReferenceGeneralGradient]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:137]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SAVariants.QcrLinearInPassedGradientWithFrozenRotation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SAVariants.QcrLinearInPassedGradientWithFrozenRotation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SAVariants.QcrLinearInPassedGradientWithFrozenRotation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sa_variants_test.cpp:150]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTStateLayoutTest.PacksAndUnpacksTheDocumentedSixVariableState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTStateLayoutTest.PacksAndUnpacksTheDocumentedSixVariableState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTStateLayoutTest.PacksAndUnpacksTheDocumentedSixVariableState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_state_layout_test.cpp:11]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTStateLayoutTest.ConvertsTurbulenceVariablesAndPressureWithoutChangingMeanEnergy]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTStateLayoutTest.ConvertsTurbulenceVariablesAndPressureWithoutChangingMeanEnergy]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTStateLayoutTest.ConvertsTurbulenceVariablesAndPressureWithoutChangingMeanEnergy]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_state_layout_test.cpp:27]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTStateLayoutTest.RejectsWrongWidthAndNonAdmissibleStates]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTStateLayoutTest.RejectsWrongWidthAndNonAdmissibleStates]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTStateLayoutTest.RejectsWrongWidthAndNonAdmissibleStates]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_state_layout_test.cpp:35]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTStateLayoutTest.ExtendsAValidatedMeanStateWithPositiveTurbulenceVariables]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTStateLayoutTest.ExtendsAValidatedMeanStateWithPositiveTurbulenceVariables]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTStateLayoutTest.ExtendsAValidatedMeanStateWithPositiveTurbulenceVariables]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_state_layout_test.cpp:50]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTStateLayoutTest.D7AcceptsZeroAndSlightlyNegativeTurbulentKineticEnergy]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTStateLayoutTest.D7AcceptsZeroAndSlightlyNegativeTurbulentKineticEnergy]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTStateLayoutTest.D7AcceptsZeroAndSlightlyNegativeTurbulentKineticEnergy]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_state_layout_test.cpp:61]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTStateLayoutTest.LogOmegaPathAcceptsAnyFiniteLogOmegaBelowTheOverflowBound]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTStateLayoutTest.LogOmegaPathAcceptsAnyFiniteLogOmegaBelowTheOverflowBound]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTStateLayoutTest.LogOmegaPathAcceptsAnyFiniteLogOmegaBelowTheOverflowBound]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_state_layout_test.cpp:74]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.SourceOnlyVolumeResidualUsesBothSSTEquations]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.SourceOnlyVolumeResidualUsesBothSSTEquations]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.SourceOnlyVolumeResidualUsesBothSSTEquations]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:40]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.DensityWeightedMassIsSymmetricAndPositive]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.DensityWeightedMassIsSymmetricAndPositive]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.DensityWeightedMassIsSymmetricAndPositive]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:56]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.CrossDiffusionChangesOmegaResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.CrossDiffusionChangesOmegaResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.CrossDiffusionChangesOmegaResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:66]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.RejectsInvalidReconstructedTurbulenceState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.RejectsInvalidReconstructedTurbulenceState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.RejectsInvalidReconstructedTurbulenceState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.NegativeReconstructedKIsClippedAndCounted]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.NegativeReconstructedKIsClippedAndCounted]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.NegativeReconstructedKIsClippedAndCounted]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:102]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.InteriorFaceConservesConstantTransportState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.InteriorFaceConservesConstantTransportState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.InteriorFaceConservesConstantTransportState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:124]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.DirichletBoundaryPreservesMatchingConstantState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.DirichletBoundaryPreservesMatchingConstantState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.DirichletBoundaryPreservesMatchingConstantState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:151]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanTransportTest.NeumannBoundaryUsesDiffusiveFluxAndRobinAddsReaction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanTransportTest.NeumannBoundaryUsesDiffusiveFluxAndRobinAddsReaction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanTransportTest.NeumannBoundaryUsesDiffusiveFluxAndRobinAddsReaction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_transport_test.cpp:171]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.InspectsAllQuadraturePointsAndReportsMinima]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.InspectsAllQuadraturePointsAndReportsMinima]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.InspectsAllQuadraturePointsAndReportsMinima]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:55]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.DetectsInvalidReconstructedQuadratureState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.DetectsInvalidReconstructedQuadratureState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.DetectsInvalidReconstructedQuadratureState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:69]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.RejectsNonFiniteStateInReleaseSafePath]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.RejectsNonFiniteStateInReleaseSafePath]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.RejectsNonFiniteStateInReleaseSafePath]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.ComputesAConservativeStepFraction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.ComputesAConservativeStepFraction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.ComputesAConservativeStepFraction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:98]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.ValidatesOptionsAndCoefficientDimensions]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.ValidatesOptionsAndCoefficientDimensions]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.ValidatesOptionsAndCoefficientDimensions]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:118]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.RejectsStateThatIsAdmissibleInVolumeButNegativeAtAFaceTrace]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.RejectsStateThatIsAdmissibleInVolumeButNegativeAtAFaceTrace]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.RejectsStateThatIsAdmissibleInVolumeButNegativeAtAFaceTrace]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:157]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.D7AcceptsNegativeKAndDoesNotLimitTheStepOnK]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.D7AcceptsNegativeKAndDoesNotLimitTheStepOnK]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.D7AcceptsNegativeKAndDoesNotLimitTheStepOnK]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:197]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.LogOmegaPathHasNoOmegaFloorAndRejectsOverflow]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.LogOmegaPathHasNoOmegaFloorAndRejectsOverflow]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.LogOmegaPathHasNoOmegaFloorAndRejectsOverflow]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:219]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTAdmissibilityTest.NewtonLogOmegaTrustRegionLimitsOneDecade]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTAdmissibilityTest.NewtonLogOmegaTrustRegionLimitsOneDecade]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTAdmissibilityTest.NewtonLogOmegaTrustRegionLimitsOneDecade]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_admissibility_test.cpp:244]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanSolverTest.ComputesMassInvertedSourceRhsForBothVariables]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanSolverTest.ComputesMassInvertedSourceRhsForBothVariables]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanSolverTest.ComputesMassInvertedSourceRhsForBothVariables]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_solver_test.cpp:54]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanSolverTest.SourceOnlyRhsMatchesFrozenMeanEvaluator]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanSolverTest.SourceOnlyRhsMatchesFrozenMeanEvaluator]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanSolverTest.SourceOnlyRhsMatchesFrozenMeanEvaluator]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_solver_test.cpp:64]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanSolverTest.SSPRKAdvanceRetainsPositiveTurbulenceState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanSolverTest.SSPRKAdvanceRetainsPositiveTurbulenceState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanSolverTest.SSPRKAdvanceRetainsPositiveTurbulenceState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_solver_test.cpp:83]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanSolverTest.PointImplicitAdvanceRetainsPositiveTurbulenceState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanSolverTest.PointImplicitAdvanceRetainsPositiveTurbulenceState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanSolverTest.PointImplicitAdvanceRetainsPositiveTurbulenceState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_solver_test.cpp:95]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanSolverTest.MaxAdmissibleStepChecksOmegaFaceTraces]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanSolverTest.MaxAdmissibleStepChecksOmegaFaceTraces]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanSolverTest.MaxAdmissibleStepChecksOmegaFaceTraces]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_solver_test.cpp:126]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanSolverTest.NegativeKIsAcceptedClippedAndCounted]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanSolverTest.NegativeKIsAcceptedClippedAndCounted]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanSolverTest.NegativeKIsAcceptedClippedAndCounted]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_solver_test.cpp:154]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFrozenMeanSolverTest.StepControlStatsCountLimiterAndStepFraction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFrozenMeanSolverTest.StepControlStatsCountLimiterAndStepFraction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFrozenMeanSolverTest.StepControlStatsCountLimiterAndStepFraction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_frozen_mean_solver_test.cpp:185]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.KeepsTheMeanResidualOnTheExistingFourStatePath]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.KeepsTheMeanResidualOnTheExistingFourStatePath]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.KeepsTheMeanResidualOnTheExistingFourStatePath]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:96]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.BodyForceAddsMomentumAndItsWorkToTheMeanEquationsOnly]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.BodyForceAddsMomentumAndItsWorkToTheMeanEquationsOnly]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.BodyForceAddsMomentumAndItsWorkToTheMeanEquationsOnly]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:122]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.NonuniformMeanFlowActivatesTurbulentStressAndHeatFlux]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.NonuniformMeanFlowActivatesTurbulentStressAndHeatFlux]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.NonuniformMeanFlowActivatesTurbulentStressAndHeatFlux]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:167]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.ZeroTurbulentFluxScaleRecoversTheLaminarMeanResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.ZeroTurbulentFluxScaleRecoversTheLaminarMeanResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.ZeroTurbulentFluxScaleRecoversTheLaminarMeanResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:202]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.ConservesInteriorTurbulenceFluxForAConstantState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.ConservesInteriorTurbulenceFluxForAConstantState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.ConservesInteriorTurbulenceFluxForAConstantState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:232]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.MatchingBoundaryDataHasNoBoundaryResidualForAConstantState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.MatchingBoundaryDataHasNoBoundaryResidualForAConstantState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.MatchingBoundaryDataHasNoBoundaryResidualForAConstantState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:253]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.SourceUsesTheEvaluatorConservativeUnitsWithoutAnExtraDensity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.SourceUsesTheEvaluatorConservativeUnitsWithoutAnExtraDensity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.SourceUsesTheEvaluatorConservativeUnitsWithoutAnExtraDensity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:269]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.GenericAssemblerAllocatesSixStateResidualsAndOrdinaryMassBlocks]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.GenericAssemblerAllocatesSixStateResidualsAndOrdinaryMassBlocks]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.GenericAssemblerAllocatesSixStateResidualsAndOrdinaryMassBlocks]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:296]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.RejectsAnInadmissibleReconstructedState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.RejectsAnInadmissibleReconstructedState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.RejectsAnInadmissibleReconstructedState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:316]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.D7SlightlyNegativeKGivesAFiniteResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.D7SlightlyNegativeKGivesAFiniteResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.D7SlightlyNegativeKGivesAFiniteResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:330]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.PointImplicitDiagonalMatchesFiniteDifferenceDestructionDerivative]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.PointImplicitDiagonalMatchesFiniteDifferenceDestructionDerivative]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.PointImplicitDiagonalMatchesFiniteDifferenceDestructionDerivative]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:378]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.RequiresAnExplicitWallDistanceField]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.RequiresAnExplicitWallDistanceField]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.RequiresAnExplicitWallDistanceField]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:419]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.WallFaceWithZeroDistanceEvaluatesWithTheDocumentedFloor]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.WallFaceWithZeroDistanceEvaluatesWithTheDocumentedFloor]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.WallFaceWithZeroDistanceEvaluatesWithTheDocumentedFloor]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:433]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.ProductionFormSwitchAndDilatationReachTheResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.ProductionFormSwitchAndDilatationReachTheResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.ProductionFormSwitchAndDilatationReachTheResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:480]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.TurbulentMeanFlowOperatorIsSymmetricAtRest]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.TurbulentMeanFlowOperatorIsSymmetricAtRest]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.TurbulentMeanFlowOperatorIsSymmetricAtRest]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:624]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.AdiabaticWallCarriesNoTurbulentEnergyFlux]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.AdiabaticWallCarriesNoTurbulentEnergyFlux]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.AdiabaticWallCarriesNoTurbulentEnergyFlux]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:699]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.IsothermalWallTurbulentEnergyPenaltyTargetsWallTemperature]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.IsothermalWallTurbulentEnergyPenaltyTargetsWallTemperature]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.IsothermalWallTurbulentEnergyPenaltyTargetsWallTemperature]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:731]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.TurbulentFaceTermsIgnoreEntropyDirectionJump]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.TurbulentFaceTermsIgnoreEntropyDirectionJump]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.TurbulentFaceTermsIgnoreEntropyDirectionJump]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:804]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.FrozenUniformEddyViscosityMatchesLaminarWithEffectiveViscosity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.FrozenUniformEddyViscosityMatchesLaminarWithEffectiveViscosity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.FrozenUniformEddyViscosityMatchesLaminarWithEffectiveViscosity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:865]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.MovingAdiabaticWallTurbulentPenaltyDoesWorkAtTheWallVelocity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.MovingAdiabaticWallTurbulentPenaltyDoesWorkAtTheWallVelocity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.MovingAdiabaticWallTurbulentPenaltyDoesWorkAtTheWallVelocity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:972]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.FrozenEddyViscositySteadySolveMatchesLaminarOnGradedMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.FrozenEddyViscositySteadySolveMatchesLaminarOnGradedMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.FrozenEddyViscositySteadySolveMatchesLaminarOnGradedMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:1002]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.ChannelPointDataShearIncludesTheLaminarCrossDerivative]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.ChannelPointDataShearIncludesTheLaminarCrossDerivative]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.ChannelPointDataShearIncludesTheLaminarCrossDerivative]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:1029]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledResidualTest.ThreadedAssemblyMatchesSerialLoopBitwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledResidualTest.ThreadedAssemblyMatchesSerialLoopBitwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledResidualTest.ThreadedAssemblyMatchesSerialLoopBitwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_residual_test.cpp:1047]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.UsesOrdinarySixComponentMassAndReturnsACompleteRhs]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.UsesOrdinarySixComponentMassAndReturnsACompleteRhs]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.UsesOrdinarySixComponentMassAndReturnsACompleteRhs]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:71]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.SSPRKAndPointImplicitAdvancePreserveAdmissibility]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.SSPRKAndPointImplicitAdvancePreserveAdmissibility]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.SSPRKAndPointImplicitAdvancePreserveAdmissibility]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:84]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.NewtonAdvancePreservesAdmissibilityAndRecordsStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.NewtonAdvancePreservesAdmissibilityAndRecordsStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.NewtonAdvancePreservesAdmissibilityAndRecordsStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:97]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.ComputesAPhysicalStepFractionForANegativeTurbulenceUpdate]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.ComputesAPhysicalStepFractionForANegativeTurbulenceUpdate]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.ComputesAPhysicalStepFractionForANegativeTurbulenceUpdate]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:112]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.FiniteDifferenceFeasibilityIsElementLocalAndMatchesTheGlobalStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.FiniteDifferenceFeasibilityIsElementLocalAndMatchesTheGlobalStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.FiniteDifferenceFeasibilityIsElementLocalAndMatchesTheGlobalStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:126]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.StableStepMatchesTheAdvectiveViscousAndSourceRateFormula]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.StableStepMatchesTheAdvectiveViscousAndSourceRateFormula]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.StableStepMatchesTheAdvectiveViscousAndSourceRateFormula]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:156]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.StableStepShrinksWithTheEddyViscosity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.StableStepShrinksWithTheEddyViscosity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.StableStepShrinksWithTheEddyViscosity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:201]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.StepControlStatsCountStepsClosureAndStepFraction]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.StepControlStatsCountStepsClosureAndStepFraction]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.StepControlStatsCountStepsClosureAndStepFraction]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:215]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.PseudoTransientSteadySolveConvergesWithTheLocalLogOmegaTrustRegion]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.PseudoTransientSteadySolveConvergesWithTheLocalLogOmegaTrustRegion]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.PseudoTransientSteadySolveConvergesWithTheLocalLogOmegaTrustRegion]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:246]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCoupledSolverTest.TurbulentKineticEnergyScaleIsFlooredByTheMeanKineticEnergy]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCoupledSolverTest.TurbulentKineticEnergyScaleIsFlooredByTheMeanKineticEnergy]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCoupledSolverTest.TurbulentKineticEnergyScaleIsFlooredByTheMeanKineticEnergy]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_coupled_solver_test.cpp:320]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.LocalizedEvaluationIsBitwiseTheFullEvaluation]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.LocalizedEvaluationIsBitwiseTheFullEvaluation]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.LocalizedEvaluationIsBitwiseTheFullEvaluation]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:145]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.TurbulenceOnlyPerturbationSkipsLaminarAssemblyBitwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.TurbulenceOnlyPerturbationSkipsLaminarAssemblyBitwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.TurbulenceOnlyPerturbationSkipsLaminarAssemblyBitwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:172]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.SettingAndBoundaryChangesDiscardTheBase]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.SettingAndBoundaryChangesDiscardTheBase]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.SettingAndBoundaryChangesDiscardTheBase]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:188]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.DsaturColouringIsValidAndGivesTheGreedyJacobianBitwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.DsaturColouringIsValidAndGivesTheGreedyJacobianBitwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.DsaturColouringIsValidAndGivesTheGreedyJacobianBitwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:206]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:309]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:338]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:369]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:413]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.NonDiagnosticClosureMatchesBitwiseWithoutTouchingCounters]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.NonDiagnosticClosureMatchesBitwiseWithoutTouchingCounters]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.NonDiagnosticClosureMatchesBitwiseWithoutTouchingCounters]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:532]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLocalizedResidualTest.FdElementAdmissibleStepFastPathMatchesAdmissibilityForMeanVars]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLocalizedResidualTest.FdElementAdmissibleStepFastPathMatchesAdmissibilityForMeanVars]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLocalizedResidualTest.FdElementAdmissibleStepFastPathMatchesAdmissibilityForMeanVars]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:579]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[GradUDynTest.ResizePreservesValuesAndZeroInitsAcrossInlineHeapBoundary]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=GradUDynTest.ResizePreservesValuesAndZeroInitsAcrossInlineHeapBoundary]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[GradUDynTest.ResizePreservesValuesAndZeroInitsAcrossInlineHeapBoundary]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_localized_residual_test.cpp:488]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTBoundaryTest.NeumannAndRobinDataAreFluxesAndMayBeZero]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTBoundaryTest.NeumannAndRobinDataAreFluxesAndMayBeZero]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTBoundaryTest.NeumannAndRobinDataAreFluxesAndMayBeZero]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_boundary_test.cpp:118]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTBoundaryTest.InflowDataAreSeparateFromDiffusiveData]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTBoundaryTest.InflowDataAreSeparateFromDiffusiveData]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTBoundaryTest.InflowDataAreSeparateFromDiffusiveData]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_boundary_test.cpp:141]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTBoundaryTest.ZeroGradientOutflowUsesTheInteriorTraceAsGhost]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTBoundaryTest.ZeroGradientOutflowUsesTheInteriorTraceAsGhost]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTBoundaryTest.ZeroGradientOutflowUsesTheInteriorTraceAsGhost]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_boundary_test.cpp:163]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTBoundaryTest.InflowFaceUsesTheAdvectiveInflowData]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTBoundaryTest.InflowFaceUsesTheAdvectiveInflowData]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTBoundaryTest.InflowFaceUsesTheAdvectiveInflowData]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_boundary_test.cpp:193]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTBoundaryTest.ZeroGradientSlipWallHasNoAdvectiveTurbulenceFlux]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTBoundaryTest.ZeroGradientSlipWallHasNoAdvectiveTurbulenceFlux]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTBoundaryTest.ZeroGradientSlipWallHasNoAdvectiveTurbulenceFlux]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_boundary_test.cpp:223]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTBoundaryTest.ZeroGradientOutflowPreservesUniformK]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTBoundaryTest.ZeroGradientOutflowPreservesUniformK]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTBoundaryTest.ZeroGradientOutflowPreservesUniformK]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_boundary_test.cpp:245]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTBoundaryTest.D6WallOmegaHelperUsesAFixedFirstDistance]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTBoundaryTest.D6WallOmegaHelperUsesAFixedFirstDistance]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTBoundaryTest.D6WallOmegaHelperUsesAFixedFirstDistance]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_boundary_test.cpp:284]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTDecayingTurbulenceTest.InnerBlendingMatchesAnalyticDecay]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTDecayingTurbulenceTest.InnerBlendingMatchesAnalyticDecay]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTDecayingTurbulenceTest.InnerBlendingMatchesAnalyticDecay]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_decaying_turbulence_test.cpp:118]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTDecayingTurbulenceTest.OuterBlendingMatchesAnalyticDecay]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTDecayingTurbulenceTest.OuterBlendingMatchesAnalyticDecay]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTDecayingTurbulenceTest.OuterBlendingMatchesAnalyticDecay]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_decaying_turbulence_test.cpp:122]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTDecayingTurbulenceTest.SSPRK3IsThirdOrderInTime]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTDecayingTurbulenceTest.SSPRK3IsThirdOrderInTime]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTDecayingTurbulenceTest.SSPRK3IsThirdOrderInTime]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_decaying_turbulence_test.cpp:150]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTDecayingTurbulenceTest.LogOmegaInnerBlendingMatchesAnalyticDecay]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTDecayingTurbulenceTest.LogOmegaInnerBlendingMatchesAnalyticDecay]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTDecayingTurbulenceTest.LogOmegaInnerBlendingMatchesAnalyticDecay]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_decaying_turbulence_test.cpp:157]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTDecayingTurbulenceTest.LogOmegaOuterBlendingMatchesAnalyticDecay]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTDecayingTurbulenceTest.LogOmegaOuterBlendingMatchesAnalyticDecay]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTDecayingTurbulenceTest.LogOmegaOuterBlendingMatchesAnalyticDecay]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_decaying_turbulence_test.cpp:161]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTDecayingTurbulenceTest.LogOmegaSSPRK3IsThirdOrderInTime]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTDecayingTurbulenceTest.LogOmegaSSPRK3IsThirdOrderInTime]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTDecayingTurbulenceTest.LogOmegaSSPRK3IsThirdOrderInTime]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_decaying_turbulence_test.cpp:165]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTDecayingTurbulenceTest.SolverStableStepEstimateIsStable]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTDecayingTurbulenceTest.SolverStableStepEstimateIsStable]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTDecayingTurbulenceTest.SolverStableStepEstimateIsStable]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_decaying_turbulence_test.cpp:175]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFreestreamTest.TmrGuidanceValuesAndRatio]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFreestreamTest.TmrGuidanceValuesAndRatio]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFreestreamTest.TmrGuidanceValuesAndRatio]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_freestream_test.cpp:26]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFreestreamTest.TmrFlatPlatePerCaseValues]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFreestreamTest.TmrFlatPlatePerCaseValues]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFreestreamTest.TmrFlatPlatePerCaseValues]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_freestream_test.cpp:54]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTFreestreamTest.RatioMatchesTheClosureEddyViscosity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTFreestreamTest.RatioMatchesTheClosureEddyViscosity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTFreestreamTest.RatioMatchesTheClosureEddyViscosity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_freestream_test.cpp:74]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTEnergyConventionTest.PressureAndTemperatureAgreeAcrossFluxesAndBoundaries]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTEnergyConventionTest.PressureAndTemperatureAgreeAcrossFluxesAndBoundaries]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTEnergyConventionTest.PressureAndTemperatureAgreeAcrossFluxesAndBoundaries]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_energy_convention_test.cpp:87]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTEnergyConventionTest.VtkWriterPressureAndTemperatureMatchTheSolver]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTEnergyConventionTest.VtkWriterPressureAndTemperatureMatchTheSolver]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTEnergyConventionTest.VtkWriterPressureAndTemperatureMatchTheSolver]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_energy_convention_test.cpp:117]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTClosureSnapshotTest.CppClosureReproducesCommittedSnapshot]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTClosureSnapshotTest.CppClosureReproducesCommittedSnapshot]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTClosureSnapshotTest.CppClosureReproducesCommittedSnapshot]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_closure_snapshot_test.cpp:56]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsKAndOmegaUniform]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsKAndOmegaUniform]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsKAndOmegaUniform]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_scalar_flux_consistency_test.cpp:108]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsKAndOmegaUniform]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsKAndOmegaUniform]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsKAndOmegaUniform]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_scalar_flux_consistency_test.cpp:112]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsLogOmegaUniform]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsLogOmegaUniform]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsLogOmegaUniform]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_scalar_flux_consistency_test.cpp:119]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsLogOmegaUniform]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsLogOmegaUniform]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsLogOmegaUniform]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_scalar_flux_consistency_test.cpp:123]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTScalarFluxConsistencyTest.T7ConstantLogOmegaStateIsPreservedPeriodicAndFarField]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTScalarFluxConsistencyTest.T7ConstantLogOmegaStateIsPreservedPeriodicAndFarField]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTScalarFluxConsistencyTest.T7ConstantLogOmegaStateIsPreservedPeriodicAndFarField]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_scalar_flux_consistency_test.cpp:129]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.T2EvaluatorIdentityWithTheRhoOmegaClosure]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.T2EvaluatorIdentityWithTheRhoOmegaClosure]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.T2EvaluatorIdentityWithTheRhoOmegaClosure]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:101]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.T5BlendingThroughAShearLayerMatchesTheRhoOmegaEvaluator]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.T5BlendingThroughAShearLayerMatchesTheRhoOmegaEvaluator]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.T5BlendingThroughAShearLayerMatchesTheRhoOmegaEvaluator]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:187]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.T8RealizabilityLimiterKeepsTheModelStressPositive]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.T8RealizabilityLimiterKeepsTheModelStressPositive]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.T8RealizabilityLimiterKeepsTheModelStressPositive]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:255]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.T6ZeroEddyViscosityMeanResidualIsBitIdenticalToLaminar]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.T6ZeroEddyViscosityMeanResidualIsBitIdenticalToLaminar]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.T6ZeroEddyViscosityMeanResidualIsBitIdenticalToLaminar]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:318]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.PointImplicitDiagonalMatchesFiniteDifferenceOfTheLogOmegaSources]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.PointImplicitDiagonalMatchesFiniteDifferenceOfTheLogOmegaSources]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.PointImplicitDiagonalMatchesFiniteDifferenceOfTheLogOmegaSources]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:435]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.SaNegStylePointImplicitDiagonalMatchesFiniteDifferenceForAllK]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.SaNegStylePointImplicitDiagonalMatchesFiniteDifferenceForAllK]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.SaNegStylePointImplicitDiagonalMatchesFiniteDifferenceForAllK]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:527]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.BR2LiftedGradientRequiresPrepareAndVanishesWithoutJumps]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.BR2LiftedGradientRequiresPrepareAndVanishesWithoutJumps]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.BR2LiftedGradientRequiresPrepareAndVanishesWithoutJumps]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:574]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.LimitedStateOffLeavesTheClosureUnchanged]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.LimitedStateOffLeavesTheClosureUnchanged]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.LimitedStateOffLeavesTheClosureUnchanged]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:645]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.LimitedStateOnMakesTheNormalStressesNonNegative]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.LimitedStateOnMakesTheNormalStressesNonNegative]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.LimitedStateOnMakesTheNormalStressesNonNegative]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:681]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.LimitedStateSmoothMaxIsContinuouslyDifferentiable]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.LimitedStateSmoothMaxIsContinuouslyDifferentiable]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.LimitedStateSmoothMaxIsContinuouslyDifferentiable]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:703]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.OmegaFloorZeroIsBitIdenticalToDefault]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.OmegaFloorZeroIsBitIdenticalToDefault]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.OmegaFloorZeroIsBitIdenticalToDefault]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:742]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.OmegaFloorSmoothBlendIsC1ExactAboveThresholdAndMatchesFaceClosure]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.OmegaFloorSmoothBlendIsC1ExactAboveThresholdAndMatchesFaceClosure]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.OmegaFloorSmoothBlendIsC1ExactAboveThresholdAndMatchesFaceClosure]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:771]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaTest.OmegaFloorComposesWithRealizabilityLimiter]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaTest.OmegaFloorComposesWithRealizabilityLimiter]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaTest.OmegaFloorComposesWithRealizabilityLimiter]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_test.cpp:861]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaVerificationTest.T4NearWallExactSolutionLiteralF1ZeroBeta2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaVerificationTest.T4NearWallExactSolutionLiteralF1ZeroBeta2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaVerificationTest.T4NearWallExactSolutionLiteralF1ZeroBeta2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_verification_test.cpp:76]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaVerificationTest.T4NearWallExactSolutionForcedF1OneBeta1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaVerificationTest.T4NearWallExactSolutionForcedF1OneBeta1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaVerificationTest.T4NearWallExactSolutionForcedF1OneBeta1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_verification_test.cpp:81]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaVerificationTest.O1BrokenGradientLosesAnOrderAtP2AndBR2RecoversIt]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaVerificationTest.O1BrokenGradientLosesAnOrderAtP2AndBR2RecoversIt]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaVerificationTest.O1BrokenGradientLosesAnOrderAtP2AndBR2RecoversIt]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_verification_test.cpp:88]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_verification_test.cpp:126]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_verification_test.cpp:134]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_verification_test.cpp:144]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP2]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP2]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP2]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_log_omega_verification_test.cpp:151]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:160]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3LogOmegaAloneP1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3LogOmegaAloneP1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3LogOmegaAloneP1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:165]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3KAloneRhoOmegaP3]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3KAloneRhoOmegaP3]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3KAloneRhoOmegaP3]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:170]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3OmegaAloneRhoOmegaP3]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3OmegaAloneRhoOmegaP3]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3OmegaAloneRhoOmegaP3]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:175]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3KAloneP2IsOptimalWithAnExactlyProjectedVelocity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3KAloneP2IsOptimalWithAnExactlyProjectedVelocity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3KAloneP2IsOptimalWithAnExactlyProjectedVelocity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:182]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP2RateIsOptimal]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP2RateIsOptimal]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP2RateIsOptimal]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:194]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3LogOmegaAloneP2RateIsOptimal]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3LogOmegaAloneP2RateIsOptimal]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3LogOmegaAloneP2RateIsOptimal]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:199]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.LiftedModelGradientMatchesTheW7cDiagnosticAndTheExactGradient]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.LiftedModelGradientMatchesTheW7cDiagnosticAndTheExactGradient]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.LiftedModelGradientMatchesTheW7cDiagnosticAndTheExactGradient]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:212]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate3DetectsAManufacturedSourceWithAMissingTerm]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate3DetectsAManufacturedSourceWithAMissingTerm]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate3DetectsAManufacturedSourceWithAMissingTerm]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:246]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:264]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate5AllSixVariablesRhoOmegaP1]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate5AllSixVariablesRhoOmegaP1]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate5AllSixVariablesRhoOmegaP1]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:270]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP2RateIsOptimal]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.DISABLED_Gate5AllSixVariablesLogOmegaP2RateIsOptimal]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP2RateIsOptimal]=]
  PROPERTIES
    DISABLED YES
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:282]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate5PeriodicNonConstantStateFaceFluxesCancelGlobally]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate5PeriodicNonConstantStateFaceFluxesCancelGlobally]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate5PeriodicNonConstantStateFaceFluxesCancelGlobally]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:374]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate5PeriodicSsprk3StepsConserveDomainTotals]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate5PeriodicSsprk3StepsConserveDomainTotals]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate5PeriodicSsprk3StepsConserveDomainTotals]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:415]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.Gate5MuTZeroFullResidualEqualsLaminarWithWallsAndFarFields]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.Gate5MuTZeroFullResidualEqualsLaminarWithWallsAndFarFields]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.Gate5MuTZeroFullResidualEqualsLaminarWithWallsAndFarFields]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:477]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.SteadyMmsHasNoTimeDerivative]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.SteadyMmsHasNoTimeDerivative]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.SteadyMmsHasNoTimeDerivative]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:607]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSolutionTest.SteadyMarchConvergesAndItsErrorIsIndependentOfPseudoTimeStep]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSolutionTest.SteadyMarchConvergesAndItsErrorIsIndependentOfPseudoTimeStep]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSolutionTest.SteadyMarchConvergesAndItsErrorIsIndependentOfPseudoTimeStep]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_solution_test.cpp:622]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSourceCheckTest.MmsTemperatureConventionMatchesProductionGasConstant]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSourceCheckTest.MmsTemperatureConventionMatchesProductionGasConstant]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSourceCheckTest.MmsTemperatureConventionMatchesProductionGasConstant]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_source_check_test.cpp:413]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSourceCheckTest.LogOmegaStrongFormMatchesFiniteDifferences]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSourceCheckTest.LogOmegaStrongFormMatchesFiniteDifferences]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSourceCheckTest.LogOmegaStrongFormMatchesFiniteDifferences]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_source_check_test.cpp:434]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSourceCheckTest.RhoOmegaStrongFormMatchesFiniteDifferences]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSourceCheckTest.RhoOmegaStrongFormMatchesFiniteDifferences]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSourceCheckTest.RhoOmegaStrongFormMatchesFiniteDifferences]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_source_check_test.cpp:441]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTManufacturedSourceCheckTest.FrozenCasesHaveZeroTimeDerivativeOfFrozenColumns]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTManufacturedSourceCheckTest.FrozenCasesHaveZeroTimeDerivativeOfFrozenColumns]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTManufacturedSourceCheckTest.FrozenCasesHaveZeroTimeDerivativeOfFrozenColumns]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_manufactured_source_check_test.cpp:447]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLiftedModelGradientTest.DefaultIsLiftedAndTheConfigValuesParse]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLiftedModelGradientTest.DefaultIsLiftedAndTheConfigValuesParse]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLiftedModelGradientTest.DefaultIsLiftedAndTheConfigValuesParse]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_lifted_model_gradient_test.cpp:198]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLiftedModelGradientTest.ElementModelEvaluationsRequirePrepareWithTheSameState]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLiftedModelGradientTest.ElementModelEvaluationsRequirePrepareWithTheSameState]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLiftedModelGradientTest.ElementModelEvaluationsRequirePrepareWithTheSameState]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_lifted_model_gradient_test.cpp:212]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLiftedModelGradientTest.LiftedEqualsBrokenWithoutVelocityTraceJumps]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLiftedModelGradientTest.LiftedEqualsBrokenWithoutVelocityTraceJumps]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLiftedModelGradientTest.LiftedEqualsBrokenWithoutVelocityTraceJumps]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_lifted_model_gradient_test.cpp:249]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLiftedModelGradientTest.LiftedGradientReachesTheModelButNotTheContinuityRow]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLiftedModelGradientTest.LiftedGradientReachesTheModelButNotTheContinuityRow]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLiftedModelGradientTest.LiftedGradientReachesTheModelButNotTheContinuityRow]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_lifted_model_gradient_test.cpp:271]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLiftedModelGradientTest.ProductionLiftMatchesAnIndependentLifting]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLiftedModelGradientTest.ProductionLiftMatchesAnIndependentLifting]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLiftedModelGradientTest.ProductionLiftMatchesAnIndependentLifting]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_lifted_model_gradient_test.cpp:334]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTLiftedModelGradientTest.ColoredFDJacobianMatchesUncoloredWithTheLiftedGradient]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTLiftedModelGradientTest.ColoredFDJacobianMatchesUncoloredWithTheLiftedGradient]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTLiftedModelGradientTest.ColoredFDJacobianMatchesUncoloredWithTheLiftedGradient]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_lifted_model_gradient_test.cpp:429]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.DefaultIsBrokenAndTheConfigValuesParse]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.DefaultIsBrokenAndTheConfigValuesParse]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.DefaultIsBrokenAndTheConfigValuesParse]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:171]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.ExplicitBrokenIsBitIdenticalToTheDefault]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.ExplicitBrokenIsBitIdenticalToTheDefault]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.ExplicitBrokenIsBitIdenticalToTheDefault]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:187]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.LiftedRequiresPrepareResidual]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.LiftedRequiresPrepareResidual]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.LiftedRequiresPrepareResidual]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:212]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.LiftedChangesOnlyTheModelRows]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.LiftedChangesOnlyTheModelRows]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.LiftedChangesOnlyTheModelRows]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:230]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.LiftedCrossDiffusionDiffersOnlyAtOrderHp]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.LiftedCrossDiffusionDiffersOnlyAtOrderHp]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.LiftedCrossDiffusionDiffersOnlyAtOrderHp]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:260]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.ConsistentCrossDiffusionConvergesAtOrderHp]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.ConsistentCrossDiffusionConvergesAtOrderHp]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.ConsistentCrossDiffusionConvergesAtOrderHp]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:384]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.ConsistentUsesTheGradientOfTheClippedK]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.ConsistentUsesTheGradientOfTheClippedK]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.ConsistentUsesTheGradientOfTheClippedK]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:422]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.SaNegStyleConsistentUsesTheGradientOfKPlus]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.SaNegStyleConsistentUsesTheGradientOfKPlus]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.SaNegStyleConsistentUsesTheGradientOfKPlus]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:454]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[SSTCrossDiffusionGradientTest.SaNegStylePositiveSourceUnscaledAndNegativeSourceGated]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=SSTCrossDiffusionGradientTest.SaNegStylePositiveSourceUnscaledAndNegativeSourceGated]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SSTCrossDiffusionGradientTest.SaNegStylePositiveSourceUnscaledAndNegativeSourceGated]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/sst_cross_diffusion_gradient_test.cpp:544]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelDiagnosticsTest.SkinFrictionUsesBulkDensityNotWallDensity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelDiagnosticsTest.SkinFrictionUsesBulkDensityNotWallDensity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelDiagnosticsTest.SkinFrictionUsesBulkDensityNotWallDensity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/channel_diagnostics_test.cpp:24]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelDiagnosticsTest.WallOmegaUsesKinematicViscosityAtWallDensity]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelDiagnosticsTest.WallOmegaUsesKinematicViscosityAtWallDensity]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelDiagnosticsTest.WallOmegaUsesKinematicViscosityAtWallDensity]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/channel_diagnostics_test.cpp:38]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelDiagnosticsTest.UnitAssumptionGuard]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelDiagnosticsTest.UnitAssumptionGuard]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelDiagnosticsTest.UnitAssumptionGuard]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/channel_diagnostics_test.cpp:57]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelDiagnosticsTest.TotalShearCheckFlagsDeviationFromTheLinearProfile]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelDiagnosticsTest.TotalShearCheckFlagsDeviationFromTheLinearProfile]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelDiagnosticsTest.TotalShearCheckFlagsDeviationFromTheLinearProfile]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/channel_diagnostics_test.cpp:69]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelDiagnosticsTest.TotalShearIdentityHoldsForExactPoiseuilleOnASmallMesh]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelDiagnosticsTest.TotalShearIdentityHoldsForExactPoiseuilleOnASmallMesh]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelDiagnosticsTest.TotalShearIdentityHoldsForExactPoiseuilleOnASmallMesh]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/channel_diagnostics_test.cpp:135]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
add_test([=[ChannelDiagnosticsTest.WallMomentumFluxEqualsBodyForceBalanceForExactPoiseuille]=]  /Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests [==[--gtest_filter=ChannelDiagnosticsTest.WallMomentumFluxEqualsBodyForceBalanceForExactPoiseuille]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[ChannelDiagnosticsTest.WallMomentumFluxEqualsBodyForceBalanceForExactPoiseuille]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests/dgfem_tests]==]
    DEF_SOURCE_LINE [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/dgfem/tests/turbulence/channel_diagnostics_test.cpp:183]==]
    WORKING_DIRECTORY [==[/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/build-omp/tests]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    [[LABELS]] [[dgfem]]
)
set(dgfem_tests_TESTS [==[ConfigTest.InstanceReturnsTheSameObjectEveryCall]==] [==[ConfigTest.MutationThroughOneReferenceIsVisibleThroughAnother]==] [==[ConfigTest.UseTrianglesMutationThroughOneReferenceIsVisibleThroughAnother]==] [==[LegendreBasisTest.ThrowsErrorForHighOrder]==] [==[LegendreBasisTest.CorrectBasisCount]==] [==[LegendreBasisTest.EvaluateAtOrigin]==] [==[LegendreBasisTest.EvaluateGradientAtOrigin]==] [==[LegendreBasisTest.EvaluateAtCorners]==] [==[LegendreBasisTest.OrthogonalityVerification]==] [==[LegendreBasisTest.NumericalGradientVerification]==] [==[LegendreBasisTest.GradientAtDomainEdgesMatchesExactEndpointDerivatives]==] [==[OrthogonalBasisTest.ConstructorAndGetters]==] [==[OrthogonalBasisTest.EvaluateCalled]==] [==[OrthogonalBasisTest.EvaluateGradientCalled]==] [==[DubinerBasisTest.ThrowsErrorForInvalidOrder]==] [==[DubinerBasisTest.ValidOrdersDoNotThrow]==] [==[DubinerBasisTest.CorrectBasisCount]==] [==[DubinerBasisTest.EvaluateAtVertex]==] [==[DubinerBasisTest.EvaluateGradientAtOrigin]==] [==[DubinerBasisTest.SingularityHandling]==] [==[DubinerBasisTest.NormalizationFactors]==] [==[DubinerBasisTest.OrthonormalityVerification]==] [==[DubinerBasisTest.PolynomialCompleteness]==] [==[DubinerBasisTest.NumericalGradientVerification]==] [==[MonomialBasisTriangleTest.ThrowsErrorForInvalidOrder]==] [==[MonomialBasisTriangleTest.ValidOrdersDoNotThrow]==] [==[MonomialBasisTriangleTest.CorrectBasisCount]==] [==[MonomialBasisTriangleTest.EvaluateAtPoint]==] [==[MonomialBasisTriangleTest.EvaluateGradientAtOrigin]==] [==[MonomialBasisTriangleTest.EvaluateGradientAtPoint]==] [==[MonomialBasisTriangleTest.PolynomialCompleteness]==] [==[MonomialBasisTriangleTest.HighOrderEvaluation]==] [==[MonomialBasisTriangleTest.NumericalGradientVerification]==] [==[GeometricMappingTest.TriangleShapeFunctions]==] [==[GeometricMappingTest.QuadShapeFunctions]==] [==[GeometricMappingTest.TriangleShapeFunctionDerivatives]==] [==[GeometricMappingTest.QuadShapeFunctionDerivatives]==] [==[GeometricMappingTest.ComputeMapping]==] [==[GeometricMappingTest.SingularJacobian]==] [==[GeometricMappingTest.AffineMappingTriangle]==] [==[GeometricMappingTest.BilinearQuadMapping]==] [==[GeometricMappingTest.InverseMappingTriangle]==] [==[GeometricMappingTest.InverseMappingQuad]==] [==[GeometricMappingTest.InverseMappingOutside]==] [==[GeometricMappingTest.JacobianConsistency]==] [==[GeometricMappingTest.MapToPhysical]==] [==[ReferenceTriangleTest.VertexCount]==] [==[ReferenceTriangleTest.VertexLocations]==] [==[ReferenceTriangleTest.ContainsPoint]==] [==[ReferenceTriangleTest.EdgeVertices]==] [==[ReferenceTriangleTest.ShapeFunctions]==] [==[ReferenceTriangleTest.ShapeFunctionGradients]==] [==[ReferenceTriangleTest.ProjectToBounds]==] [==[ReferenceQuadTest.VertexCount]==] [==[ReferenceQuadTest.VertexLocations]==] [==[ReferenceQuadTest.ContainsPoint]==] [==[ReferenceQuadTest.EdgeVertices]==] [==[ReferenceQuadTest.ShapeFunctions]==] [==[ReferenceQuadTest.ShapeFunctionGradients]==] [==[ReferenceQuadTest.ProjectToBounds]==] [==[ReferenceElementTest.PolymorphicShapeFunctions]==] [==[QuadElementTest.ReferenceVertices]==] [==[QuadElementTest.EdgeVertices]==] [==[QuadElementTest.ContainsPoint]==] [==[QuadElementTest.BilinearMapping]==] [==[QuadElementTest.MappingAtCorners]==] [==[QuadLegendreBasisTest.NumberOfBasisFunctions]==] [==[QuadLegendreBasisTest.EvaluateAtCenter]==] [==[QuadLegendreBasisTest.GradientAtCenter]==] [==[QuadDGSpaceTest.Initialization]==] [==[QuadDGSpaceTest.FaceQuadratureMapping]==] [==[QuadDGSpaceTest.FaceNormals]==] [==[QuadVolumeIntegralTest.StiffnessMatrix]==] [==[QuadConvergenceTest.PolynomialSolution]==] [==[FaceIntegralTest.TriangleFaceIntegralConstant]==] [==[FaceIntegralTest.TriangleFaceIntegralLinear]==] [==[FaceIntegralTest.TriangleFaceIntegralQuadratic]==] [==[FaceIntegralTest.QuadFaceIntegralConstant]==] [==[FaceIntegralTest.QuadFaceIntegralLinear]==] [==[FaceIntegralTest.QuadFaceIntegralQuadratic]==] [==[FaceIntegralTest.BasisFunctionFaceIntegral]==] [==[FaceIntegralTest.NormalDerivativeIntegral]==] [==[FaceIntegralTest.PhysicalFaceIntegral]==] [==[FaceIntegralTest.HighOrderQuadratureAccuracy]==] [==[FaceIntegralTest.FaceOrientationConsistency]==] [==[FaceIntegralTest.JacobianCorrectness]==] [==[QuadratureFactoryTest.GaussLegendre1D]==] [==[QuadratureFactoryTest.GaussLegendreQuad]==] [==[QuadratureFactoryTest.DunavantTriangleOrder1]==] [==[QuadratureFactoryTest.DunavantTriangleHighOrder]==] [==[QuadratureFactoryTest.TensorProductTriangle]==] [==[QuadratureFactoryTest.IntegrationAccuracy]==] [==[QuadratureFactoryTest.WeightPositivity]==] [==[QuadratureFactoryTest.DegreeOfPrecision]==] [==[QuadratureFactoryTest.GaussLegendreSymmetry]==] [==[QuadratureFactoryTest.QuadratureConvergence]==] [==[QuadratureFactoryTest.TrianglePointsInDomain]==] [==[QuadratureFactoryTest.QuadPointsInDomain]==] [==[QuadratureFactoryTest.ConstantFunctionIntegration]==] [==[QuadratureFactoryTest.LinearFunctionIntegration]==] [==[QuadratureFactoryTest.QuadraticFunctionIntegration]==] [==[QuadratureFactoryTest.GaussLegendreExactForEveryPointCountUpTo24]==] [==[QuadratureFactoryTest.DunavantTriangleExactToRequestedOrderForAllTabulatedOrders]==] [==[QuadratureFactoryTest.DGSpaceTriangleRulesExactForEverySupportedOrder]==] [==[QuadratureFactoryTest.DGSpaceQuadRulesExactForEverySupportedOrder]==] [==[QuadratureFactoryTest.TriangleMassMatrixIsExactAtP5]==] [==[DGMeshBoundaryConditionTest.SetAndGetRoundTripsToBoundaryFace]==] [==[DGMeshBoundaryConditionTest.SetThrowsOnUnknownTag]==] [==[DGMeshBoundaryConditionTest.GetReturnsNullForInteriorFace]==] [==[DGMeshBoundaryConditionTest.GetReflectsConditionSetByCreateTestMesh]==] [==[DGMeshBoundaryConditionEulerTest.SetAndGetByTagNameRoundTrips]==] [==[DGMeshBoundaryConditionEulerTest.GetByTagNameReturnsNullForUnknownTag]==] [==[DGMeshBoundaryConditionEulerTest.GetByElementFaceMatchesGetByTagName]==] [==[DGMeshFaceBoundaryTagTest.ReturnsTagNameForEachBoundaryFace]==] [==[DGMeshFaceBoundaryTagTest.ReturnsEmptyStringForInteriorFace]==] [==[DGMeshNeighborConnectivityTest.SharedDiagonalFaceIsMutuallyConsistent]==] [==[DGMeshNeighborConnectivityTest.GetElementNeighborsThrowsOnOutOfRangeElement]==] [==[DGMeshPrecomputedFaceConnectivityTest.InteriorFaceMatchesSharedDiagonal]==] [==[DGMeshPrecomputedFaceConnectivityTest.BoundaryFacesCoverAllFourTagsExactlyOnce]==] [==[DGSpaceConstructionTest.ThrowsOnUnknownElementType]==] [==[DGSpaceConstructionTest.ThrowsOnOrderOutOfRange]==] [==[DGSpaceComputeElementDataTest.JacobianDeterminantIsConstantForUnitSquareQuad]==] [==[DGSpaceComputeElementDataTest.VolumeBasisValuesMatchRawLegendreTensorProduct]==] [==[DGSpaceComputeFaceDataTest.OutwardNormalsAndGeometryForUnitSquareQuad]==] [==[DGSpaceComputeFacePermutationTest.ReversedForGeometricallyAdjacentQuads]==] [==[DGSpaceComputeFacePermutationTest.IdentityForSameOrientationEdges]==] [==[DGSpaceMapFaceQuadPointTest.QuadFacesMatchKnownReferenceEdgeParametrization]==] [==[DGSpaceMapFaceQuadPointTest.QuadThrowsOnInvalidFaceId]==] [==[DGSpaceMapFaceQuadPointTest.TriangleFacesMatchKnownReferenceEdgeParametrization]==] [==[DGSpaceMapFaceQuadPointTest.TriangleThrowsOnInvalidFaceId]==] [==[DGSolutionElementCoeffsTest.SetAndGetMatrixRoundTrips]==] [==[DGSolutionElementCoeffsTest.SetMatrixThrowsOnSizeMismatch]==] [==[DGSolutionElementCoeffsTest.MatrixAccessorsThrowOnOutOfRangeElement]==] [==[DGSolutionElementCoeffsTest.SetAndGetPerVariableRoundTrips]==] [==[DGSolutionElementCoeffsTest.PerVariableAccessorsThrowOnOutOfRangeVariable]==] [==[DGSolutionGlobalCoeffsTest.SetAndGetGlobalVectorRoundTrips]==] [==[DGSolutionGlobalCoeffsTest.SetGlobalThrowsOnSizeMismatch]==] [==[DGSolutionZeroTest.ZeroesPreviouslyNonzeroData]==] [==[DGSolutionDofIndicesTest.MatchesDocumentedFlatIndexFormula]==] [==[DGSolutionDofIndicesTest.DofIndicesAreConsistentWithGlobalCoeffsLayout]==] [==[DGSolutionDofIndicesTest.ThrowsOnOutOfRangeElementOrVariable]==] [==[DGSolutionGettersTest.ReportConstructorDimensions]==] [==[PeriodicMeshTest.BoundaryFaceListsStayConsistentAfterPairing]==] [==[PeriodicMeshTest.ResidualAssemblerDoesNotVisitPeriodicFacesAsBoundaries]==] [==[PeriodicMeshTest.PeriodicAdvectionConservesMassAndConverges]==] [==[DGAssemblerTest.Construction]==] [==[DGAssemblerTest.AssembleLaplaceSystem]==] [==[DGAssemblerTest.DistributeSolution]==] [==[DGAssemblerTest.VariableDofIndicesMatchInterleavedLayout]==] [==[AssemblerKokkosKernelTest.NavierStokesResidualCompletesInsideKokkosKernels]==] [==[AssemblerKokkosKernelTest.KernelBodyExceptionPropagatesToCaller]==] [==[AssemblerKokkosKernelTest.DefaultIntoFallbackThrowsInsideParallelRegionInsteadOfHanging]==] [==[LaplaceWeakFormulationTest.PenaltyParameter]==] [==[LaplaceWeakFormulationTest.RejectsNonPositivePenaltyParameter]==] [==[LaplaceWeakFormulationTest.VolumeIntegral]==] [==[LaplaceWeakFormulationTest.InteriorFaceIntegral]==] [==[LaplaceWeakFormulationTest.InteriorFaceIntegralDubinerBasis]==] [==[LaplaceWeakFormulationTest.CornerElementIndependentBoundaryFaces]==] [==[LaplaceWeakFormulationTest.NeumannBoundaryFaceIntegralHasNoMatrixContribution]==] [==[LaplaceWeakFormulationTest.NeumannBoundaryRhsIntegralIsLinearAndFaceSpecific]==] [==[LaplaceWeakFormulationTest.RobinBoundaryFaceIntegralScalesLinearlyWithAlpha]==] [==[LaplaceWeakFormulationTest.RobinAndNeumannRhsIntegralsMatchForSameFluxData]==] [==[AdvectionWeakFormulationTest.Construction]==] [==[AdvectionWeakFormulationTest.MassIntegral]==] [==[AdvectionWeakFormulationTest.MassIntegralDubinerBasis]==] [==[AdvectionWeakFormulationTest.StiffnessIntegral]==] [==[AdvectionWeakFormulationTest.StiffnessIntegralDubinerBasis]==] [==[AdvectionWeakFormulationTest.InteriorFaceIntegralUpwind]==] [==[AdvectionWeakFormulationTest.BoundaryFaceIntegralInflow]==] [==[AdvectionWeakFormulationTest.BoundaryFaceIntegralInflowDubinerBasis]==] [==[AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflow]==] [==[AdvectionWeakFormulationTest.BoundaryFaceIntegralOutflowDubinerBasis]==] [==[AdvectionWeakFormulationTest.MassMatrixAssembly]==] [==[AdvectionWeakFormulationTest.AdvectionOperatorAssembly]==] [==[AdvectionWeakFormulationTest.ZeroVelocityProperty]==] [==[EulerWeakFormulationTest.Construction]==] [==[EulerWeakFormulationTest.ConservedPrimitiveConversion]==] [==[EulerWeakFormulationTest.RusanovFlux]==] [==[EulerWeakFormulationTest.FreestreamPreservationHasZeroTotalElementResidual]==] [==[LaplaceDGSolverTest.Construction]==] [==[LaplaceDGSolverTest.SolveWithoutSource]==] [==[LaplaceDGSolverTest.AllNeumannWithZeroDataGivesTrivialSolution]==] [==[LaplaceDGSolverTest.NeumannBoundaryRecoversLinearManufacturedSolution]==] [==[LaplaceDGSolverTest.RobinBoundaryRecoversLinearManufacturedSolution]==] [==[LaplaceDGSolverTest.SolveWithSource]==] [==[LaplaceDGSolverTest.ComputeError]==] [==[LaplaceDGSolverTest.FullSolver]==] [==[LaplaceDGSolverTest.SystemMatrixTest]==] [==[LaplaceDGSolverTest.SystemMatrixTestDubinerBasis]==] [==[AdvectionDGSolverTest.WeakFormConstruction]==] [==[AdvectionDGSolverTest.MassMatrixAssembly]==] [==[AdvectionDGSolverTest.ElementIntegralComputation]==] [==[AdvectionDGSolverTest.SolveRejectsNonPositiveDtOrTFinal]==] [==[AdvectionDGSolverTest.WeakFormVelocityFields]==] [==[ConvergenceRateTest.HConvergenceTrianglesOrder1]==] [==[ConvergenceRateTest.HConvergenceTrianglesOrder2]==] [==[ConvergenceRateTest.HConvergenceQuadsOrder2]==] [==[ConvergenceRateTest.PolynomialReproductionOrder2]==] [==[ConvergenceRateTest.HConvergenceMixedDirichletNeumann]==] [==[ConvergenceRateTest.HConvergenceMixedDirichletRobin]==] [==[PRefinementTest.SmoothSolutionPConvergence]==] [==[PRefinementTest.PolynomialSolutionExactness]==] [==[PRefinementTest.HPRefinementCombination]==] [==[TimeDependentSolverTest.AdvectionSolvePreservesUniformFieldExactly]==] [==[TimeDependentSolverTest.AdvectionSolveConservesMassWithMatchedBoundaryValue]==] [==[TimeDependentSolverTest.HeatEquationTimeAccuracy]==] [==[TimeDependentSolverTest.RK4TimeIntegration]==] [==[TimeDependentSolverTest.ImplicitEulerStability]==] [==[TimeDependentSolverTest.CFLConditionViolation]==] [==[ScalarAdvectionDiffusionConvergenceTest.HRefinementHasExpectedSIPGScaling]==] [==[ScalarAdvectionDiffusionConvergenceTest.PRefinementImprovesSmoothManufacturedSolution]==] [==[ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRetainsManufacturedHScaling]==] [==[ScalarAdvectionDiffusionConvergenceTest.VariableDiffusionRemainsStableOnGradedAnisotropicMesh]==] [==[ScalarAdvectionInflowTest.NearlyPureAdvectionTransportsConstantInflowValue]==] [==[ScalarAdvectionInflowTest.AdvectionDominatedManufacturedSolutionConvergesAtOptimalRate]==] [==[LaplaceOrientationTest.ClockwiseMeshGivesSameSolutionAsCounterClockwise]==] [==[NavierStokesWeakFormulationTest.Construction]==] [==[NavierStokesWeakFormulationTest.RejectsNonPositiveViscosity]==] [==[NavierStokesWeakFormulationTest.RejectsNonPositivePrandtl]==] [==[NavierStokesWeakFormulationTest.RejectsNonPositivePenaltyPrefactor]==] [==[NavierStokesWeakFormulationTest.PenaltyParameterScaling]==] [==[NavierStokesWeakFormulationTest.UniformFlowHasZeroResidual]==] [==[NavierStokesWeakFormulationTest.UniformFlowHasZeroResidualDubinerBasis]==] [==[NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalytic]==] [==[NavierStokesWeakFormulationTest.ShearFlowVolumeResidualMatchesAnalyticDubinerBasis]==] [==[NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalytic]==] [==[NavierStokesWeakFormulationTest.ShearFlowInteriorFaceResidualMatchesAnalyticDubinerBasis]==] [==[NavierStokesWeakFormulationTest.ShearFlowBoundaryFaceResidualMatchesAnalytic]==] [==[NavierStokesWeakFormulationTest.NoSlipBoundaryGeneratesResidual]==] [==[NavierStokesWeakFormulationTest.NoSlipWallDefaultAdiabaticGivesZeroEnergyPenalty]==] [==[NavierStokesWeakFormulationTest.NoSlipWallIsothermalTemperatureDrivesEnergyPenaltyToHandDerivedTarget]==] [==[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesHandDerivedConsistencyAndPenalty]==] [==[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticIsZeroForNonWallBoundaryCondition]==] [==[NavierStokesWeakFormulationTest.FarFieldBoundaryGeneratesResidual]==] [==[NavierStokesWeakFormulationTest.SlipWallBoundaryGeneratesResidual]==] [==[NavierStokesWeakFormulationTest.NavierStokesSolverConstructs]==] [==[NavierStokesWeakFormulationTest.DetectsDivergenceFromNonFiniteState]==] [==[NavierStokesWeakFormulationTest.SolveRejectsNonPositiveDtOrTFinal]==] [==[NavierStokesWeakFormulationTest.EulerVolumeResidualPerformance]==] [==[NavierStokesWeakFormulationTest.EulerInteriorFaceResidualPerformance]==] [==[NavierStokesWeakFormulationTest.WallMomentumFluxDiagnosticMatchesLinearShearAtBothBottomAndTopWalls]==] [==[NavierStokesWeakFormulationTest.WallConvectiveMomentumFluxIsTheRusanovTractionAndMatchesTheAppliedResidual]==] [==[NavierStokesWeakFormulationTest.SlipWallProjectsViscousTractionToNormalAndZeroesEnergyFlux]==] [==[NavierStokesWeakFormulationTest.ObliqueSubsonicInflowTotalUsesOutwardFaceNormal]==] [==[NavierStokesWeakFormulationTest.FusedLaminarResidualsMatchEulerPlusNavierStokesAcrossAllBCs]==] [==[NavierStokesSIPGTest.LinearizedViscousOperatorIsSymmetricAtRest]==] [==[NavierStokesSIPGTest.AdiabaticNoSlipWallCarriesNoEnergyFlux]==] [==[NavierStokesSIPGTest.AdiabaticWallManufacturedSolutionConverges]==] [==[NavierStokesSIPGTest.HeatConductionManufacturedSolutionConverges]==] [==[NavierStokesSIPGTest.ViscousFaceTermsIgnoreEntropyDirectionJump]==] [==[NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP2]==] [==[NavierStokesSIPGTest.ManufacturedSolveAcceptsResidualBelowAcceptTolerance]==] [==[NavierStokesSIPGTest.DiffusionDominatedBoxVelocityRateIsOptimalAtP3]==] [==[NavierStokesSIPGTest.FarFieldViscousFluxIsEvaluatedAtTheBoundaryState]==] [==[NavierStokesSIPGTest.MovingAdiabaticWallPenaltyDoesWorkAtTheWallVelocity]==] [==[NavierStokesSIPGTest.GradedAspectRatio100MeshKeepsTheP1VelocityRate]==] [==[NavierStokesSIPGTest.GradedAspectRatio100MeshPseudoTransientNewtonConvergesAtP2]==] [==[BodyForcedNavierStokesWeakFormulationTest.ZeroForceMatchesBaseClassExactly]==] [==[BodyForcedNavierStokesWeakFormulationTest.AddsExpectedMomentumForceAndEnergyWorkTermFromIndependentQuadrature]==] [==[BodyForcedNavierStokesWeakFormulationTest.InteriorAndBoundaryFaceResidualsUnaffectedByBodyForce]==] [==[NavierStokesShearFlowAccuracyTest.MaintainsManufacturedShearProfile]==] [==[NavierStokesBlasiusAccuracyTest.MaintainsCompressibleBlasiusProfile]==] [==[NeighborConnectivityTest.InteriorElementHasAllFourNeighbors]==] [==[NeighborConnectivityTest.CornerElementHasNoLeftOrBottomNeighbor]==] [==[NeighborConnectivityTest.ElementDxMatchesUniformGridSpacing]==] [==[NeighborConnectivityTest.GetAxisNeighborsIgnoresOtherDirections]==] [==[NeighborConnectivityTest.MissingDirectionYieldsSentinel]==] [==[EulerEigensystemTest.LInverseOfRAcrossRepresentativeStates]==] [==[EulerEigensystemTest.RColumnsAreGenuineEigenvectors]==] [==[EulerEigensystemTest.CoupledFieldConfigForFourVars]==] [==[EulerEigensystemTest.BuildThrowsOnNonXDirection]==] [==[EulerEigensystemTest.GetTypeReportsEulerXDirection]==] [==[Order1QuadBasisModeMapTest.LinearModeIndices]==] [==[Order1QuadBasisModeMapTest.DependentCrossTermIndices]==] [==[Order1QuadBasisModeMapTest.GetTypeReportsOrder1Quad]==] [==[PerssonPeraireIndicatorTest.SmoothFieldNotFlagged]==] [==[PerssonPeraireIndicatorTest.DiscontinuousFieldFlagged]==] [==[PerssonPeraireIndicatorTest.BoundaryElementNeverFlaggedEvenIfWildlyDiscontinuous]==] [==[PerssonPeraireIndicatorTest.ExtraYDirectionEntriesDoNotChangeResult]==] [==[PerssonPeraireIndicatorTest.GetTypeReportsPerssonPeraire]==] [==[AlwaysTroubledIndicatorTest.FlagsEveryInteriorElement]==] [==[AlwaysTroubledIndicatorTest.GetTypeReportsAlwaysTroubled]==] [==[WenoBlendSlopesTest.AllEqualCandidatesReturnsThatValue]==] [==[WenoBlendSlopesTest.SmoothOwnSlopeStaysCloseToOwn]==] [==[WenoBlendSlopesTest.MixedSignCandidatesDivergeFromMinmod]==] [==[MinmodReconstructionTest.ApplyMatchesPrefactorCharacteristicFormula]==] [==[MinmodReconstructionTest.MockBasisModeMapChangesWhichModeIsReadAndZeroed]==] [==[WenoReconstructionTest.ApplyAtSonicStateMatchesHandDerivedBlend]==] [==[CompressibleDGSolverLimiterTest.ThrowsOnTriangleMesh]==] [==[CompressibleDGSolverLimiterTest.ThrowsOnOrderTwoQuadMesh]==] [==[CompressibleDGSolverLimiterTest.LazyDefaultEnablesWithoutThrowingAndChangesResult]==] [==[CompressibleDGSolverLimiterTest.AlwaysTroubledMinmodPairingRunsAndChangesResult]==] [==[SodShockTubeTest.IndicatorWenoSurvivesNearVacuumWhereUnlimitedFails]==] [==[SodShockTubeTest.ExactRiemannSolverMatchesPublishedReferenceStarState]==] [==[SodShockTubeTest.IndicatorWenoSuppressesDensityOvershootThatUnlimitedProduces]==] [==[SodShockTubeTest.IndicatorWenoImprovesAccuracyOverOldAlwaysOnMinmod]==] [==[SmoothAdvectionLimiterTest.WenoPreservesSmoothPeakBetterThanPlainMinmodUnderForcedLimiting]==] [==[SolveToSteadyStateTest.ConvergesToMatchingFarFieldStateWithoutDiverging]==] [==[SolveToSteadyStateTest.ResidualCallbackFiresOncePerPseudoStepWithFiniteValues]==] [==[SolveToSteadyStateTest.ThrowsRuntimeErrorOnNonFiniteResidual]==] [==[PseudoTransientNewtonTest.CflFollowsTheSwitchedEvolutionRelaxationLaw]==] [==[PseudoTransientNewtonTest.ReusesTheSymbolicFactorizationAcrossJacobianRefreshes]==] [==[PseudoTransientNewtonTest.JfnkWithLaggedKluPreconditionerConverges]==] [==[PseudoTransientNewtonTest.JfnkWithLaggedBlockIluOrLinePreconditionerConverges]==] [==[PseudoTransientNewtonTest.MdfOrderedBlockIluIsExactOnAShuffledStronglyCoupledChain]==] [==[PseudoTransientNewtonTest.TwoLevelCoarseCorrectionMatchesKluWithFewerIterations]==] [==[PseudoTransientNewtonTest.PMultigridMatchesKluWithNoMoreIterationsThanBlockIlu]==] [==[PseudoTransientNewtonTest.LocalTrustRegionCutsOnlyTheOffendingElement]==] [==[PseudoTransientNewtonTest.RejectsAnOvershootingStepAndCutsTheCfl]==] [==[PseudoTransientNewtonTest.SlowlyDecayingResidualStillRampsTheCfl]==] [==[PseudoTransientNewtonTest.ObserverSeesTheInitialAndEveryAcceptedState]==] [==[PseudoTransientNewtonTest.ExitStatusConvergedIsTheOnlyConvergedStatus]==] [==[PseudoTransientNewtonTest.ExitStatusFloorReachedAtARoundOffFloor]==] [==[PseudoTransientNewtonTest.ExitStatusStagnatedAboveTheFloorThreshold]==] [==[PseudoTransientNewtonTest.NoStagnationStopOutsideTheNewtonRegimeGivesMaxSteps]==] [==[PseudoTransientNewtonTest.ExitStatusTimeLimit]==] [==[PseudoTransientNewtonTest.MinStepFractionRejectsAndExhaustsIntoRejectionsStatus]==] [==[PseudoTransientNewtonTest.MinStepFractionRejectionRecoversAtASmallerCfl]==] [==[PseudoTransientNewtonTest.ResidualGrowthRejectsAFiniteOvershoot]==] [==[PseudoTransientNewtonTest.SlowStaleJacobianStepTriggersARefresh]==] [==[PseudoTransientNewtonTest.RejectionWithAStaleJacobianRefreshesIt]==] [==[PseudoTransientNewtonTest.ConfigValidationRejectsInvalidParameters]==] [==[PseudoTransientNewtonTest.MassMatricesAndEquationScalesDefineTheNorms]==] [==[PseudoTransientNewtonTest.ContinuationDataRepeatsTheUninterruptedSolveBitForBit]==] [==[PseudoTransientNewtonTest.GmresBlockOperatorMatchesCrsBlockIlu]==] [==[PseudoTransientNewtonTest.EisenstatWalkerReducesGmresItersAndMatchesSolution]==] [==[PseudoTransientNewtonTest.CflGatedJacobianReuseCutsLowCflRefreshesAndRefreshesAboveCeiling]==] [==[PseudoTransientNewtonTest.CflGatedStaleJacobianFailureRetriesFreshAtSameCfl]==] [==[PseudoTransientCflGrowthTest.SlowResidualRiseGrowsTheCflOnlyWhenEnabledAndClean]==] [==[PseudoTransientCflGrowthTest.CumulativeGrowthGuardDefaultsAndValidation]==] [==[PseudoTransientConstrainedTest.OffByDefaultLeavesTheSolveBitIdentical]==] [==[PseudoTransientConstrainedTest.RelativeChangeLimiterKeepsAPositiveVariablePositive]==] [==[PseudoTransientConstrainedTest.LineSearchRejectionCutsTheCflByCflDecrease]==] [==[PseudoTransientConstrainedTest.RelativeChangeFractionHonoursLimitedVariables]==] [==[BlockILU0Test.WavefrontApplyIsBitwiseIdenticalToSerial]==] [==[BlockILU0Test.LapackInvertMatchesGaussJordanToMachinePrecision]==] [==[SteadyResidualMonitorTest.RelativeDropIsPerEquationAgainstTheInitialResidual]==] [==[SteadyResidualMonitorTest.ZeroInitialEquationUsesTheFlooredReference]==] [==[SteadyResidualMonitorTest.AbsoluteToleranceUsesFixedScalesAndCanBeRequiredTogether]==] [==[SteadyResidualMonitorTest.ReferenceWindowTakesTheMaximumOfTheFirstRecords]==] [==[SteadyResidualMonitorTest.EquationScalesMakeTheFloorAndCombinedNormUnitConsistent]==] [==[SteadyResidualMonitorTest.MassWeightedNormIsThePhysicalL2Norm]==] [==[SteadyResidualMonitorTest.PresetReferenceReplacesTheMeasuredOne]==] [==[SteadyResidualMonitorTest.NanAndInfResidualsNeverReportConverged]==] [==[SteadyConvergenceSolverTest.PipePhysicsAbsoluteToleranceIsUnreachableButRelativeStops]==] [==[SteadyConvergenceSolverTest.PipePhysicsPseudoTransientNewtonDropsTenOrders]==] [==[CompressibleMaxPhysicalStepTest.DenseFastFlowWithTinyIncrementIsFullyAdmissible]==] [==[CompressibleMaxPhysicalStepTest.EnergyDecrementIsLimitedByFractionToBoundaryOnPressure]==] [==[CompressibleMaxPhysicalStepTest.NonRealizableBasePointsDoNotPinAlphaToZero]==] [==[CompressibleRunTimeIntegrationTest.LastStepIsClippedToLandExactlyOnFinalTime]==] [==[CompressibleRunTimeIntegrationTest.RoundoffInAccumulatedTimeDoesNotAddASliverStep]==] [==[CompressibleRunTimeIntegrationTest.RejectedStepsAreRetriedWithHalvedDt]==] [==[CompressibleRunTimeIntegrationTest.PersistentlyRejectedStepFlagsDivergenceAfterBoundedRetries]==] [==[CompressibleRunTimeIntegrationTest.UnconvergedNewtonStepIsNotSilentlyAccepted]==] [==[SSPRK3AdmissibilityTest.TimeAccurateStepIsRejectedInsteadOfSilentlyShortened]==] [==[SSPRK3AdmissibilityTest.SteadyModeKeepsAlphaScalingAndCountsActivations]==] [==[SolveToSteadyStateStepControlTest.UnconvergedIntegratorStepIsRejectedAndRetried]==] [==[SolveToSteadyStateStepControlTest.ReportsMaxStepsReachedWithoutConvergence]==] [==[SolveToSteadyStateStepControlTest.PersistentlyUnconvergedNewtonThrows]==] [==[ImplicitEulerJFNKStepControlTest.UnconvergedGmresIsReportedInDiagnostics]==] [==[ChannelFlowDiagnosticsTest.ExtractChannelProfileRecoversExactDGGradientForLinearField]==] [==[ChannelFlowDiagnosticsTest.ClassifiesExactExponentialDecayAsExponential]==] [==[ChannelFlowDiagnosticsTest.ClassifiesExactPowerLawDecayAsPowerLaw]==] [==[ChannelFlowDiagnosticsTest.ClassifiesFlatNoisyPlateauAsStalled]==] [==[ChannelFlowDiagnosticsTest.ClassifiesTooFewPointsAsInsufficientData]==] [==[ChannelFlowDiagnosticsTest.IgnoresNonPositiveResidualsWithoutCrashing]==] [==[ChannelFlowDiagnosticsTest.RecoversExactLinearityForAnalyticLaminarProfile]==] [==[ChannelFlowDiagnosticsTest.DetectsAPerturbedNonLinearStressProfile]==] [==[ChannelFlowDiagnosticsTest.ZeroTauWallOrTooFewPointsIsHandledGracefully]==] [==[ChannelFlowDiagnosticsTest.RecoversExactAnalyticMatchForNoiselessLaminarProfile]==] [==[ChannelFlowDiagnosticsTest.DetectsADeviatingProfile]==] [==[ChannelFlowDiagnosticsTest.CellAverageCorrectionIsExactForTheQuadraticPoiseuilleSolution]==] [==[LocalStabilityRateTest.EulerAdvectiveRateMatchesHandDerivedValue]==] [==[LocalStabilityRateTest.NavierStokesAddsViscousRateOnTopOfAdvective]==] [==[SourceJacobianDiagTest.EulerAndPlainNavierStokesDefaultToAllZero]==] [==[TimestepControllerTest.GlobalControllerReturnsSameDtEverywhereEqualToTheMostRestrictive]==] [==[TimestepControllerTest.LocalControllerReturnsPerElementDt]==] [==[TimestepControllerTest.LocalControllerOnUniformRatesMatchesGlobalController]==] [==[TimeIntegratorTest.SSPRK3WithUniformDtMatchesHandComputedForwardEulerFirstStage]==] [==[TimeIntegratorTest.SSPRK3UsesOptionalAdmissibilityHookAtEveryStage]==] [==[PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookIsAbsent]==] [==[PointImplicitTimeIntegratorTest.MatchesSSPRK3ExactlyWhenJacobianHookReturnsAllZero]==] [==[PointImplicitTimeIntegratorTest.ExactNoOpAtFixedPointForArbitraryDtAndJacobianQuality]==] [==[PointImplicitTimeIntegratorTest.LinearStiffSourceMatchesClosedFormThreeStageDecayAndStaysBoundedAtLargeLambdaDt]==] [==[PointImplicitTimeIntegratorTest.NonStiffAndStiffVariablesAreIndependentWithinSameElement]==] [==[PointImplicitTimeIntegratorTest.LimiterFuncAppliedAfterEachOfTheThreeStages]==] [==[PointImplicitTimeIntegratorTest.GetTypeReturnsPointImplicit]==] [==[ImplicitEulerNewtonTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]==] [==[ImplicitEulerNewtonTimeIntegratorTest.ConvergesLinearImplicitSystemInVeryFewNewtonSteps]==] [==[ImplicitEulerNewtonTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]==] [==[ImplicitEulerNewtonTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]==] [==[ImplicitEulerNewtonTimeIntegratorTest.LineSearchRejectsAResidualIncreasingFullStep]==] [==[ImplicitEulerNewtonTimeIntegratorTest.ToleranceFloorUsesReferenceFromEarlierSteps]==] [==[ImplicitEulerNewtonTimeIntegratorTest.NearBoundaryDofProbesBothDirectionsForCentralDifference]==] [==[ImplicitEulerNewtonTimeIntegratorTest.GetTypeReturnsImplicitEulerNewton]==] [==[ImplicitEulerNewtonTimeIntegratorTest.DiagnosticsPopulatedAfterStep]==] [==[ColoredFDJacobianTest.DistanceTwoColoringRecoversSingleHopBlockJacobian]==] [==[ColoredFDJacobianTest.ChooseFeasibleEpsFullStateAndElementPredicatesAgree]==] [==[ColoredFDJacobianTest.ElementLocalVariableFloorResolvesMultiScaleDerivatives]==] [==[ShiftedBlockJacobianOperatorTest.MatchesCrsMatrixApplyAndHandlesAlphaBetaAndErrors]==] [==[KokkosMathStrictFiniteTest.BranchlessIsFiniteStrictHandlesAllIeee754EdgeCases]==] [==[ImplicitEulerJFNKTimeIntegratorTest.ReducesToSteadyStateAtAFixedPoint]==] [==[ImplicitEulerJFNKTimeIntegratorTest.ConvergesLinearImplicitSystemToTheExactSolution]==] [==[ImplicitEulerJFNKTimeIntegratorTest.FdProbeNeverEvaluatesResidualAtInfeasibleState]==] [==[ImplicitEulerJFNKTimeIntegratorTest.FractionToBoundaryLimitsAnOverlargeNewtonStep]==] [==[ImplicitEulerJFNKTimeIntegratorTest.GetTypeReturnsImplicitEulerJFNK]==] [==[ImplicitEulerJFNKTimeIntegratorTest.DiagnosticsPopulatedAfterStep]==] [==[ImplicitEulerJFNKTimeIntegratorTest.BlockJacobiPreconditionerNeedsFarFewerKrylovIterationsThanUnpreconditionedOnAStiffRing]==] [==[NewtonBaseFailureTest.ReportsNotConvergedWhenMaxNewtonItersIsExhausted<dgfem::ImplicitEulerNewtonTimeIntegrator>]==] [==[NewtonBaseFailureTest.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep<dgfem::ImplicitEulerNewtonTimeIntegrator>]==] [==[NewtonBaseFailureTest.ReportsNotConvergedWhenMaxNewtonItersIsExhausted<dgfem::ImplicitEulerJFNKTimeIntegrator>]==] [==[NewtonBaseFailureTest.ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep<dgfem::ImplicitEulerJFNKTimeIntegrator>]==] [==[SSPRKStepRK3Test.ConstantRhsAdvancesStateByExactlyRhsTimesDt]==] [==[SSPRKStepRK3Test.SingleStepMatchesHandDerivedThirdOrderStabilityPolynomial]==] [==[SSPRKStepRK3Test.RepeatedStepsConvergeAtThirdOrder]==] [==[ConvergenceAnalysisTest.RecoversExactSecondOrderFromSyntheticSequence]==] [==[ConvergenceAnalysisTest.RecoversExactFirstOrderFromSyntheticSequence]==] [==[ConvergenceAnalysisTest.DetectsIncreasingRateForSuperlinearPRefinementLikeSequence]==] [==[ConvergenceAnalysisTest.ThrowsOnMismatchedLengths]==] [==[ConvergenceAnalysisTest.ThrowsOnTooFewPoints]==] [==[ConvergenceAnalysisTest.ThrowsOnNonPositiveError]==] [==[ConvergenceAnalysisTest.ThrowsOnDuplicateAdjacentParam]==] [==[WallDistanceTest.MatchesAnalyticChannelDistanceOnQuads]==] [==[WallDistanceTest.MatchesAnalyticChannelDistanceOnTriangles]==] [==[WallDistanceTest.IsExactlyZeroOnWallFacesAndPositiveOnInflowFaces]==] [==[WallDistanceTest.PerElementCentroidDistanceAndTagSelection]==] [==[WallDistanceTest.MeshWithoutWallsIsRejectedByTheField]==] [==[FlatPlateDiagnostics.GeometricRatioRoundTrip]==] [==[FlatPlateDiagnostics.CorrelationAndWallUnits]==] [==[FlatPlateDiagnostics.DragOfAnalyticShearIsExactForFaceAverages]==] [==[StateTransfer.RefinedMeshHigherOrderIsExact]==] [==[StateTransfer.SameMeshOrderElevationIsExact]==] [==[StateTransfer.SmoothFieldConvergesWithSourceRefinement]==] [==[StateTransfer.PointOutsideSourceThrows]==] [==[BoundaryConditionTest.DirichletConstantValue]==] [==[BoundaryConditionTest.DirichletFunctionValue]==] [==[BoundaryConditionTest.NeumannConstantValue]==] [==[BoundaryConditionTest.NeumannFunctionValue]==] [==[BoundaryConditionTest.RobinConstantValueWithAlpha]==] [==[BoundaryConditionTest.RobinFunctionValueWithAlpha]==] [==[BoundaryConditionTest.NonRobinTypeWithAlphaThrowsConstantOverload]==] [==[BoundaryConditionTest.NonRobinTypeWithAlphaThrowsFunctionOverload]==] [==[BoundaryConditionTest.NonRobinConstructorsDefaultAlphaToZero]==] [==[BoundaryConditionFactoryTest.MakeDirichletBcConstant]==] [==[BoundaryConditionFactoryTest.MakeDirichletBcFunction]==] [==[BoundaryConditionFactoryTest.MakeNeumannBcConstant]==] [==[BoundaryConditionFactoryTest.MakeNeumannBcFunction]==] [==[BoundaryConditionFactoryTest.MakeRobinBcConstant]==] [==[BoundaryConditionFactoryTest.MakeRobinBcFunction]==] [==[BoundaryConditionEulerTest.FarFieldConstantValue]==] [==[BoundaryConditionEulerTest.SlipWallConstantValue]==] [==[BoundaryConditionEulerTest.NoSlipWallConstantValue]==] [==[BoundaryConditionEulerTest.PeriodicConstantValue]==] [==[BoundaryConditionEulerTest.FunctionValue]==] [==[SubsonicInflowTotalTest.TmrRatios]==] [==[SubsonicInflowTotalTest.FreestreamInteriorGivesNoJump]==] [==[SubsonicInflowTotalTest.ObliqueFreestreamGivesNoJump]==] [==[SubsonicInflowTotalTest.PerturbedInteriorKeepsExactTotalsAndInvariant]==] [==[SubsonicInflowTotalTest.RejectsInvalidConstruction]==] [==[SubsonicInflowTotalTest.FreestreamTotalInflowDataMatchesTmrAndPreservesFreestream]==] [==[SubsonicInflowTotalTest.FreestreamTotalInflowDataGeneralGasConstant]==] [==[SubsonicInflowTotalTest.ChokedInflowClampsAtSonicMachOne]==] [==[SubsonicInflowTotalTest.SuperStagnationInvariantClampsToStagnation]==] [==[FarFieldRiemannTest.ConstructsAsPrimitiveFarField]==] [==[FarFieldRiemannTest.FreestreamInteriorGivesFreestream]==] [==[FarFieldRiemannTest.PerturbedInteriorPreservesInvariants]==] [==[FarFieldRiemannTest.SupersonicLimits]==] [==[DynVecTest.ConstructsZeroInitializedAtGivenSize]==] [==[DynVecTest.ImplicitlyConvertsFromVec4]==] [==[DynVecTest.Vec4LiteralImplicitlyConvertsWhenPassedToADynVecParameter]==] [==[DynVecTest.ConstructsFromInitializerList]==] [==[DynVecTest.AdditionAndSubtraction]==] [==[DynVecTest.ScalarMultiplicationBothOrders]==] [==[DynVecTest.UnaryNegation]==] [==[DynVecTest.CompoundAssignment]==] [==[DynVecTest.DotAndNorm]==] [==[DynVecTest.InlineCapacityBoundaryAtEightStaysCorrect]==] [==[DynVecTest.SpillsToHeapPastCapacityAndStaysCorrect]==] [==[KokkosMathTest.InvertDenseInvertsANonDiagonalSPDMatrix]==] [==[KokkosMathTest.InvertDenseLeavesTheInputUntouched]==] [==[MeshCreationFixture.CreateRectangularMeshTriangles]==] [==[MeshCreationFixture.SingleElementMeshHasNoInteriorFaces]==] [==[MeshCreationFixture.SetPeriodicBoundariesPairsLeftRightFaces]==] [==[MeshCreationFixture.SetPeriodicBoundariesThrowsOnUnknownTag]==] [==[MeshCreationFixture.CreateRectangularMeshQuads]==] [==[MeshCreationFixture.CreateEulerMesh]==] [==[MeshCreationFixture.CreateCustomDomainMesh]==] [==[MeshCreationFixture.BoundaryTagsExist]==] [==[MeshCreationUtilsTest.FindReferenceCoordsQuadCenter]==] [==[MeshCreationUtilsTest.FindReferenceCoordsQuadCorners]==] [==[MeshCreationUtilsTest.FindReferenceCoordsQuadEdges]==] [==[MeshCreationUtilsTest.FindReferenceCoordsOutsideElement]==] [==[MeshCreationUtilsTest.FindReferenceCoordsTriangle]==] [==[MeshCreationUtilsTest.FindReferenceCoordsNonStandardQuad]==] [==[VTKWriterTest.WriteMeshOnly]==] [==[VTKWriterTest.WriteSimpleTriangleSolution]==] [==[VTKWriterTest.WriteQuadSolution]==] [==[GMSHVTKWriterTest.WriteWithAnalyticalComparison]==] [==[GMSHVTKWriterTest.MultiVariableOutput]==] [==[YamlConfigTest.CtorThrowsRuntimeErrorOnNonexistentPath]==] [==[YamlConfigTest.CtorSucceedsOnValidFixture]==] [==[YamlConfigTest.RequireReturnsIntValue]==] [==[YamlConfigTest.RequireReturnsDoubleValue]==] [==[YamlConfigTest.RequireReturnsStringValue]==] [==[YamlConfigTest.RequireReturnsBoolValue]==] [==[YamlConfigTest.RequireThrowsRuntimeErrorWhenKeyMissing]==] [==[YamlConfigTest.RequireThrowsRuntimeErrorWhenTypeMismatches]==] [==[YamlConfigTest.GetReturnsActualValueWhenPresent]==] [==[YamlConfigTest.GetReturnsFallbackWhenKeyMissing]==] [==[YamlConfigTest.HasSectionTrueForExistingSection]==] [==[YamlConfigTest.HasSectionFalseForNonexistentSection]==] [==[YamlConfigTest.MultiSectionAccessReadsCorrectSection]==] [==[ResolveConfigPathTest.ReturnsDefaultWhenNoArgvOverride]==] [==[ResolveConfigPathTest.ReturnsArgvOverrideWhenProvided]==] [==[TmrBumpGeometry.HeightIsZeroOutsideAndPeaksAtCentre]==] [==[TmrBumpGeometry.GeometricRatioReproducesLengthAndFirstCell]==] [==[NumericFloorsTest.ValuesAndRelationshipsAreLockedToDocumentedSafetyTuning]==] [==[NumericFloorsTest.DensityFloorKeepsViscousResidualFiniteAtExactVacuumDensity]==] [==[NumericFloorsTest.MeshSizeFloorClampsLaplacePenaltyParameterAtDegenerateElementSize]==] [==[EulerBoundaryConventionTest.FarFieldReadsPrimitiveStateAndPreservesFreestream]==] [==[EulerBoundaryConventionTest.FarFieldFunctionFormReadsPrimitiveState]==] [==[EulerBoundaryConventionTest.NoSlipWallReadsPrimitiveWallVelocity]==] [==[EulerBoundaryConventionTest.OutflowReadsPrimitiveBackPressure]==] [==[EulerBoundaryConventionTest.SlipWallPreservesFluidAtRest]==] [==[EulerRusanovFluxTest.NegativePressureTraceThrowsClearError]==] [==[EulerRusanovFluxTest.NonPositiveDensityTraceThrowsClearError]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidConstruction]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.RejectsInvalidDiffusionAtAssembly]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.VolumeDiffusionScalesWithCoefficient]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.VariableDiffusionIsEvaluatedAtQuadraturePoints]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.InteriorDiffusionFaceCancelsForConstantState]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.NeumannBoundaryAddsFluxWithoutPenaltyMatrix]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.DirichletBoundaryProducesSIPGMatrixAndRhs]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.AssemblesThroughGenericTimeDependentPath]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.GenericSourceHookMatchesMappedPhysicalQuadrature]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.MeshNeumannBoundaryOverridesDefaultDirichlet]==] [==[ScalarAdvectionDiffusionWeakFormulationTest.MeshRobinBoundaryAddsReactionMatrix]==] [==[SSTFrozenMeanModelTest.EvaluatesFiniteBlendedCoefficientsAndSources]==] [==[SSTFrozenMeanModelTest.ProductionLimiterBoundsKProduction]==] [==[SSTFrozenMeanModelTest.ZeroGradientsRemoveCrossDiffusion]==] [==[SSTFrozenMeanModelTest.RejectsNonAdmissibleInputs]==] [==[SSTFrozenMeanModelTest.TmrSstConstantsArePinned]==] [==[SSTFrozenMeanModelTest.BlendedGammaUsesComputedInnerAndOuterValues]==] [==[SSTFrozenMeanModelTest.ProductionBelowTwentyBetaStarIsNotLimited]==] [==[SSTFrozenMeanModelTest.ProductionAboveTwentyBetaStarIsCappedInKEquation]==] [==[SSTFrozenMeanModelTest.OmegaProductionUsesUnlimitedProduction]==] [==[SSTFrozenMeanModelTest.SstProductionIncludesDilatationTerms]==] [==[SSTFrozenMeanModelTest.SstVmUsesVorticityProduction]==] [==[SSTFrozenMeanModelTest.ProductionFormsAgreeInPureShear]==] [==[SSTFrozenMeanModelTest.NegativeKIsClippedInsideTheClosureAndCounted]==] [==[SSTFrozenMeanModelTest.CountsProductionLimiterActivationsAndResets]==] [==[SSTFrozenMeanModelTest.SmoothKClipMatchesHardClipAwayFromZeroAndIsDifferentiable]==] [==[SSTFrozenMeanModelTest.SwitchSmoothingIsExactAwayFromSwitchesAndSmoothAcrossThem]==] [==[SSTFrozenMeanModelTest.SwitchSmoothingKeepsF1AtTheCrossDiffusionFloor]==] [==[SSTFrozenMeanModelTest.ZeroSwitchSmoothingIsBitIdenticalToDefault]==] [==[SSTFrozenMeanModelTest.SaNegKPlusIsC1AnalyticallyAndNumerically]==] [==[SSTFrozenMeanModelTest.NegativeKOptionParsingAndDefaults]==] [==[SSTFrozenMeanModelTest.SaNegStyleIsBitIdenticalToClipForKAboveDelta]==] [==[SSTFrozenMeanModelTest.SaNegStyleNegativeKIsLinearAndRestoring]==] [==[SSTFrozenMeanModelTest.SaNegStyleClosureIsC1ThroughZeroAndDelta]==] [==[SSTFrozenMeanModelTest.SaNegStyleCrossDiffusionFloorKeepsWallF1]==] [==[SSTFrozenMeanModelTest.SaNegStyleF1NearZeroKWithOrdinaryCrossDiffusion]==] [==[SSTFrozenMeanModelTest.EvaluateFaceCoefficientsMatchesFullEvaluationBitwise]==] [==[SANegModel.Cw1MatchesDefinition]==] [==[SANegModel.Fv1IsHalfAtChiEqualCv1]==] [==[SANegModel.EddyViscosityZeroForNegativeNuTilde]==] [==[SANegModel.DiffusionCoefficientContinuousAcrossZero]==] [==[SANegModel.NegativeBranchSourceMatchesHandFormula]==] [==[SANegModel.PositiveBranchNormalSTilde]==] [==[SANegModel.PositiveBranchModifiedSTilde]==] [==[SANegModel.RIsClippedAtTen]==] [==[SANegModel.FiniteAtZeroWallDistanceAndZeroNuTilde]==] [==[SANegModel.Ft2ReducesProductionWhenEnabled]==] [==[SANegFreestreamTest.UniformFreeStreamGivesZeroAssembledResidual]==] [==[SANegFreestreamTest.BodyForceAddsWeightedForceAndWorkToResidual]==] [==[SANegLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]==] [==[SANegLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]==] [==[SANegLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]==] [==[SANegLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]==] [==[SANegModelTest.FaceCoefficientsMatchFullModelEvaluateBitwise]==] [==[SANegManufacturedSolution.PositiveFamilyMatchesProductionClosure]==] [==[SANegManufacturedSolution.CrossingFamilyMatchesProductionClosure]==] [==[SANegManufacturedSolution.ForcingBalancesProjectedResidual]==] [==[SAVariants.DefaultsAreOff]==] [==[SAVariants.CompZeroForUniformFlow]==] [==[SAVariants.CompMatchesHandFormula]==] [==[SAVariants.CompRequiresPositiveSoundSpeed]==] [==[SAVariants.QcrZeroRotationLeavesStressUnchanged]==] [==[SAVariants.QcrSimpleShearByHand]==] [==[SAVariants.QcrMatchesIndexReferenceGeneralGradient]==] [==[SAVariants.QcrLinearInPassedGradientWithFrozenRotation]==] [==[SSTStateLayoutTest.PacksAndUnpacksTheDocumentedSixVariableState]==] [==[SSTStateLayoutTest.ConvertsTurbulenceVariablesAndPressureWithoutChangingMeanEnergy]==] [==[SSTStateLayoutTest.RejectsWrongWidthAndNonAdmissibleStates]==] [==[SSTStateLayoutTest.ExtendsAValidatedMeanStateWithPositiveTurbulenceVariables]==] [==[SSTStateLayoutTest.D7AcceptsZeroAndSlightlyNegativeTurbulentKineticEnergy]==] [==[SSTStateLayoutTest.LogOmegaPathAcceptsAnyFiniteLogOmegaBelowTheOverflowBound]==] [==[SSTFrozenMeanTransportTest.SourceOnlyVolumeResidualUsesBothSSTEquations]==] [==[SSTFrozenMeanTransportTest.DensityWeightedMassIsSymmetricAndPositive]==] [==[SSTFrozenMeanTransportTest.CrossDiffusionChangesOmegaResidual]==] [==[SSTFrozenMeanTransportTest.RejectsInvalidReconstructedTurbulenceState]==] [==[SSTFrozenMeanTransportTest.NegativeReconstructedKIsClippedAndCounted]==] [==[SSTFrozenMeanTransportTest.InteriorFaceConservesConstantTransportState]==] [==[SSTFrozenMeanTransportTest.DirichletBoundaryPreservesMatchingConstantState]==] [==[SSTFrozenMeanTransportTest.NeumannBoundaryUsesDiffusiveFluxAndRobinAddsReaction]==] [==[SSTAdmissibilityTest.InspectsAllQuadraturePointsAndReportsMinima]==] [==[SSTAdmissibilityTest.DetectsInvalidReconstructedQuadratureState]==] [==[SSTAdmissibilityTest.RejectsNonFiniteStateInReleaseSafePath]==] [==[SSTAdmissibilityTest.ComputesAConservativeStepFraction]==] [==[SSTAdmissibilityTest.ValidatesOptionsAndCoefficientDimensions]==] [==[SSTAdmissibilityTest.RejectsStateThatIsAdmissibleInVolumeButNegativeAtAFaceTrace]==] [==[SSTAdmissibilityTest.D7AcceptsNegativeKAndDoesNotLimitTheStepOnK]==] [==[SSTAdmissibilityTest.LogOmegaPathHasNoOmegaFloorAndRejectsOverflow]==] [==[SSTAdmissibilityTest.NewtonLogOmegaTrustRegionLimitsOneDecade]==] [==[SSTFrozenMeanSolverTest.ComputesMassInvertedSourceRhsForBothVariables]==] [==[SSTFrozenMeanSolverTest.SourceOnlyRhsMatchesFrozenMeanEvaluator]==] [==[SSTFrozenMeanSolverTest.SSPRKAdvanceRetainsPositiveTurbulenceState]==] [==[SSTFrozenMeanSolverTest.PointImplicitAdvanceRetainsPositiveTurbulenceState]==] [==[SSTFrozenMeanSolverTest.MaxAdmissibleStepChecksOmegaFaceTraces]==] [==[SSTFrozenMeanSolverTest.NegativeKIsAcceptedClippedAndCounted]==] [==[SSTFrozenMeanSolverTest.StepControlStatsCountLimiterAndStepFraction]==] [==[SSTCoupledResidualTest.KeepsTheMeanResidualOnTheExistingFourStatePath]==] [==[SSTCoupledResidualTest.BodyForceAddsMomentumAndItsWorkToTheMeanEquationsOnly]==] [==[SSTCoupledResidualTest.NonuniformMeanFlowActivatesTurbulentStressAndHeatFlux]==] [==[SSTCoupledResidualTest.ZeroTurbulentFluxScaleRecoversTheLaminarMeanResidual]==] [==[SSTCoupledResidualTest.ConservesInteriorTurbulenceFluxForAConstantState]==] [==[SSTCoupledResidualTest.MatchingBoundaryDataHasNoBoundaryResidualForAConstantState]==] [==[SSTCoupledResidualTest.SourceUsesTheEvaluatorConservativeUnitsWithoutAnExtraDensity]==] [==[SSTCoupledResidualTest.GenericAssemblerAllocatesSixStateResidualsAndOrdinaryMassBlocks]==] [==[SSTCoupledResidualTest.RejectsAnInadmissibleReconstructedState]==] [==[SSTCoupledResidualTest.D7SlightlyNegativeKGivesAFiniteResidual]==] [==[SSTCoupledResidualTest.PointImplicitDiagonalMatchesFiniteDifferenceDestructionDerivative]==] [==[SSTCoupledResidualTest.RequiresAnExplicitWallDistanceField]==] [==[SSTCoupledResidualTest.WallFaceWithZeroDistanceEvaluatesWithTheDocumentedFloor]==] [==[SSTCoupledResidualTest.ProductionFormSwitchAndDilatationReachTheResidual]==] [==[SSTCoupledResidualTest.TurbulentMeanFlowOperatorIsSymmetricAtRest]==] [==[SSTCoupledResidualTest.AdiabaticWallCarriesNoTurbulentEnergyFlux]==] [==[SSTCoupledResidualTest.IsothermalWallTurbulentEnergyPenaltyTargetsWallTemperature]==] [==[SSTCoupledResidualTest.TurbulentFaceTermsIgnoreEntropyDirectionJump]==] [==[SSTCoupledResidualTest.FrozenUniformEddyViscosityMatchesLaminarWithEffectiveViscosity]==] [==[SSTCoupledResidualTest.MovingAdiabaticWallTurbulentPenaltyDoesWorkAtTheWallVelocity]==] [==[SSTCoupledResidualTest.FrozenEddyViscositySteadySolveMatchesLaminarOnGradedMesh]==] [==[SSTCoupledResidualTest.ChannelPointDataShearIncludesTheLaminarCrossDerivative]==] [==[SSTCoupledResidualTest.ThreadedAssemblyMatchesSerialLoopBitwise]==] [==[SSTCoupledSolverTest.UsesOrdinarySixComponentMassAndReturnsACompleteRhs]==] [==[SSTCoupledSolverTest.SSPRKAndPointImplicitAdvancePreserveAdmissibility]==] [==[SSTCoupledSolverTest.NewtonAdvancePreservesAdmissibilityAndRecordsStep]==] [==[SSTCoupledSolverTest.ComputesAPhysicalStepFractionForANegativeTurbulenceUpdate]==] [==[SSTCoupledSolverTest.FiniteDifferenceFeasibilityIsElementLocalAndMatchesTheGlobalStep]==] [==[SSTCoupledSolverTest.StableStepMatchesTheAdvectiveViscousAndSourceRateFormula]==] [==[SSTCoupledSolverTest.StableStepShrinksWithTheEddyViscosity]==] [==[SSTCoupledSolverTest.StepControlStatsCountStepsClosureAndStepFraction]==] [==[SSTCoupledSolverTest.PseudoTransientSteadySolveConvergesWithTheLocalLogOmegaTrustRegion]==] [==[SSTCoupledSolverTest.TurbulentKineticEnergyScaleIsFlooredByTheMeanKineticEnergy]==] [==[SSTLocalizedResidualTest.LocalizedEvaluationIsBitwiseTheFullEvaluation]==] [==[SSTLocalizedResidualTest.TurbulenceOnlyPerturbationSkipsLaminarAssemblyBitwise]==] [==[SSTLocalizedResidualTest.SettingAndBoundaryChangesDiscardTheBase]==] [==[SSTLocalizedResidualTest.DsaturColouringIsValidAndGivesTheGreedyJacobianBitwise]==] [==[SSTLocalizedResidualTest.LocalizedFlatRhsMatchesFullRhsBitwise]==] [==[SSTLocalizedResidualTest.LocalizedRhsReturnValueDoesNotAliasBaseCache]==] [==[SSTLocalizedResidualTest.VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars]==] [==[SSTLocalizedResidualTest.FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2]==] [==[SSTLocalizedResidualTest.NonDiagnosticClosureMatchesBitwiseWithoutTouchingCounters]==] [==[SSTLocalizedResidualTest.FdElementAdmissibleStepFastPathMatchesAdmissibilityForMeanVars]==] [==[GradUDynTest.ResizePreservesValuesAndZeroInitsAcrossInlineHeapBoundary]==] [==[SSTBoundaryTest.NeumannAndRobinDataAreFluxesAndMayBeZero]==] [==[SSTBoundaryTest.InflowDataAreSeparateFromDiffusiveData]==] [==[SSTBoundaryTest.ZeroGradientOutflowUsesTheInteriorTraceAsGhost]==] [==[SSTBoundaryTest.InflowFaceUsesTheAdvectiveInflowData]==] [==[SSTBoundaryTest.ZeroGradientSlipWallHasNoAdvectiveTurbulenceFlux]==] [==[SSTBoundaryTest.ZeroGradientOutflowPreservesUniformK]==] [==[SSTBoundaryTest.D6WallOmegaHelperUsesAFixedFirstDistance]==] [==[SSTDecayingTurbulenceTest.InnerBlendingMatchesAnalyticDecay]==] [==[SSTDecayingTurbulenceTest.OuterBlendingMatchesAnalyticDecay]==] [==[SSTDecayingTurbulenceTest.SSPRK3IsThirdOrderInTime]==] [==[SSTDecayingTurbulenceTest.LogOmegaInnerBlendingMatchesAnalyticDecay]==] [==[SSTDecayingTurbulenceTest.LogOmegaOuterBlendingMatchesAnalyticDecay]==] [==[SSTDecayingTurbulenceTest.LogOmegaSSPRK3IsThirdOrderInTime]==] [==[SSTDecayingTurbulenceTest.SolverStableStepEstimateIsStable]==] [==[SSTFreestreamTest.TmrGuidanceValuesAndRatio]==] [==[SSTFreestreamTest.TmrFlatPlatePerCaseValues]==] [==[SSTFreestreamTest.RatioMatchesTheClosureEddyViscosity]==] [==[SSTEnergyConventionTest.PressureAndTemperatureAgreeAcrossFluxesAndBoundaries]==] [==[SSTEnergyConventionTest.VtkWriterPressureAndTemperatureMatchTheSolver]==] [==[SSTClosureSnapshotTest.CppClosureReproducesCommittedSnapshot]==] [==[SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsKAndOmegaUniform]==] [==[SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsKAndOmegaUniform]==] [==[SSTScalarFluxConsistencyTest.PeriodicVaryingDensityKeepsLogOmegaUniform]==] [==[SSTScalarFluxConsistencyTest.FarFieldVaryingDensityKeepsLogOmegaUniform]==] [==[SSTScalarFluxConsistencyTest.T7ConstantLogOmegaStateIsPreservedPeriodicAndFarField]==] [==[SSTLogOmegaTest.T2EvaluatorIdentityWithTheRhoOmegaClosure]==] [==[SSTLogOmegaTest.T5BlendingThroughAShearLayerMatchesTheRhoOmegaEvaluator]==] [==[SSTLogOmegaTest.T8RealizabilityLimiterKeepsTheModelStressPositive]==] [==[SSTLogOmegaTest.T6ZeroEddyViscosityMeanResidualIsBitIdenticalToLaminar]==] [==[SSTLogOmegaTest.PointImplicitDiagonalMatchesFiniteDifferenceOfTheLogOmegaSources]==] [==[SSTLogOmegaTest.SaNegStylePointImplicitDiagonalMatchesFiniteDifferenceForAllK]==] [==[SSTLogOmegaTest.BR2LiftedGradientRequiresPrepareAndVanishesWithoutJumps]==] [==[SSTLogOmegaTest.LimitedStateOffLeavesTheClosureUnchanged]==] [==[SSTLogOmegaTest.LimitedStateOnMakesTheNormalStressesNonNegative]==] [==[SSTLogOmegaTest.LimitedStateSmoothMaxIsContinuouslyDifferentiable]==] [==[SSTLogOmegaTest.OmegaFloorZeroIsBitIdenticalToDefault]==] [==[SSTLogOmegaTest.OmegaFloorSmoothBlendIsC1ExactAboveThresholdAndMatchesFaceClosure]==] [==[SSTLogOmegaTest.OmegaFloorComposesWithRealizabilityLimiter]==] [==[SSTLogOmegaVerificationTest.T4NearWallExactSolutionLiteralF1ZeroBeta2]==] [==[SSTLogOmegaVerificationTest.T4NearWallExactSolutionForcedF1OneBeta1]==] [==[SSTLogOmegaVerificationTest.O1BrokenGradientLosesAnOrderAtP2AndBR2RecoversIt]==] [==[SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP1]==] [==[SSTLogOmegaVerificationTest.T3EquivalenceAdvectionDecayP2]==] [==[SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP1]==] [==[SSTLogOmegaVerificationTest.T3EquivalenceFullTransportP2]==] [==[SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP1]==] [==[SSTManufacturedSolutionTest.Gate3LogOmegaAloneP1]==] [==[SSTManufacturedSolutionTest.Gate3KAloneRhoOmegaP3]==] [==[SSTManufacturedSolutionTest.Gate3OmegaAloneRhoOmegaP3]==] [==[SSTManufacturedSolutionTest.Gate3KAloneP2IsOptimalWithAnExactlyProjectedVelocity]==] [==[SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP2RateIsOptimal]==] [==[SSTManufacturedSolutionTest.Gate3LogOmegaAloneP2RateIsOptimal]==] [==[SSTManufacturedSolutionTest.LiftedModelGradientMatchesTheW7cDiagnosticAndTheExactGradient]==] [==[SSTManufacturedSolutionTest.Gate3DetectsAManufacturedSourceWithAMissingTerm]==] [==[SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP1]==] [==[SSTManufacturedSolutionTest.Gate5AllSixVariablesRhoOmegaP1]==] [==[SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP2RateIsOptimal]==] [==[SSTManufacturedSolutionTest.Gate5PeriodicNonConstantStateFaceFluxesCancelGlobally]==] [==[SSTManufacturedSolutionTest.Gate5PeriodicSsprk3StepsConserveDomainTotals]==] [==[SSTManufacturedSolutionTest.Gate5MuTZeroFullResidualEqualsLaminarWithWallsAndFarFields]==] [==[SSTManufacturedSolutionTest.SteadyMmsHasNoTimeDerivative]==] [==[SSTManufacturedSolutionTest.SteadyMarchConvergesAndItsErrorIsIndependentOfPseudoTimeStep]==] [==[SSTManufacturedSourceCheckTest.MmsTemperatureConventionMatchesProductionGasConstant]==] [==[SSTManufacturedSourceCheckTest.LogOmegaStrongFormMatchesFiniteDifferences]==] [==[SSTManufacturedSourceCheckTest.RhoOmegaStrongFormMatchesFiniteDifferences]==] [==[SSTManufacturedSourceCheckTest.FrozenCasesHaveZeroTimeDerivativeOfFrozenColumns]==] [==[SSTLiftedModelGradientTest.DefaultIsLiftedAndTheConfigValuesParse]==] [==[SSTLiftedModelGradientTest.ElementModelEvaluationsRequirePrepareWithTheSameState]==] [==[SSTLiftedModelGradientTest.LiftedEqualsBrokenWithoutVelocityTraceJumps]==] [==[SSTLiftedModelGradientTest.LiftedGradientReachesTheModelButNotTheContinuityRow]==] [==[SSTLiftedModelGradientTest.ProductionLiftMatchesAnIndependentLifting]==] [==[SSTLiftedModelGradientTest.ColoredFDJacobianMatchesUncoloredWithTheLiftedGradient]==] [==[SSTCrossDiffusionGradientTest.DefaultIsBrokenAndTheConfigValuesParse]==] [==[SSTCrossDiffusionGradientTest.ExplicitBrokenIsBitIdenticalToTheDefault]==] [==[SSTCrossDiffusionGradientTest.LiftedRequiresPrepareResidual]==] [==[SSTCrossDiffusionGradientTest.LiftedChangesOnlyTheModelRows]==] [==[SSTCrossDiffusionGradientTest.LiftedCrossDiffusionDiffersOnlyAtOrderHp]==] [==[SSTCrossDiffusionGradientTest.ConsistentCrossDiffusionConvergesAtOrderHp]==] [==[SSTCrossDiffusionGradientTest.ConsistentUsesTheGradientOfTheClippedK]==] [==[SSTCrossDiffusionGradientTest.SaNegStyleConsistentUsesTheGradientOfKPlus]==] [==[SSTCrossDiffusionGradientTest.SaNegStylePositiveSourceUnscaledAndNegativeSourceGated]==] [==[ChannelDiagnosticsTest.SkinFrictionUsesBulkDensityNotWallDensity]==] [==[ChannelDiagnosticsTest.WallOmegaUsesKinematicViscosityAtWallDensity]==] [==[ChannelDiagnosticsTest.UnitAssumptionGuard]==] [==[ChannelDiagnosticsTest.TotalShearCheckFlagsDeviationFromTheLinearProfile]==] [==[ChannelDiagnosticsTest.TotalShearIdentityHoldsForExactPoiseuilleOnASmallMesh]==] [==[ChannelDiagnosticsTest.WallMomentumFluxEqualsBodyForceBalanceForExactPoiseuille]==])
