/**
 * @file config_test.cpp
 * @brief Tests for Config's singleton contract. Config::instance() is a mutable global shared
 * by every other test in this binary (MeshSetup::create_standard_mesh writes to it), so tests
 * here deliberately do NOT assert on specific default values -- by the time this test runs,
 * another already-executed test may have mutated the singleton, and gtest does not guarantee
 * execution order across files. Each test that mutates a field restores it before returning, so
 * this file never leaves the shared singleton in a state that could affect a test that runs
 * after it.
 */

#include "dgfem/config/config.hpp"

#include <gtest/gtest.h>

using namespace dgfem;

TEST(ConfigTest, InstanceReturnsTheSameObjectEveryCall) {
    Config& a = Config::instance();
    Config& b = Config::instance();
    EXPECT_EQ(&a, &b);
}

TEST(ConfigTest, MutationThroughOneReferenceIsVisibleThroughAnother) {
    Config& a = Config::instance();
    const double original_dx = a.dx;
    const double probe_value = original_dx + 1.2345;

    a.dx = probe_value;
    Config& b = Config::instance();
    EXPECT_DOUBLE_EQ(b.dx, probe_value);

    a.dx = original_dx;  // restore -- other tests in this binary read Config::instance() too.
}

TEST(ConfigTest, UseTrianglesMutationThroughOneReferenceIsVisibleThroughAnother) {
    Config& a = Config::instance();
    const bool original = a.use_triangles;

    a.use_triangles = !original;
    Config& b = Config::instance();
    EXPECT_EQ(b.use_triangles, !original);

    a.use_triangles = original;  // restore
}
