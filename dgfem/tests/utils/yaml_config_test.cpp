/**
 * @file yaml_config_test.cpp
 * @brief Tests for dgfem::config::YamlConfig and resolve_config_path. The fixture writes a small
 * YAML file to a temp path in SetUp() and removes it in TearDown() -- Teuchos's YAML reader
 * requires the document to have exactly ONE top-level key (unwrapped into the returned
 * ParameterList's root), so the fixture nests everything under a single `config:` key, matching
 * the convention used by every `<name>_config.yaml` under dgfem/examples/.
 */

#include "dgfem/utils/yaml_config.hpp"

#include <filesystem>

#include <fstream>
#include <string>

#include <gtest/gtest.h>
#include <unistd.h>

using namespace dgfem::config;

namespace {

class YamlConfigTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Unique per test and per process: ctest runs each gtest case as its own process, in
        // parallel, so a single shared filename lets one test's TearDown() delete (or a SetUp()
        // truncate) the file while another test is still reading it.
        const auto* info = ::testing::UnitTest::GetInstance()->current_test_info();
        const std::string file_name = std::string("dgfem_yaml_config_test_") +
                                      info->test_suite_name() + "_" + info->name() + "_" +
                                      std::to_string(::getpid()) + ".yaml";
        path_ = (std::filesystem::temp_directory_path() / file_name).string();

        std::ofstream out(path_);
        out << "config:\n"
            << "  numbers:\n"
            << "    count: 42\n"
            << "    tolerance: 1.5e-3\n"
            << "    name: hello\n"
            << "    enabled: true\n"
            << "  other_section:\n"
            << "    some_key: 7\n";
        out.close();
    }

    void TearDown() override { std::filesystem::remove(path_); }

    std::string path_;
};

}  // namespace

TEST_F(YamlConfigTest, CtorThrowsRuntimeErrorOnNonexistentPath) {
    EXPECT_THROW(YamlConfig("/no/such/path/does_not_exist_config.yaml"), std::runtime_error);
}

TEST_F(YamlConfigTest, CtorSucceedsOnValidFixture) {
    EXPECT_NO_THROW(YamlConfig cfg(path_));
}

TEST_F(YamlConfigTest, RequireReturnsIntValue) {
    YamlConfig cfg(path_);
    EXPECT_EQ(cfg.require<int>("numbers", "count"), 42);
}

TEST_F(YamlConfigTest, RequireReturnsDoubleValue) {
    YamlConfig cfg(path_);
    EXPECT_DOUBLE_EQ(cfg.require<double>("numbers", "tolerance"), 1.5e-3);
}

TEST_F(YamlConfigTest, RequireReturnsStringValue) {
    YamlConfig cfg(path_);
    EXPECT_EQ(cfg.require<std::string>("numbers", "name"), "hello");
}

TEST_F(YamlConfigTest, RequireReturnsBoolValue) {
    YamlConfig cfg(path_);
    EXPECT_EQ(cfg.require<bool>("numbers", "enabled"), true);
}

TEST_F(YamlConfigTest, RequireThrowsRuntimeErrorWhenKeyMissing) {
    YamlConfig cfg(path_);
    EXPECT_THROW(cfg.require<int>("numbers", "does_not_exist"), std::runtime_error);
}

TEST_F(YamlConfigTest, RequireThrowsRuntimeErrorWhenTypeMismatches) {
    YamlConfig cfg(path_);
    // "name" is a string-valued key -- requiring it as an int must fail with a wrapped
    // Teuchos::Exceptions::InvalidParameter, not silently coerce.
    EXPECT_THROW(cfg.require<int>("numbers", "name"), std::runtime_error);
}

TEST_F(YamlConfigTest, GetReturnsActualValueWhenPresent) {
    YamlConfig cfg(path_);
    EXPECT_EQ(cfg.get<int>("numbers", "count", -1), 42);
}

TEST_F(YamlConfigTest, GetReturnsFallbackWhenKeyMissing) {
    YamlConfig cfg(path_);
    EXPECT_EQ(cfg.get<int>("numbers", "does_not_exist", -1), -1);
}

TEST_F(YamlConfigTest, HasSectionTrueForExistingSection) {
    YamlConfig cfg(path_);
    EXPECT_TRUE(cfg.has_section("numbers"));
    EXPECT_TRUE(cfg.has_section("other_section"));
}

TEST_F(YamlConfigTest, HasSectionFalseForNonexistentSection) {
    YamlConfig cfg(path_);
    EXPECT_FALSE(cfg.has_section("no_such_section"));
}

TEST_F(YamlConfigTest, MultiSectionAccessReadsCorrectSection) {
    YamlConfig cfg(path_);
    EXPECT_EQ(cfg.require<int>("other_section", "some_key"), 7);
}

TEST(ResolveConfigPathTest, ReturnsDefaultWhenNoArgvOverride) {
    char prog[] = "prog";
    char* argv1[] = {prog};
    EXPECT_EQ(resolve_config_path(1, argv1, "/default/path_config.yaml"),
              "/default/path_config.yaml");
}

TEST(ResolveConfigPathTest, ReturnsArgvOverrideWhenProvided) {
    char prog[] = "prog";
    char override_path[] = "/some/override.yaml";
    char* argv2[] = {prog, override_path};
    EXPECT_EQ(resolve_config_path(2, argv2, "/default/path_config.yaml"), "/some/override.yaml");
}
