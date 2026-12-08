/**
 * @file yaml_config.hpp
 * @brief Thin wrapper over Teuchos::ParameterList's built-in YAML reader (already available for
 * free -- dgfem/CMakeLists.txt links Trilinos::all_libs, which transitively includes
 * libteuchosparameterlist.a; no new dependency). Every example program reads its parameters
 * through this instead of constexpr locals or hand-rolled CLI parsing, from a single
 * `<name>_config.yaml` file checked in next to its .cpp -- read directly from the source tree
 * (via the DGFEM_EXAMPLE_CONFIG_DIR compile definition dgfem_add_example bakes in, see
 * dgfem/cmake/DgfemExample.cmake), not a build-directory copy, so editing the YAML takes effect
 * on the next run with no rebuild needed.
 *
 * Teuchos's YAML root convention: a YAML document's top-level key names the returned
 * ParameterList and is otherwise unwrapped -- its own nested keys become the root's direct
 * parameters/sublists (confirmed against Trilinos's own YamlParameterList.cpp test suite, e.g.
 * `Muelu:\n  smoother: params:\n    ...` is accessed as `params->get<ParameterList>("smoother:
 * params")`, not `params->sublist("Muelu").get<...>("smoother: params")`). Every
 * `<name>_config.yaml` must therefore have exactly ONE top-level key -- `config:` by convention
 * -- wrapping every real section (mesh/physics/solver/...).
 */
#pragma once

#include <Teuchos_ParameterList.hpp>
#include <Teuchos_ParameterListExceptions.hpp>
#include <Teuchos_YamlParameterListCoreHelpers.hpp>
#include <filesystem>

#include <stdexcept>
#include <string>

namespace dgfem::config {

/// Resolves the config file path: argv[1] if given (a config-FILE path override -- not a
/// per-parameter flag, so this doesn't reintroduce CLI-flag parsing), else `default_path` (each
/// example passes DGFEM_EXAMPLE_CONFIG_DIR "/<name>_config.yaml", an absolute source-tree path
/// baked in at compile time by dgfem_add_example).
inline std::string resolve_config_path(int argc, char** argv, const std::string& default_path) {
    return argc > 1 ? std::string(argv[1]) : default_path;
}

class YamlConfig {
public:
    explicit YamlConfig(const std::string& yaml_path) {
        if (!std::filesystem::exists(yaml_path)) {
            throw std::runtime_error("YamlConfig: config file not found: " + yaml_path);
        }
        try {
            params_ = Teuchos::getParametersFromYamlFile(yaml_path);
        } catch (const std::exception& e) {
            throw std::runtime_error("YamlConfig: failed to parse " + yaml_path + ": " + e.what());
        }
    }

    /// No fallback: throws if `section.key` is missing or the wrong type.
    template <typename T>
    [[nodiscard]] T require(const std::string& section, const std::string& key) const {
        try {
            return params_->sublist(section, true).get<T>(key);
        } catch (const Teuchos::Exceptions::InvalidParameter& e) {
            throw std::runtime_error("YamlConfig: " + section + "." + key + ": " + e.what());
        }
    }

    /// Returns `fallback` if `section.key` is missing; still throws if present with the wrong
    /// type (a present-but-wrong-type value is a real config mistake, not an absent one).
    template <typename T>
    [[nodiscard]] T get(const std::string& section, const std::string& key, T fallback) const {
        // A missing section is an absent value too (optional sections such as `bc:` added
        // after older configs were written must not break them).
        if (!params_->isSublist(section)) {
            return fallback;
        }
        try {
            return params_->sublist(section, true).get<T>(key, fallback);
        } catch (const Teuchos::Exceptions::InvalidParameter& e) {
            throw std::runtime_error("YamlConfig: " + section + "." + key + ": " + e.what());
        }
    }

    [[nodiscard]] bool has_section(const std::string& name) const {
        return params_->isSublist(name);
    }

private:
    Teuchos::RCP<Teuchos::ParameterList> params_;
};

}  // namespace dgfem::config
