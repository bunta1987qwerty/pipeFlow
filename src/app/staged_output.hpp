#pragma once

#include <chrono>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <system_error>

// Stage a single file in its destination directory, then rename it into
// place. This protects an individual file from a partial stream write, but
// committing several files is not a single atomic transaction.
class StagedOutput {
public:
    explicit StagedOutput(const std::filesystem::path& destination) : destination_(destination) {
        if (destination_.filename().empty()) throw std::runtime_error("Invalid output filename");
        auto parent = destination_.parent_path();
        if (parent.empty()) parent = ".";
        auto ticks = std::chrono::steady_clock::now().time_since_epoch().count();
        for (unsigned i = 0; i < 100; ++i) {
            auto candidate = parent / ("." + destination_.filename().string() + ".stage-" +
                                       std::to_string(ticks) + "-" + std::to_string(i));
            std::error_code error;
            if (std::filesystem::create_directory(candidate, error)) {
                directory_ = candidate;
                break;
            }
            if (error) throw std::runtime_error("Cannot create output staging directory: " + error.message());
        }
        if (directory_.empty()) throw std::runtime_error("Cannot allocate unique output staging directory");
        staged_ = directory_ / "profile.csv";
        stream_.open(staged_);
        if (!stream_) {
            std::error_code ignored;
            std::filesystem::remove_all(directory_, ignored);
            throw std::runtime_error("Cannot open staged output file");
        }
    }
    StagedOutput(const StagedOutput&) = delete;
    StagedOutput& operator=(const StagedOutput&) = delete;
    ~StagedOutput() {
        stream_.close();
        std::error_code ignored;
        if (!directory_.empty()) std::filesystem::remove_all(directory_, ignored);
    }
    std::ofstream& stream() { return stream_; }
    void finish() {
        stream_.close();
        if (!stream_) throw std::runtime_error("Staged output write failed");
    }
    static void validate_path(const std::filesystem::path& destination) {
        std::error_code error;
        auto status = std::filesystem::symlink_status(destination, error);
        if (error && error != std::errc::no_such_file_or_directory)
            throw std::runtime_error("Cannot inspect output destination: " + error.message());
        if (!error && std::filesystem::exists(status) && !std::filesystem::is_regular_file(status))
            throw std::runtime_error("Output destination exists but is not a regular file");
    }
    void validate_destination() const { validate_path(destination_); }
    void commit() {
        std::error_code error;
        std::filesystem::rename(staged_, destination_, error);
        if (error) throw std::runtime_error("Cannot replace output file: " + error.message());
    }
private:
    std::filesystem::path destination_, directory_, staged_;
    std::ofstream stream_;
};
