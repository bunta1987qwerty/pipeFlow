// Command-line options of the pipe programs: --name value pairs.
// Guards against silent mistakes: a misspelled option (never looked up by the program), a repeated option, and a number with
// trailing characters ("3e4x", or "1.5" where an integer is expected) are errors instead of being ignored or truncated.
#pragma once
#include <cerrno>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace cli {

class Options {
public:
    Options(int argc, char** argv) {
        if ((argc - 1) % 2) throw std::runtime_error("options come in --name value pairs");
        for (int i = 1; i + 1 < argc; i += 2) {
            std::string k = argv[i];
            if (k.rfind("--", 0) != 0 || k.size() < 3) throw std::runtime_error("expected --name, got '" + k + "'");
            k = k.substr(2);
            if (values_.count(k)) throw std::runtime_error("option --" + k + " given twice");
            values_[k] = argv[i + 1];
        }
    }
    // Looking an option up (count or []) marks it as known to the program.
    std::size_t count(const std::string& k) { known_.insert(k); return values_.count(k); }
    std::string& operator[](const std::string& k) {
        known_.insert(k);
        auto it = values_.find(k);
        if (it == values_.end()) throw std::runtime_error("missing --" + k);
        return it->second;
    }
    // Call after all settings are read: any option the program never asked for is a typo or an option of another program.
    void reject_unknown() const {
        for (auto& kv : values_)
            if (!known_.count(kv.first)) throw std::runtime_error("unknown option --" + kv.first);
    }
private:
    std::map<std::string, std::string> values_;
    std::set<std::string> known_;
};

// fclose with the stream's error state checked: a full disk or failed write must not look like a finished output file
inline void close_checked(FILE* f, const std::string& name) {
    bool bad = std::ferror(f) != 0;
    if (std::fclose(f) != 0 || bad) throw std::runtime_error("error writing " + name);
}
// remove a previous run's outputs before solving, so a failed run cannot leave stale files that look current
inline void remove_outputs(const std::string& prefix) {
    std::remove((prefix + "_stations.csv").c_str()); std::remove((prefix + "_profiles.csv").c_str());
}
inline double num(const std::string& s) {
    char* end = nullptr; errno = 0;
    double v = std::strtod(s.c_str(), &end);
    if (s.empty() || *end != '\0' || errno == ERANGE || !std::isfinite(v)) throw std::runtime_error("not a finite number: '" + s + "'");
    return v;
}
inline int integer(const std::string& s) {
    char* end = nullptr; errno = 0;
    long v = std::strtol(s.c_str(), &end, 10);
    if (s.empty() || *end != '\0' || errno == ERANGE || v < -2147483647L || v > 2147483647L)
        throw std::runtime_error("not an integer: '" + s + "'");
    return int(v);
}

}  // namespace cli
