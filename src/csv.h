// Minimal, dependency-free CSV and text utilities for the calibration tool.
#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace calib {

inline std::string trim(const std::string& s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

inline std::vector<std::string> splitCsvLine(const std::string& line) {
    std::vector<std::string> out;
    std::string cur;
    bool inQuotes = false;
    for (size_t i = 0; i < line.size(); ++i) {
        char ch = line[i];
        if (inQuotes) {
            if (ch == '"') {
                if (i + 1 < line.size() && line[i + 1] == '"') {
                    cur.push_back('"');
                    ++i;
                } else {
                    inQuotes = false;
                }
            } else {
                cur.push_back(ch);
            }
        } else {
            if (ch == '"') {
                inQuotes = true;
            } else if (ch == ',') {
                out.push_back(trim(cur));
                cur.clear();
            } else {
                cur.push_back(ch);
            }
        }
    }
    out.push_back(trim(cur));
    return out;
}

struct CsvTable {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;

    size_t col(const std::string& name) const {
        for (size_t i = 0; i < header.size(); ++i)
            if (header[i] == name) return i;
        throw std::runtime_error("CSV column not found: " + name);
    }
    bool has(const std::string& name) const {
        for (const auto& h : header) if (h == name) return true;
        return false;
    }
    std::string get(const std::vector<std::string>& r, const std::string& name) const {
        size_t i = col(name);
        if (i >= r.size())
            throw std::runtime_error("CSV row has no column '" + name + "' (short row)");
        return r[i];
    }
    // Returns "" when the named column is absent on this particular row.
    std::string getOpt(const std::vector<std::string>& r, const std::string& name) const {
        for (size_t i = 0; i < header.size(); ++i)
            if (header[i] == name) return i < r.size() ? r[i] : std::string();
        return "";
    }
    static CsvTable read(const std::string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("cannot open CSV: " + path);
        CsvTable t;
        std::string line;
        bool first = true;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (trim(line).empty()) continue;
            auto fields = splitCsvLine(line);
            if (first) {
                t.header = fields;
                first = false;
            } else {
                t.rows.push_back(std::move(fields));
            }
        }
        if (first) throw std::runtime_error("empty CSV (no header): " + path);
        return t;
    }
};

inline double asNum(const std::string& s) {
    const std::string t = trim(s);
    if (t.empty()) throw std::runtime_error("empty numeric field");
    size_t pos = 0;
    double v = std::stod(t, &pos);
    if (pos == 0) throw std::runtime_error("cannot parse number: " + t);
    return v;
}

inline bool nearlyEq(double a, double b, double eps = 1e-9) {
    double scale = std::max({1.0, std::abs(a), std::abs(b)});
    return std::abs(a - b) <= eps * scale;
}

inline std::string readFile(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open file: " + path);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

inline bool fileExists(const std::string& path) {
    std::ifstream in(path);
    return static_cast<bool>(in);
}

// Deterministic small FNV-1a hash used for clamping signatures / ledger keys.
inline uint64_t fnv1a(const std::string& s) {
    uint64_t h = 1469598103934665603ULL;
    for (unsigned char c : s) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    return h;
}

}  // namespace calib
