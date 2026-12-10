// Tiny JSON value model + pretty writer (enough for the tool's machine reports).
#pragma once

#include <cmath>
#include <iomanip>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace calib {

struct Json {
    enum Type { Null, Bool, Num, Str, Arr, Obj } type = Null;
    bool b = false;
    double n = 0.0;
    std::string s;
    std::vector<Json> arr;
    std::map<std::string, Json> obj;  // ordered enough via std::map (sorted keys)

    Json() = default;
    Json(std::nullptr_t) : type(Null) {}
    Json(bool v) : type(Bool), b(v) {}
    Json(int v) : type(Num), n(static_cast<double>(v)) {}
    Json(long long v) : type(Num), n(static_cast<double>(v)) {}
    Json(double v) : type(Num), n(v) {}
    Json(const char* v) : type(Str), s(v) {}
    Json(const std::string& v) : type(Str), s(v) {}
    static Json array() { Json j; j.type = Arr; return j; }
    static Json object() { Json j; j.type = Obj; return j; }

    Json& set(const std::string& key, Json value) {
        if (type != Obj) { type = Obj; obj.clear(); }
        obj[key] = std::move(value);
        return obj[key];
    }
    Json& push(Json value) {
        if (type != Arr) { type = Arr; arr.clear(); }
        arr.push_back(std::move(value));
        return arr.back();
    }
    bool has(const std::string& key) const {
        return type == Obj && obj.count(key) != 0;
    }
    const Json& at(const std::string& key) const { return obj.at(key); }

    static std::string escape(const std::string& s) {
        std::string out;
        out.reserve(s.size() + 8);
        for (char c : s) {
            switch (c) {
                case '"': out += "\\\""; break;
                case '\\': out += "\\\\"; break;
                case '\n': out += "\\n"; break;
                case '\r': out += "\\r"; break;
                case '\t': out += "\\t"; break;
                default:
                    if (static_cast<unsigned char>(c) < 0x20) {
                        char buf[8];
                        std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                        out += buf;
                    } else {
                        out.push_back(c);
                    }
            }
        }
        return out;
    }

    void dump(std::ostream& os, int indent = 0) const {
        const std::string pad(indent * 2, ' ');
        switch (type) {
            case Null: os << "null"; break;
            case Bool: os << (b ? "true" : "false"); break;
            case Num: {
                if (std::isnan(n)) { os << "null"; break; }
                if (std::isinf(n)) { os << "null"; break; }
                std::ostringstream ss;
                ss << std::setprecision(12) << n;
                os << ss.str();
                break;
            }
            case Str: os << '"' << escape(s) << '"'; break;
            case Arr: {
                if (arr.empty()) { os << "[]"; break; }
                os << "[\n";
                for (size_t i = 0; i < arr.size(); ++i) {
                    os << std::string((indent + 1) * 2, ' ');
                    arr[i].dump(os, indent + 1);
                    if (i + 1 < arr.size()) os << ',';
                    os << '\n';
                }
                os << pad << ']';
                break;
            }
            case Obj: {
                if (obj.empty()) { os << "{}"; break; }
                os << "{\n";
                size_t i = 0;
                for (const auto& [k, v] : obj) {
                    os << std::string((indent + 1) * 2, ' ') << '"' << escape(k) << "\": ";
                    v.dump(os, indent + 1);
                    if (++i != obj.size()) os << ',';
                    os << '\n';
                }
                os << pad << '}';
                break;
            }
        }
    }
    std::string dumpString() const {
        std::ostringstream os;
        dump(os, 0);
        os << '\n';
        return os.str();
    }
};

}  // namespace calib
